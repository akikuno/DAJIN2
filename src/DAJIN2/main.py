from __future__ import annotations

import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import argparse
import importlib.metadata
import logging
import shutil
import sys
from copy import deepcopy
from itertools import groupby
from pathlib import Path

from DAJIN2 import gui
from DAJIN2.core import core
from DAJIN2.utils import bed_handler, config, fastx_handler, fileio, input_validator, multiprocess, report_generator

try:
    DAJIN_VERSION = importlib.metadata.version("DAJIN2")
except importlib.metadata.PackageNotFoundError:
    DAJIN_VERSION = "counld not be retrieved"


def generate_report(name: str, logger: logging.Logger) -> None:
    report_generator.report(name)
    result_path = (config.DAJIN_RESULTS_DIR / name).resolve()
    logger.info(f"\N{PARTY POPPER} Finished! Open {result_path} to see the report.")


def remove_previous_results(name: str) -> None:
    """Remove the output directories of the same name if they exist."""
    input_validator.validate_name(name)
    for path_directory in (Path(config.DAJIN_RESULTS_DIR, name), Path(config.TEMP_ROOT_DIR, name)):
        if path_directory.exists():
            shutil.rmtree(path_directory)


def remove_temporary_directory(name: str) -> None:
    input_validator.validate_name(name)
    shutil.rmtree(Path(config.TEMP_ROOT_DIR, name))


################################################################################
# Single mode
################################################################################


def execute_single_mode(arguments: dict[str]):
    input_validator.validate_name(arguments["name"])

    # Set logging to export log to stderr and file
    path_logfile = config.get_logfile()
    log_level = logging.DEBUG if arguments["debug"] else logging.INFO
    logger = config.set_logging(path_logfile, level=log_level)
    os.environ["DAJIN2_LOGLEVEL"] = logging.getLevelName(log_level)
    logger.info(f"\N{RUNNER} Start running DAJIN2 version {DAJIN_VERSION}")
    logger.info(f"\N{PERSONAL COMPUTER} {' '.join(sys.argv)}")

    # Validate input files
    input_validator.validate_files(arguments["sample"], arguments["control"], arguments["allele"])
    if Path(arguments["sample"]).resolve() == Path(arguments["control"]).resolve():
        raise ValueError(f"The sample and control must be different directories: {arguments['sample']}")
    input_validator.validate_directory_names_are_unique([arguments["sample"], arguments["control"]])

    # Validate genome coordinates (BED file takes precedence over genome ID)
    if arguments["genome_coordinate"]:
        input_validator.validate_bed_file(arguments["genome_coordinate"])
    elif arguments["genome"]:
        # genome ID provided - use GGGenome and UCSC lookup
        # Here, two processes are executed exceptionally: validating the server and obtaining valid server information.
        # The reason is that splitting these processes would require accessing the server twice, which would increase the server load.
        arguments |= input_validator.get_available_servers()

    # Previous results are removed only after all the inputs are validated
    remove_previous_results(arguments["name"])

    # Run DAJIN2
    core.execute_control(arguments)
    core.execute_sample(arguments)

    # Finish call
    generate_report(arguments["name"], logger)
    shutil.move(path_logfile, Path("DAJIN_Results", arguments["name"]))

    # Remove temporary files
    if not arguments["debug"]:
        remove_temporary_directory(arguments["name"])


################################################################################
# Batch mode
################################################################################


def discard_outputs(name: str, directory: str) -> None:
    """Remove the outputs of a sample or control that failed on the way, so that they are not included in the reports."""
    tempdir = Path(config.TEMP_ROOT_DIR, name)
    sample_name = fileio.sanitize_name(fastx_handler.extract_filename(directory))
    Path(tempdir, "result", f"{sample_name}.jsonl").unlink(missing_ok=True)
    for path_report in Path(tempdir, "report").glob("*"):
        shutil.rmtree(Path(path_report, sample_name), ignore_errors=True)


def validate_headers_of_batch_file(headers: set[str], filepath: str) -> None:
    """Validate the headers of a batch file."""
    required_headers = {"sample", "control", "allele", "name"}
    accepted_headers = {"sample", "control", "allele", "name", "genome", "genome_coordinate", "bed"}

    if not required_headers.issubset(headers):
        raise ValueError(
            f'{filepath} must contain "sample", "control", "allele" and "name" in the header. Currently, it contains {headers}.'
        )

    if not headers.issubset(accepted_headers):
        raise ValueError(
            f'Accepted header names of {filepath} are "sample", "control", "allele", "name", "genome", "genome_coordinate", or "bed". Currently, it contains {headers}.'
        )


def create_argument_dict(args: dict, server_urls: dict[str, str], is_control: bool) -> dict[str, str]:
    """Create a dictionary of arguments from the given headers and group."""
    args_update = deepcopy(args)

    args_update["threads"] = 1  # Set the number of threads to 1 for batch mode

    # Assign the "sample" field depending on whether it's a control or not
    if is_control:
        args_update["sample"] = args_update["control"]
    else:
        if args_update["sample"] == args_update["control"]:
            return {}  # Return an empty dict to indicate a skipped group

    # Handle genome coordinates (BED file takes precedence over genome ID)
    bed_file = args_update.get("genome_coordinate") or args_update.get("bed")

    if bed_file:
        # Ensure genome_coordinate is set for consistency
        args_update["genome_coordinate"] = bed_file
    elif args_update.get("genome"):
        args_update |= server_urls

    return args_update


def run_DAJIN2(
    groups: list[dict[str, str]],
    server_urls: dict[str, str],
    is_control: bool = True,
    num_workers: int = 1,
    no_filter: bool = False,
    progress_queue=None,
) -> list[str]:
    """Run DAJIN2 in parallel and return the failed controls or samples."""
    contents = []
    for args in groups:
        args = create_argument_dict(args, server_urls, is_control)
        if args:  # Add args to contents only if it's not an empty dict
            args["no_filter"] = no_filter  # Add no_filter to each args dict
            contents.append(args)

    # Analyze each directory once, even if the notations of the other columns (e.g., BED file paths) are different
    contents_unique = sorted({args["sample"]: args for args in contents}.values(), key=lambda x: x["sample"])

    if is_control:
        return multiprocess.run(core.execute_control, contents_unique, num_workers, progress_queue=progress_queue)
    else:
        return multiprocess.run(core.execute_sample, contents_unique, num_workers, progress_queue=progress_queue)


def execute_batch_mode(arguments: dict[str]):
    path_batchfile = fileio.convert_to_posix(arguments["file"])
    progress_queue = arguments.get("progress_queue")

    if not Path(path_batchfile).exists():
        raise FileNotFoundError(f"'{path_batchfile}' does not exist.")

    records = fileio.load_batchfile(path_batchfile)
    if not records:
        raise ValueError(f"{path_batchfile} contains no samples.")

    # Validate Column of the batch file
    headers = set(records[0].keys())
    validate_headers_of_batch_file(headers, path_batchfile)

    # Validate required values, while optional columns can be empty
    for record in records:
        empty_columns = [column for column in ("sample", "control", "allele", "name") if record[column] in (None, "")]
        if empty_columns:
            raise ValueError(f"{path_batchfile} contains empty values in {empty_columns}: {record}")
        input_validator.validate_name(record["name"])
        # Regard different notations of a path, such as "sample" and "./sample/", as the same directory.
        # ".." is kept because removing it changes the destination of a path that includes symbolic links.
        for column in ("sample", "control"):
            record[column] = str(Path(record[column]))
    input_validator.validate_names_do_not_overlap({record["name"] for record in records})

    # Validate contents and fetch genome urls
    server_urls = {}
    records.sort(key=lambda x: x["name"])
    for name, groups in groupby(records, key=lambda x: x["name"]):
        groups = list(groups)

        # Check for duplicate alleles for the same name to prevent confusion and errors. (https://github.com/akikuno/DAJIN2/issues/146)
        if len({g["allele"] for g in groups}) != 1:
            raise ValueError(
                f"Duplicate allele found for the same name: {name}. Please use unique name for each allele."
            )

        input_validator.validate_directory_names_are_unique(g[key] for g in groups for key in ("sample", "control"))
        input_validator.validate_samples_are_analyzed_once(groups)

        genome_coordinates = []
        for args in groups:
            # Validate contents in the batch file
            input_validator.validate_files(args["sample"], args["control"], args["allele"])

            # Validate BED file if provided
            path_bed = args.get("genome_coordinate") or args.get("bed")
            if path_bed:
                input_validator.validate_file_existence(path_bed)
                genome_coordinates.append(bed_handler.bed_to_genome_coordinates(path_bed))
            else:
                genome_coordinates.append(args.get("genome"))

            # Validate genome and fetch urls
            if args.get("genome") and not server_urls:
                server_urls = input_validator.get_available_servers()

        # The control and genome coordinates are shared by all the samples of the same name
        if any(coordinates != genome_coordinates[0] for coordinates in genome_coordinates):
            raise ValueError(
                f"Different genome coordinates were found for the same name: {name}. "
                "Please specify the same genome or BED file in all the rows of the same name, or use a unique name."
            )

    # Run DAJIN2
    failed_samples: list[str] = []
    for name, groups in groupby(records, key=lambda x: x["name"]):
        groups: list[dict[str, str]] = list(groups)
        # Set logging to export log to stderr and file
        config.reset_logging()
        path_logfile = config.get_logfile()
        log_level = logging.DEBUG if arguments["debug"] else logging.INFO
        logger = config.set_logging(path_logfile, level=log_level)
        os.environ["DAJIN2_LOGFILE"] = str(path_logfile)
        os.environ["DAJIN2_LOGLEVEL"] = logging.getLevelName(log_level)

        logger.info(f"\N{RUNNER} Start running DAJIN2 version {DAJIN_VERSION}")
        logger.info(f"\N{PERSONAL COMPUTER} {' '.join(sys.argv)}")
        logger.info(f"\N{LEFT-POINTING MAGNIFYING GLASS} Handling {name}")

        remove_previous_results(name)

        # Run DAJIN2
        failed_controls = run_DAJIN2(
            groups,
            server_urls,
            is_control=True,
            num_workers=arguments["threads"],
            no_filter=arguments["no_filter"],
            progress_queue=progress_queue,
        )
        # Samples cannot be analyzed without their controls
        failed = [
            f"{group['sample']} (control: {group['control']})"
            for group in groups
            if group["control"] in failed_controls
        ]
        failed_samples_of_name = run_DAJIN2(
            [group for group in groups if group["control"] not in failed_controls],
            server_urls,
            is_control=False,
            num_workers=arguments["threads"],
            no_filter=arguments["no_filter"],
            progress_queue=progress_queue,
        )

        failed += failed_samples_of_name
        for directory in failed_controls + failed_samples_of_name:
            discard_outputs(name, directory)

        # Finish call
        if any(Path("DAJIN_Results", ".tempdir", name, "result").glob("*.jsonl")):
            generate_report(name, logger)
        if failed:
            logger.error(f"{name}: the following samples could not be analyzed: {', '.join(failed)}")
            failed_samples += [f"{name}: {sample}" for sample in failed]
        Path("DAJIN_Results", name).mkdir(parents=True, exist_ok=True)
        shutil.move(path_logfile, Path("DAJIN_Results", name))
        if not arguments["debug"]:
            # The directory does not exist when all the controls fail at the beginning
            if Path(config.TEMP_ROOT_DIR, name).exists():
                remove_temporary_directory(name)
        os.environ.pop("DAJIN2_LOGFILE", None)
        os.environ.pop("DAJIN2_LOGLEVEL", None)

    if failed_samples:
        # Notify the failure after all the other samples are analyzed
        raise RuntimeError(
            "The following samples could not be analyzed, and are not included in the reports. "
            f"Please see the log files in {config.DAJIN_RESULTS_DIR} for details.\n" + "\n".join(failed_samples)
        )


def execute():
    parser = argparse.ArgumentParser()

    ###############################################################################
    # Single mode
    ###############################################################################

    parser.add_argument("-s", "--sample", type=str, help="Path to a sample directory including FASTQ file")
    parser.add_argument("-c", "--control", type=str, help="Path to a control directory including FASTQ file")
    parser.add_argument("-a", "--allele", type=str, help="Path to a FASTA file")
    parser.add_argument(
        "-n",
        "--name",
        type=str,
        help="Output directory name inside DAJIN_Results. An existing directory of the same name is replaced",
        default="Results",
    )
    parser.add_argument(
        "-g", "--genome", type=str, default=None, help="Reference genome ID (e.g hg38, mm39) [default: '']"
    )
    parser.add_argument(
        "-b",
        "--bed",
        type=str,
        default=None,
        dest="genome_coordinate",
        help="Path to BED6 file containing genomic coordinates [default: '']",
    )
    parser.add_argument("-t", "--threads", type=int, default=1, help="Number of threads [default: 1]")
    parser.add_argument(
        "--no-filter", action="store_true", help="Disable minor allele filtering (keep alleles <0.5%%)"
    )
    parser.add_argument("-v", "--version", action="version", version=f"DAJIN2 version {DAJIN_VERSION}")
    parser.add_argument("-d", "--debug", action="store_true", help=argparse.SUPPRESS)

    ###############################################################################
    # Batch mode
    ###############################################################################

    def batchmode(args):
        arguments = {}
        arguments["file"] = args.file
        arguments["threads"] = input_validator.update_threads(int(args.threads))
        arguments["no_filter"] = args.no_filter
        arguments["debug"] = args.debug
        execute_batch_mode(arguments)

    subparser = parser.add_subparsers()
    parser_batch = subparser.add_parser("batch", help="DAIJN2 batch mode")
    parser_batch.add_argument("-f", "--file", required=True, type=str, help="CSV or Excel file.")
    parser_batch.add_argument("-t", "--threads", default=1, type=int, help="Number of threads [default: 1]")
    parser_batch.add_argument(
        "--no-filter", action="store_true", help="Disable minor allele filtering (keep alleles <0.5%%)"
    )
    parser_batch.add_argument("-d", "--debug", action="store_true", help=argparse.SUPPRESS)
    parser_batch.set_defaults(handler=batchmode)

    ###############################################################################
    # GUI mode
    ###############################################################################

    def guimode(args):
        gui.execute()

    parser_gui = subparser.add_parser("gui", help="DAIJN2 GUI mode")
    parser_gui.set_defaults(handler=guimode)

    ###############################################################################
    # Parse arguments
    ###############################################################################

    args = parser.parse_args()

    if hasattr(args, "handler"):
        args.handler(args)
    else:
        if args.sample is None:
            parser.error("the following arguments are required: -s/--sample")
        if args.control is None:
            parser.error("the following arguments are required: -c/--control")
        if args.allele is None:
            parser.error("the following arguments are required: -a/--allele")
        if args.name is None:
            parser.error("the following arguments are required: -n/--name")

        arguments = {}
        arguments["sample"] = args.sample
        arguments["control"] = args.control
        arguments["allele"] = args.allele
        arguments["name"] = args.name
        arguments["genome"] = args.genome
        arguments["genome_coordinate"] = args.genome_coordinate
        arguments["threads"] = input_validator.update_threads(int(args.threads))
        arguments["no_filter"] = args.no_filter
        arguments["debug"] = args.debug

        execute_single_mode(arguments)


if __name__ == "__main__":
    execute()
