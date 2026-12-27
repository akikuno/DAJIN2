from __future__ import annotations

import os
import time
import unicodedata
from collections.abc import Iterable
from pathlib import Path, PureWindowsPath
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

import mappy
import pysam

from DAJIN2.utils import config
from DAJIN2.utils.bed_handler import BEDError, bed_to_genome_coordinates
from DAJIN2.utils.fastx_handler import extract_filename
from DAJIN2.utils.fileio import read_fasta

########################################################################
# To accommodate cases where a user might input negative values or
# excessively large values, update the number of threads
# from "1" to "max cpu threads - 1".
########################################################################


def update_threads(threads: int) -> int:
    available_threads = os.cpu_count() - 1
    threads_updated = max(1, min(threads, available_threads))
    return threads_updated


########################################################################
# Check if the output directory is inside DAJIN_Results.
########################################################################


MAX_BYTES_OF_DIRECTORY_NAME = 255  # The limit of common file systems


def split_name(name: str) -> list[str]:
    """Split an output name into directory names. Backslashes are also separators for Windows."""
    return name.replace("\\", "/").rstrip("/").split("/")


def validate_name(name: str) -> None:
    """Raise ValueError unless `name` is a directory inside DAJIN_Results.

    An existing directory of the same name is deleted before the analysis,
    so names such as "..", ".", and absolute paths must not be accepted.
    """
    if not isinstance(name, str):
        raise ValueError(f"Invalid name: {name!r}. The name must be text.")

    message = (
        f"Invalid name: {name!r}. The name is an output directory inside {config.DAJIN_RESULTS_DIR}, "
        "so absolute paths, names starting with '.', and symbolic links are not accepted."
    )
    is_unsafe = any(not directory.strip() or directory.strip().startswith(".") for directory in split_name(name))
    if is_unsafe or PureWindowsPath(name).drive or "\0" in name:
        raise ValueError(message)
    if any(len(os.fsencode(directory)) > MAX_BYTES_OF_DIRECTORY_NAME for directory in split_name(name)):
        raise ValueError(f"The name is too long (more than {MAX_BYTES_OF_DIRECTORY_NAME} bytes): {name!r}")

    # The roots can be symbolic links (e.g. to another disk), but links below them can lead to other directories
    for path_root in (config.DAJIN_RESULTS_DIR, config.TEMP_ROOT_DIR, config.GUI_UPLOAD_ROOT_DIR):
        path_root = path_root.resolve()
        if Path(path_root, name).resolve() != Path(path_root, name):
            raise ValueError(message)


def validate_names_do_not_overlap(names: set[str]) -> None:
    """Raise ValueError if different names lead to the same directory or to a directory inside another one.

    Upper and lower cases are not distinguished because they are the same directory on Windows and macOS.
    """
    directories = {}
    for name in sorted(names):
        key = tuple(unicodedata.normalize("NFC", directory).casefold() for directory in split_name(name))
        if key in directories:
            raise ValueError(f"The names {directories[key]!r} and {name!r} lead to the same output directory.")
        directories[key] = name

    for key, name in directories.items():
        for i in range(1, len(key)):
            if key[:i] in directories:
                raise ValueError(f"The output directory of {name!r} is inside that of {directories[key[:i]]!r}.")


########################################################################
# Check if the sample is in the proper format.
########################################################################


def validate_file_existence(path_file: str) -> None:
    if not Path(path_file).exists():
        raise FileNotFoundError(f"{path_file} is not found")


def return_file_extension(path_file: Path) -> str:
    extensions = [".fastq", ".fastq.gz", ".fq", ".fq.gz", ".fasta", ".fasta.gz", ".fa", ".fa.gz", ".bam"]
    file_suffixes = "".join(path_file.suffixes)  # Combine all suffixes into a single string

    for ext in extensions:
        if file_suffixes == ext:
            return ext

    raise ValueError(
        f"{path_file} requires extensions either .fastq, .fastq.gz, .fq, .fq.gz, .fasta, .fasta.gz, .fa, .fa.gz, or .bam"
    )


# Varidate if the file is in the proper format viewing top 100 lines
def validate_fastq_content(path_fastq: str) -> None:
    try:
        headers, seqs, quals = zip(*[(n, s, q) for i, (n, s, q) in enumerate(mappy.fastx_read(path_fastq)) if i < 100])
        # Remove empty elements
        headers = [header for header in headers if header]
        seqs = [seq for seq in seqs if seq]
        quals = [qual for qual in quals if qual]

        if not (len(headers) == len(seqs) == len(quals) > 0):
            raise ValueError

    except ValueError:
        raise ValueError(f"{path_fastq} is not a proper FASTQ format")


def validate_fasta_content(path_fasta: str, allele_file: bool = False) -> None:
    try:
        headers, seqs = zip(
            *[(record["identifier"], record["sequence"]) for record in read_fasta(path_fasta)]
        )  # Remove empty elements
        headers = [header for header in headers if header]
        seqs = [seq for seq in seqs if seq]

        if len(headers) != len(seqs) or not headers:
            raise ValueError

    except ValueError:
        raise ValueError(f"{path_fasta} is not a proper FASTA format")

    if len(headers) != len(set(headers)):
        raise ValueError(f"{path_fasta} must include unique identifiers")

    if allele_file and "control" not in headers:
        raise ValueError(f"One of the headers in the {path_fasta} must be '>control'")


def validate_bam_content(path_bam: str) -> None:
    try:
        _ = pysam.AlignmentFile(path_bam, "rb", check_sq=False)
    except ValueError:
        raise ValueError(f"{path_bam} is not a proper BAM format")


def validate_directory_names_are_unique(paths: Iterable[str]) -> None:
    """Raise ValueError if different sample or control directories have the same name within an analysis.

    The directory names identify the samples in the results and intermediate files,
    so reads and results are mixed between directories such as "run1/barcode01" and "run2/barcode01".
    """
    directories = {}
    for path in sorted(set(paths)):
        name = unicodedata.normalize("NFC", extract_filename(path)).casefold()
        if name in directories and Path(directories[name]).resolve() == Path(path).resolve():
            raise ValueError(
                f"'{directories[name]}' and '{path}' are the same directory. Please write its path in the same way."
            )
        if name in directories:
            raise ValueError(
                f"'{directories[name]}' and '{path}' are regarded as the same sample because the directory names "
                "before the first dot are the same. Please rename one of the directories. In a batch file, "
                "samples in different rows can also be separated by different names in the 'name' column."
            )
        directories[name] = path


def validate_samples_are_analyzed_once(records: list[dict[str, str]]) -> None:
    """Raise ValueError if a sample is listed with different conditions, because the results are saved in the same place."""
    conditions = {}
    for record in records:
        if conditions.setdefault(record["sample"], record) != record:
            raise ValueError(
                f"The sample '{record['sample']}' is listed more than once with different conditions "
                f"for the same name: {record['name']}. Please use a unique name for each condition."
            )


def validate_files(SAMPLE: str, CONTROL: str, ALLELE: str) -> None:
    for path_directory in [CONTROL, SAMPLE]:
        extentions = {return_file_extension(path_fastx) for path_fastx in Path(path_directory).iterdir()}
        if len(extentions) == 1:
            extention = next(iter(extentions))
        else:
            raise ValueError(
                f"{path_directory} contains multiple extensions. Please check if there are any incorrect files."
            )

        fasta_extensions = {".fasta", ".fa", ".fasta.gz", ".fa.gz"}
        fastq_extentions = {".fastq", ".fq", ".fastq.gz", ".fq.gz"}
        if extention in fasta_extensions:
            _ = [validate_fasta_content(str(path_fastx)) for path_fastx in Path(path_directory).iterdir()]
        elif extention in fastq_extentions:
            _ = [validate_fastq_content(str(path_fastx)) for path_fastx in Path(path_directory).iterdir()]
        else:
            _ = [validate_bam_content(str(path_bam)) for path_bam in Path(path_directory).iterdir()]

    validate_file_existence(ALLELE)
    validate_fasta_content(ALLELE, allele_file=True)


########################################################################
# Check genome and UCSC server
# Required to fetch genome coordinates for BAM files; roles of each server:
# - Blat: genome coordinates for BAM output
# - Goldenpath: required for chrom.sizes
########################################################################


def fetch_html(url: str, timeout: int = 10, retries: int = 5) -> str:
    """
    Fetch HTML with optional retries and clearer error messages.
    """
    for attempt in range(1, retries + 1):
        try:
            with urlopen(url, timeout=timeout) as response:
                return response.read().decode("utf-8", "ignore")
        except (HTTPError, URLError, TimeoutError):
            if attempt < retries:
                time.sleep(1)
                continue
            else:
                return ""


def format_url(key: str, url: str) -> str:
    return url + "/hg38" if key == "goldenpath" else url


def get_first_available_url(key: str, urls: list[str]) -> str | None:
    search_keys = {"gggenome": "hg38", "goldenpath": "bigZips"}
    return next((url for url in urls if search_keys[key] in fetch_html(format_url(key, url))), None)


def get_available_servers() -> dict[str, str]:
    server_lists = {
        "gggenome": [
            "https://gggenome.dbcls.jp/",
        ],
        "goldenpath": [
            "https://hgdownload.soe.ucsc.edu/goldenPath",
            "https://hgdownload.gi.ucsc.edu/goldenPath",
        ],
    }

    available_servers = {key: get_first_available_url(key, urls) for key, urls in server_lists.items()}

    error_messages = {
        "gggenome": """
        GGGenome servers are currently down, or their SSL certificates cannot be verified.
        To avoid accessing the site, please consider specifying the -b/--bed option.
        Ref: 'https://github.com/akikuno/DAJIN2#using-bed-files-for-genomic-coordinates'
        """,
        "goldenpath": """
        All UCSC GoldenPath servers are currently down, or their SSL certificates cannot be verified.
        To avoid accessing the site, please consider specifying the -b/--bed option.
        Ref: 'https://github.com/akikuno/DAJIN2#using-bed-files-for-genomic-coordinates'
        """,
    }

    for key, message in error_messages.items():
        if available_servers[key] is None:
            raise URLError(message)

    return available_servers


########################################################################
# BED file validation
########################################################################


def validate_bed_file(bed_path: str) -> None:
    """
    Validate BED file.

    Args:
        bed_path: Path to BED file
        genome: Optional genome assembly name

    Returns:
        Dictionary in DAJIN2 genome_coordinates format:
        {
            "genome": genome,
            "chrom": chromosome,
            "start": start_position,
            "end": end_position,
            "strand": strand,
            "chrom_size": chrom_size
        }

    Raises:
        FileNotFoundError: If BED file doesn't exist
        ValueError: If BED file is invalid
    """

    try:
        validate_file_existence(bed_path)

        # Check file extension
        path_bed = Path(bed_path)
        valid_extensions = [".bed", ".bed.gz"]
        file_suffixes = "".join(path_bed.suffixes).lower()

        if not any(file_suffixes.endswith(ext) for ext in valid_extensions):
            raise ValueError(f"BED file must have .bed or .bed.gz extension, got: {bed_path}")

        bed_to_genome_coordinates(bed_path)

    except BEDError as e:
        raise ValueError(f"Invalid BED file format: {e}")
    except Exception as e:
        raise ValueError(f"Error processing BED file {bed_path}: {e}")
