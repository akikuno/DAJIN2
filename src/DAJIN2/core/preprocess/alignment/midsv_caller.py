from __future__ import annotations

import shutil
import sys
from collections.abc import Iterable, Iterator
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

import midsv

from DAJIN2.core.preprocess.alignment.junction_realigner import realign_junctions_of_reads
from DAJIN2.utils import fileio, midsv_handler, sam_handler
from DAJIN2.utils.allele_handler import to_allele_key


def iterate_alignments_by_qname(path_sam: Path) -> Iterator[tuple[str, list[tuple[int, int, str]]]]:
    """Yield (FLAG, POS, CIGAR) of each read. Alignments of a read are consecutive in a SAM file."""
    records = (record for record in fileio.read_sam(path_sam) if not record[0].startswith("@"))
    for qname, group in groupby(records, key=lambda record: record[0]):
        yield qname, [(int(record[1]), int(record[3]), record[5]) for record in group]


def _calculate_overlap(intervals: list[tuple[int, int]]) -> int:
    """Calculate how many positions are covered redundantly by half-open intervals."""
    overlap = 0
    max_end = 0
    for start, end in sorted(intervals):
        overlap += max(0, min(max_end, end) - start)
        max_end = max(max_end, end)
    return overlap


def calculate_duplicated_length(alignments: list[tuple[int, int, str]]) -> int:
    """
    Calculate the number of read bases that split alignments place on more than one reference position.

    For example, a read with a single copy of a sequence can be aligned to both copies of a tandem duplication.
    Bases that also overlap on the reference are excluded because they are merged into one MIDSV tag.
    """
    if len(alignments) == 1:
        return 0

    query_intervals = []
    reference_intervals = []
    for flag, position, cigar in alignments:
        operations = [(int(c[:-1]), c[-1]) for c in sam_handler.split_cigar(cigar)]
        if is_reverse_strand(flag):
            operations.reverse()
        clipped_length, operation = operations[0]
        query_start = clipped_length if operation in "SH" else 0
        query_length = sum(length for length, operation in operations if operation in "MI=X")
        query_intervals.append((query_start, query_start + query_length))
        reference_intervals.append((position, position + sam_handler.calculate_alignment_length(cigar)))

    return max(0, _calculate_overlap(query_intervals) - _calculate_overlap(reference_intervals))


def extract_best_preset(path_sam_files: list[Path]) -> dict[str, str]:
    """
    Select the preset with the longest alignment length for each read, ignoring duplicated bases. Ties prefer map-ont.

    Only the best score of each read is kept, because holding the alignments of all reads and presets requires a
    large amount of memory.
    """
    best_scores: dict[str, tuple[int, bool]] = {}
    best_preset: dict[str, str] = {}
    for path in path_sam_files:
        preset = sys.intern(path.stem)
        for qname, alignments in iterate_alignments_by_qname(path):
            duplicated_length = calculate_duplicated_length(alignments)
            alignment_length = sum(sam_handler.calculate_alignment_length(cigar) for *_, cigar in alignments)
            score = (alignment_length - duplicated_length, preset == "map-ont")
            if qname not in best_scores or score > best_scores[qname]:
                best_scores[qname] = score
                best_preset[qname] = preset
    return best_preset


def extract_best_alignments(path_sam_files: list[Path], best_preset: dict[str, str]) -> Iterator[list[str]]:
    """Yield the headers and the alignments of the best preset of each read."""
    for i, path in enumerate(path_sam_files):
        for record in fileio.read_sam(path):
            if record[0].startswith("@"):
                if i == 0:
                    yield record
            elif best_preset.get(record[0]) == path.stem:
                yield record


def write_sam(alignments: Iterable[list[str]], path_output: Path) -> Path:
    path_output.parent.mkdir(parents=True, exist_ok=True)
    with open(path_output, "w") as f:
        for record in alignments:
            f.write("\t".join(record) + "\n")
    return path_output


def transform_to_midsv_format(path_sam: Path, num_reads: int = 1000) -> Iterator[dict]:
    """
    Convert SAM to MIDSV in ascending order of QNAME.

    `midsv.transform` loads the whole SAM file into memory, so the file is divided by reads beforehand.
    """
    qnames = sorted({qname for qname, _ in iterate_alignments_by_qname(path_sam)})
    chunk_by_qname = {qname: i // num_reads for i, qname in enumerate(qnames)}
    num_chunks = (len(qnames) + num_reads - 1) // num_reads

    with TemporaryDirectory(dir=path_sam.parent) as temporary_directory:
        paths_chunk = [Path(temporary_directory, f"{i}.sam") for i in range(num_chunks)]
        files = [open(path, "w") for path in paths_chunk]
        try:
            for record in fileio.read_sam(path_sam):
                line = "\t".join(record) + "\n"
                if record[0].startswith("@"):
                    for f in files:
                        f.write(line)
                else:
                    files[chunk_by_qname[record[0]]].write(line)
        finally:
            for f in files:
                f.close()
        for path in paths_chunk:
            yield from midsv.transform(path_sam=path, qscore=False, keep={"FLAG"})
            path.unlink()


def _find_n_boundaries(midsv_tags: list[str]) -> tuple[int, int]:
    """Find boundaries of contiguous MIDSV tokens whose reference base is =N."""

    # Find the left boundary
    left_idx_n = 0
    for char in midsv_tags:
        if not midsv_handler.is_n_tag(char):
            break
        left_idx_n += 1

    # Find the right boundary
    right_idx_n = len(midsv_tags) - 1
    for char in reversed(midsv_tags):
        if not midsv_handler.is_n_tag(char):
            break
        right_idx_n -= 1

    return left_idx_n - 1, right_idx_n + 1


def replace_internal_n_to_d(midsv_sample: Iterator[list[dict]], sequence: str) -> Iterator[list[dict]]:
    """
    Replace internal MIDSV tokens whose reference base is '=N' with deletion tags.
    This function modifies the 'MIDSV' field in the input sample. It identifies
    the boundaries of consecutive unknown-reference tokens and replaces internal
    ones with the corresponding character from the provided sequence. Boundary
    unknown-reference tokens remain unchanged.
    """
    for samp in midsv_sample:
        midsv_tags = samp["MIDSV"].split(",")

        left_idx_n, right_idx_n = _find_n_boundaries(midsv_tags)

        for j, (cs, seq_char) in enumerate(zip(midsv_tags, sequence)):
            if left_idx_n < j < right_idx_n and midsv_handler.is_n_tag(cs):
                midsv_tags[j] = f"-{seq_char}"

        samp["MIDSV"] = ",".join(midsv_tags)
        yield samp


def is_reverse_strand(flag: int) -> bool:
    """
    Determines if the read is mapped to the reverse strand.
    """
    # Check if the bit 4 (0-based) is set
    return bool(flag & 16)


def convert_flag_to_strand(midsv_sample: Iterator[list[dict]]) -> Iterator[list[dict]]:
    """Convert FLAG to STRAND (+ or -)"""
    for samp in midsv_sample:
        samp["STRAND"] = "-" if is_reverse_strand(int(samp["FLAG"])) else "+"
        del samp["FLAG"]
        yield samp


def filter_samples_by_n_proportion(midsv_sample: Iterator[dict], threshold: int = 95) -> Iterator[list[dict]]:
    """Filter reads with a high proportion of MIDSV tokens whose reference base is '=N'."""
    for samp in midsv_sample:
        midsv_tags = samp.get("MIDSV", "").split(",")
        total = len(midsv_tags)
        if total == 0:
            continue
        n_count = sum(1 for tag in midsv_tags if midsv_handler.is_n_tag(tag))
        n_percentage = n_count / total * 100
        if n_percentage < threshold:
            yield samp


###########################################################
# convert_consecutive_indels_to_match
###########################################################


def convert_consecutive_indels_to_match(midsv: str) -> str:
    i = 0
    midsv_reversed = midsv.split(",")[::-1]
    while i < len(midsv_reversed):
        current_cs = midsv_reversed[i]

        if not current_cs.startswith("+"):
            i += 1
            continue

        insertions = [base.lstrip("+") for base in current_cs.split("|")[:-1]][::-1]

        # Extract deletions
        deletions = []

        for j in range(1, len(insertions) + 1):
            if i + j >= len(midsv_reversed):
                break

            next_cs = midsv_reversed[i + j]

            if not next_cs.startswith("-"):
                break

            deletions.append(next_cs.lstrip("-"))

        if insertions != deletions:
            i += 1
            continue

        # Format insertions
        midsv_reversed[i] = current_cs.split("|")[-1]

        # Format deletions
        for k, _ in enumerate(insertions, 1):
            midsv_reversed[i + k] = midsv_reversed[i + k].replace("-", "=")

        i += len(insertions) + 1

    return ",".join(midsv_reversed[::-1])


def convert_consecutive_indels(midsv_sample: Iterator) -> Iterator[list[dict]]:
    """
    Due to alignment errors, there can be instances where a true match is mistakenly replaced with "insertion following a deletion".
    For example, although it should be "=C,=T", it gets replaced by "-C,+C|=T". In such cases, a process is performed to revert it back to "=C,=T".
    """
    for m in midsv_sample:
        m["MIDSV"] = convert_consecutive_indels_to_match(m["MIDSV"])
        yield m


def append_best_preset(midsv_sample: list[dict], best_preset: dict[str, str]) -> Iterator[dict]:
    for m in midsv_sample:
        qname = m["QNAME"]
        if qname in best_preset:
            m["PRESET"] = best_preset[qname]
        yield m


###########################################################
# main
###########################################################


def generate_midsv(ARGS, is_control: bool = False, is_sv: bool = False) -> None:
    name = ARGS.control_name if is_control else ARGS.sample_name

    for allele, sequence in ARGS.fasta_alleles.items():
        allele_key = to_allele_key(allele)
        # Skip if sam file does not exist
        if not Path(ARGS.tempdir, name, "sam", allele_key).exists():
            continue

        path_midsv_directory = Path(ARGS.tempdir, name, "midsv", allele_key)
        path_midsv_directory.mkdir(parents=True, exist_ok=True)
        path_output_jsonl = Path(path_midsv_directory, f"{name}_midsv.jsonl")
        # Skip if midsv jsonl already exists and is not empty
        if path_output_jsonl.exists() and path_output_jsonl.stat().st_size > 0:
            continue

        if is_control and is_sv:
            # Set the destination for midsv as `barcode01/midsv/insertion1/barcode02_midsv.jsonl`
            # when control is barcode01, sample is barcode02, and the allele is insertion1.
            path_sam_files = list(Path(ARGS.tempdir, name, "sam", allele_key).glob(f"{ARGS.sample_name}_*.sam"))
            path_midsv_output = Path(ARGS.tempdir, name, "midsv", allele_key, f"{ARGS.sample_name}_midsv.jsonl")
        else:
            # Set the destination for midsv as `barcode02/midsv/insertion1/barcode02_midsv.jsonl`
            # when the sample is barcode02 and the allele is insertion1.
            path_sam_files = list(Path(ARGS.tempdir, name, "sam", allele_key).glob("*.sam"))
            path_midsv_output = Path(ARGS.tempdir, name, "midsv", allele_key, f"{name}_midsv.jsonl")

        best_preset = extract_best_preset(path_sam_files)

        # Remove path_midsv_directory if there are no alignments
        if not best_preset:
            shutil.rmtree(path_midsv_directory, ignore_errors=True)
            continue

        best_sam_name = f"{ARGS.sample_name}_best.sam" if is_control and is_sv else f"{name}_best.sam"
        path_best_sam = write_sam(
            extract_best_alignments(path_sam_files, best_preset), Path(path_midsv_directory, best_sam_name)
        )
        midsv_chaind = transform_to_midsv_format(path_best_sam)
        midsv_sample = replace_internal_n_to_d(midsv_chaind, sequence)
        midsv_sample = realign_junctions_of_reads(midsv_sample)
        midsv_sample = convert_flag_to_strand(midsv_sample)
        midsv_sample = filter_samples_by_n_proportion(midsv_sample)
        midsv_sample = convert_consecutive_indels(midsv_sample)
        midsv_sample = append_best_preset(midsv_sample, best_preset)
        fileio.write_jsonl(midsv_sample, path_midsv_output)
