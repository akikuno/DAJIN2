from __future__ import annotations

import statistics
import zlib
from collections import Counter, defaultdict
from itertools import chain
from pathlib import Path

import numpy as np
from rapidfuzz.distance import Levenshtein

from DAJIN2.core.clustering.clustering import optimize_labels
from DAJIN2.core.preprocess.structural_variants.sv_handler import (
    add_unique_allele_keys,
    extract_unique_sv,
    save_fasta,
    save_midsv,
)
from DAJIN2.utils import fileio
from DAJIN2.utils.allele_handler import to_allele_key
from DAJIN2.utils.midsv_handler import convert_midsvs_to_sequence, is_inversion_tag

MIN_LARGE_INSERTION = 50
MAX_READS_FOR_CONSENSUS = 100
MAX_DIFFERENCE_IN_SIZE = 0.1
MAX_ITERATIONS = 5

###############################################################################
# Extract features for clustering
# Features: The start index of the SV and the size of the SV
###############################################################################


def group_similar_indices(index_of_sv: list[int], distance: int = 5, min_coverage: float = 5.0) -> list[list[int]]:
    """The presence of indels causes shifts in the start index of SVs detected by Nanopore.
    To correct these shifts, group SV start indices that are within a specified distance of each other."""
    index_of_sv.sort()
    groups = []
    current_group = []
    for key in index_of_sv:
        if not current_group or key - current_group[-1] <= distance:
            current_group.append(key)
        else:
            groups.append(current_group)
            current_group = [key]

    if current_group:
        groups.append(current_group)

    return [group for group in groups if len(group) > min_coverage]


def define_index_converter(index_grouped: list[list[int]]) -> dict[int, int]:
    index_converter = {}
    for group in index_grouped:
        value = Counter(group).most_common()[0][0]
        index_converter |= dict.fromkeys(group, value)
    return index_converter


def get_index_and_sv_size(
    misdv_string: str, sv_type: str, mutation_loci: list[set[str]], index_converter: dict[int, int] = None
) -> dict[int, int]:
    """Return a dictionary with the start index and SV size"""

    tags = misdv_string.split(",")
    result = {}
    i = 0

    while i < len(tags):
        sv_size = 0
        start_index = None

        if sv_type == "deletion":
            while i < len(tags) and tags[i].startswith("-") and "-" in mutation_loci[i]:
                sv_size += 1
                i += 1

        elif sv_type == "inversion":
            while i < len(tags) and is_inversion_tag(tags[i]):
                sv_size += 1
                i += 1

        elif sv_type == "insertion" and tags[i].startswith("+"):
            num_inserted = tags[i].count("|")
            # Large insertions are not sequence errors. A minor allele can be missed by the mutation loci,
            # and its reads would be regarded as the control.
            if "+" in mutation_loci[i] or num_inserted >= MIN_LARGE_INSERTION:
                start_index = i
                sv_size = num_inserted

        if sv_size < 10:
            i += 1
            continue

        start_index = start_index if start_index is not None else i - sv_size

        if index_converter is None:
            result |= {start_index: sv_size}
        elif start_index in index_converter:
            start_index = index_converter[start_index]
            result |= {start_index: sv_size}

        i += 1

    return result


def extract_features(index_and_sv_size: list[dict[int, int]], all_sv_index: set[str]) -> np.ndarray:
    sv_size_features = []

    for record in index_and_sv_size:
        sv_size = dict.fromkeys(all_sv_index, 0)
        sv_size |= record
        sv_size_features.append(sv_size)

    index_of_sv = sorted({key for record in sv_size_features for key in record.keys()})
    return np.array([[record.get(i, 0) for i in index_of_sv] for record in sv_size_features])


###############################################################################
# main
###############################################################################


# Data Loading
def load_data(tempdir, sample_name, control_name):
    control_key = to_allele_key("control")
    mutation_loci = fileio.load_pickle(
        Path(tempdir, sample_name, "mutation_loci", control_key, "mutation_loci.pickle")
    )
    path_midsv_sample = Path(tempdir, sample_name, "midsv", control_key, f"{sample_name}_midsv.jsonl")
    path_midsv_control = Path(tempdir, control_name, "midsv", control_key, f"{control_name}_midsv.jsonl")
    coverage_sample = fileio.count_newlines(path_midsv_sample)
    coverage_control = fileio.count_newlines(path_midsv_control)

    return mutation_loci, path_midsv_sample, path_midsv_control, coverage_sample, coverage_control


def process_sv_indices(path_midsv, sv_type, mutation_loci, coverage) -> dict[int, int]:
    """Process SV indices and group them based on proximity."""
    index_of_sv = [
        list(get_index_and_sv_size(m["MIDSV"], sv_type, mutation_loci, None).keys())
        for m in fileio.read_jsonl(path_midsv)
    ]
    index_of_sv = sorted(chain.from_iterable(index_of_sv))
    grouped_indices = group_similar_indices(index_of_sv, distance=5, min_coverage=max(5, coverage * 0.05))

    return define_index_converter(grouped_indices)


def extract_sv_features(midsv_path, sv_type, mutation_loci, index_converter) -> list[dict[int, int]]:
    """Extract SV start indices and sizes."""
    return [
        get_index_and_sv_size(m["MIDSV"], sv_type, mutation_loci, index_converter)
        for m in fileio.read_jsonl(midsv_path)
    ]


def get_sv_index_by_label(labels, index_and_sv_size_sample) -> dict[int, list[dict[int, int]]]:
    sv_index_by_label = defaultdict(set)
    for label, record in zip(labels, index_and_sv_size_sample):
        sv_index_by_label[label] |= record.keys()

    index_and_sv_size_by_label = defaultdict(list)
    for label, record in zip(labels, index_and_sv_size_sample):
        sv_index = sv_index_by_label[label]
        sv_size = dict.fromkeys(sv_index, 0)
        sv_size |= record
        index_and_sv_size_by_label[label].append(sv_size)

    return dict(index_and_sv_size_by_label)


def remove_invalid_sv(midsv_by_label: dict[int, list[str]]) -> dict[int, list[str]]:
    """
    If the first or last index is deletion (starts with '-'), exclude the SV.
    """
    return {
        label: tag for label, tag in midsv_by_label.items() if not (tag[0].startswith("-") or tag[-1].startswith("-"))
    }


def convert_to_inserted_sequence(insertion_tag: str) -> str:
    return "".join(tag[1] for tag in insertion_tag.split("|")[:-1])


def polish_sequence(draft: str, sequences: list[str]) -> str:
    """Correct the draft by the majority of the sequences aligned to it."""
    bases = [Counter() for _ in draft]
    insertions = [Counter() for _ in range(len(draft) + 1)]
    for sequence in sequences:
        for tag, start_draft, end_draft, start, end in Levenshtein.opcodes(draft, sequence):
            if tag == "insert":
                insertions[start_draft][sequence[start:end]] += 1
            else:
                aligned = sequence[start:end] or [""] * (end_draft - start_draft)  # Empty when the bases are deleted
                for i, base in zip(range(start_draft, end_draft), aligned):
                    bases[i][base] += 1

    polished = []
    for i, insertion in enumerate(insertions):
        if insertion:
            inserted, count = max(insertion.items(), key=lambda x: (x[1], x[0]))
            if count > len(sequences) / 2:
                polished.append(inserted)
        if i < len(draft):
            polished.append(max(bases[i], key=lambda base: (bases[i][base], base == draft[i], base)))
    return "".join(polished)


def select_sequences(counts: Counter) -> list[str]:
    """Select sequences at random. The result does not depend on the order of the reads."""
    sequences = [(zlib.crc32(f"{i}{seq}".encode()), seq) for seq, count in counts.items() for i in range(count)]
    return [seq for _, seq in sorted(sequences)[:MAX_READS_FOR_CONSENSUS]]


def call_consensus_insertion(insertion_tags: Counter, size: int) -> str | None:
    """
    Call the consensus of inserted sequences (e.g. "+A|+C|=G").

    Every read of a large insertion has sequencing errors, so that the most frequent sequence is not always correct.
    """
    counts = Counter({tag: count for tag, count in insertion_tags.items() if tag.count("|") == size})
    if not counts:
        return None
    draft_tag = max(counts, key=lambda tag: (counts[tag], tag))
    draft = convert_to_inserted_sequence(draft_tag)
    counts_sequences = Counter()
    for tag, count in insertion_tags.items():
        counts_sequences[convert_to_inserted_sequence(tag)] += count
    sequences = select_sequences(counts_sequences)
    for _ in range(MAX_ITERATIONS):
        polished = polish_sequence(draft, sequences)
        if polished == draft:
            break
        draft = polished
    return "|".join([*(f"+{base}" for base in draft), draft_tag.split("|")[-1]])


def select_sv_size(counts: dict[int, int]) -> int:
    """
    Return the most frequent size.

    Sizes vary between reads because of sequencing errors. When two or more sizes are equally frequent, the one closest
    to the median is used, so that the result does not depend on the order of reads.
    """
    median = statistics.median_low(Counter(counts).elements())
    return max(counts, key=lambda size: (counts[size], -abs(size - median), size))


def get_midsv_consensus_by_label(
    index_and_sv_size_by_label, path_midsv_sample, labels, sv_type, fasta_control
) -> dict[int, list[str]]:
    # Retrieve the most frequent index and SV size
    consensus_index_and_sv_size_by_label = defaultdict(dict)
    for label, index_and_sv_size in index_and_sv_size_by_label.items():
        frequency_counts = defaultdict(lambda: defaultdict(int))

        # Count the frequencies of the SV sizes
        for record in index_and_sv_size:
            for index, sv_size in record.items():
                frequency_counts[index][sv_size] += 1

        consensus_index_and_sv_size_by_label[label] = {
            key: select_sv_size(values) for key, values in frequency_counts.items()
        }

    midsv_by_label = {}

    if sv_type == "deletion" or sv_type == "inversion":
        ###################################################
        # Reflect SV (deletion / inversion) in the Control allele
        # ###################################################

        for label, consensus_index_and_sv_size in consensus_index_and_sv_size_by_label.items():
            midsv_tags_control = ["=" + s for s in list(fasta_control)]
            for start, sv_size in consensus_index_and_sv_size.items():
                if sv_size == 0:  # Skip if the SV size is 0
                    continue
                end = start + sv_size - 1
                if sv_type == "deletion":
                    midsv_tags_control = [
                        tag if not (start <= i <= end) else "-" + tag[1:] for i, tag in enumerate(midsv_tags_control)
                    ]
                elif sv_type == "inversion":
                    midsv_tags_control[start : end + 1] = [tag.lower() for tag in midsv_tags_control[start : end + 1]]

            midsv_by_label[label] = midsv_tags_control

    else:  # sv_type == "insertion"
        # Hold the inserted sequences only at the required positions, without holding the tags of all reads
        insertion_tags = defaultdict(lambda: defaultdict(Counter))
        midsv_iter = (m["MIDSV"].split(",") for m in fileio.read_jsonl(path_midsv_sample))
        for label, midsv_tags in zip(labels, midsv_iter):
            for index, size in consensus_index_and_sv_size_by_label[label].items():
                tag = midsv_tags[index]
                if size > 0 and tag.startswith("+") and abs(tag.count("|") - size) <= size * MAX_DIFFERENCE_IN_SIZE:
                    insertion_tags[label][index][tag] += 1

        consensus_insertion_by_label = defaultdict(dict)
        for label in dict.fromkeys(labels):
            for index, size in consensus_index_and_sv_size_by_label[label].items():
                consensus_insertion = call_consensus_insertion(insertion_tags[label][index], size)
                if consensus_insertion:
                    consensus_insertion_by_label[label][index] = consensus_insertion

        ###################################################
        # Reflect SV (Insertion) in the Control allele
        # ###################################################

        for label, consensus_insertion in consensus_insertion_by_label.items():
            midsv_tags_control = ["=" + s for s in list(fasta_control)]
            for index, insertion in consensus_insertion.items():
                midsv_tags_control[index] = insertion

            midsv_by_label[label] = midsv_tags_control

    return remove_invalid_sv(midsv_by_label)


###############################################################################
# main
###############################################################################


def detect_sv_alleles(TEMPDIR: Path, SAMPLE_NAME: str, CONTROL_NAME: str, FASTA_ALLELES: dict, sv_type: str) -> None:
    """Detect structural variant alleles and reflect consensus on control alleles."""

    mutation_loci, path_midsv_sample, path_midsv_control, coverage_sample, coverage_control = load_data(
        TEMPDIR, SAMPLE_NAME, CONTROL_NAME
    )

    #######################################################
    # Extract features: SV start index and SV size
    #######################################################

    index_converter_sample = process_sv_indices(path_midsv_sample, sv_type, mutation_loci, coverage_sample)
    if index_converter_sample == {}:
        return

    index_converter_control = process_sv_indices(path_midsv_control, sv_type, mutation_loci, coverage_control)

    index_and_sv_size_sample = extract_sv_features(path_midsv_sample, sv_type, mutation_loci, index_converter_sample)
    index_and_sv_size_control = extract_sv_features(
        path_midsv_control, sv_type, mutation_loci, index_converter_control
    )

    all_sv_indices = {
        key
        for record in index_and_sv_size_sample + index_and_sv_size_control
        if isinstance(record, dict)
        for key in record.keys()
    }

    # If there are no SVs, return None
    if all_sv_indices == set():
        return

    #######################################################
    # Clustering
    #######################################################

    X_sample = extract_features(index_and_sv_size_sample, all_sv_indices)
    X_control = extract_features(index_and_sv_size_control, all_sv_indices)
    X = np.vstack([X_sample, X_control])
    labels = optimize_labels(X, coverage_sample, coverage_control)

    threshold = max(coverage_sample * 0.05, 5)
    label_converter = {label: label if count > threshold else -1 for label, count in Counter(labels).items()}
    labels = [label_converter[label] for label in labels]

    #######################################################
    # Call consensus
    #######################################################

    # Aggregate the consensus of SV indices and sizes
    index_and_sv_size_by_label = get_sv_index_by_label(labels, index_and_sv_size_sample)

    # Consensus call of SVs
    midsv_by_label = get_midsv_consensus_by_label(
        index_and_sv_size_by_label, path_midsv_sample, labels, sv_type, FASTA_ALLELES["control"]
    )

    fasta_by_label = {label: convert_midsvs_to_sequence(midsv_tag) for label, midsv_tag in midsv_by_label.items()}

    # Discard -1 due to minor allele
    midsv_by_label = {label: tag for label, tag in midsv_by_label.items() if label != -1}
    fasta_by_label = {label: tag for label, tag in fasta_by_label.items() if label != -1}

    #######################################################
    # Remove similar alleles to user's alleles, or clustered alleles
    #######################################################

    fasta_by_label = extract_unique_sv(fasta_by_label, FASTA_ALLELES)
    midsv_by_label = {label: cs_tag for label, cs_tag in midsv_by_label.items() if label in fasta_by_label}

    #######################################################
    # Output cstag and fasta
    #######################################################
    midsv_by_label = add_unique_allele_keys(midsv_by_label, FASTA_ALLELES, key=sv_type)
    fasta_by_label = add_unique_allele_keys(fasta_by_label, FASTA_ALLELES, key=sv_type)

    save_midsv(TEMPDIR, SAMPLE_NAME, midsv_by_label)
    save_fasta(TEMPDIR, SAMPLE_NAME, fasta_by_label)
