from __future__ import annotations

from collections import defaultdict
from itertools import groupby

from rapidfuzz.distance import Levenshtein

from DAJIN2.utils import midsv_handler

"""
Indicators to judge whether an allele, especially a minor one, really exists in the sample.
Alleles are not removed by these indicators, because true minor alleles can be similar to major alleles.
"""

MAX_UNREAD_BASES = 50
MAX_DISTANCE = 2
MAX_RATIO = 0.1
MIN_LARGE_SV = 50
MAX_SHIFT = 30


def count_unread_bases(midsv_tags: list[str]) -> int:
    """Count the consecutive unknown bases from the first base."""
    for i, tag in enumerate(midsv_tags):
        if not midsv_handler.is_n_tag(tag):
            return i
    return len(midsv_tags)


def is_full_length(midsv: str) -> bool:
    """Most of the reads of PCR amplicons reach both ends of the allele, whereas fragments do not."""
    midsv_tags = midsv.split(",")
    return max(count_unread_bases(midsv_tags), count_unread_bases(midsv_tags[::-1])) <= MAX_UNREAD_BASES


def calc_percent_of_full_length_reads(result_sample: list[dict]) -> dict[int, float]:
    counts = defaultdict(lambda: [0, 0])
    for read in result_sample:
        counts[read["LABEL"]][0] += is_full_length(read["MIDSV"])
        counts[read["LABEL"]][1] += 1
    return {label: round(num_full / num_all * 100, 1) for label, (num_full, num_all) in counts.items()}


def extract_large_svs(midsv_tags: list[str]) -> list[tuple[str, int, int]]:
    """
    Extract deletions, inversions, and insertions of 50 bases or more as (type, start, end).

    The end of an insertion is the start plus its length, so that insertions with different lengths are distinguished.
    """

    def get_type(tag: str) -> str:
        if tag.split("|")[-1].startswith("-"):  # The first deleted base can follow an insertion (e.g. +A|-C)
            return "deletion"
        return "inversion" if midsv_handler.is_inversion_tag(tag) else ""

    large_svs = []
    start = 0
    for sv_type, tags in groupby(midsv_tags, key=get_type):
        end = start + len(list(tags))
        if sv_type and end - start >= MIN_LARGE_SV:
            large_svs.append((sv_type, start, end))
        start = end
    for i, tag in enumerate(midsv_tags):
        num_inserted = tag.count("|")
        if num_inserted >= MIN_LARGE_SV:
            large_svs.append(("insertion", i, i + num_inserted))
    return large_svs


def is_similar(large_sv: tuple[str, int, int], other: tuple[str, int, int]) -> bool:
    """The start and end positions vary between reads because of sequencing errors."""
    return large_sv[0] == other[0] and all(abs(x - y) <= MAX_SHIFT for x, y in zip(large_sv[1:], other[1:]))


def count_reads_with_other_large_svs(large_svs_by_read: list[list[tuple[str, int, int]]]) -> int:
    """Count reads with large mutations that are not shared by half or more of the reads of the allele."""
    # A mutation shared by half of the reads is found in a part of the sorted mutations regardless of the order of reads
    all_svs = sorted(large_sv for large_svs in large_svs_by_read for large_sv in large_svs)
    candidates = set(all_svs[:: len(all_svs) // 100 + 1])
    shared = [
        candidate
        for candidate in candidates
        if sum(any(is_similar(large_sv, candidate) for large_sv in large_svs) for large_svs in large_svs_by_read)
        >= len(large_svs_by_read) / 2
    ]
    return sum(
        any(not any(is_similar(large_sv, other) for other in shared) for large_sv in large_svs)
        for large_svs in large_svs_by_read
    )


def calc_percent_of_reads_with_other_large_svs(result_sample: list[dict]) -> dict[int, float]:
    """
    Calculate the percentage of reads with large deletions, insertions, or inversions that the allele does not have.

    Diverse mutations, each of which is found in only a few reads, do not form alleles.
    Their reads are included in the most similar allele, which can be reported as intact.
    The reads are compared with each other, because their positions are on the sequence of the assigned allele,
    whereas the annotations of the consensus sequences are on the control allele.
    """
    large_svs_by_label = defaultdict(list)
    for read in result_sample:
        large_svs_by_label[read["LABEL"]].append(extract_large_svs(read["MIDSV"].split(",")))
    return {
        label: round(count_reads_with_other_large_svs(large_svs) / len(large_svs) * 100, 1)
        for label, large_svs in large_svs_by_label.items()
    }


def find_original_alleles(
    sequences: dict[int, str], read_numbers: dict[int, int], labels_control: set[int]
) -> dict[int, list[int]]:
    """
    Find the alleles from which each minor allele could be derived by sequencing errors.

    Errors in the reads of an allele can form a cluster (e.g. a 1-base deletion in a homopolymer created by a mutation).
    Such an allele differs from a much more abundant allele only by one or two bases.
    An allele closer to the control allele is not derived from mutant alleles, and the errors in the reads of the control
    allele are not evaluated here, because they have already been compared with the control sample.
    """
    original_alleles = {}
    for label, sequence in sequences.items():
        distances = {
            other: Levenshtein.distance(sequence, sequences[other], score_cutoff=MAX_DISTANCE)
            for other in sequences
            if other in labels_control or read_numbers[label] <= read_numbers[other] * MAX_RATIO
        }
        min_distance = min(distances.values(), default=MAX_DISTANCE + 1)
        if min_distance <= MAX_DISTANCE and label not in labels_control:
            nearest_alleles = {other for other, distance in distances.items() if distance == min_distance}
            original_alleles[label] = sorted(nearest_alleles - labels_control)
    return original_alleles


def evaluate_reliability(result_sample: list[dict], cons_sequences: dict[str, str]) -> dict[str, dict]:
    """Return {label (e.g. Allele01): indicators}. The keys of `cons_sequences` are such as "allele01|control|intact|50%"."""
    names = {name.split("|")[0]: name for name in cons_sequences}
    labels = {int(prefix.removeprefix("allele")): prefix for prefix in names}
    sequences = {label: cons_sequences[names[prefix]] for label, prefix in labels.items()}
    read_numbers = {read["LABEL"]: read["READNUM"] for read in result_sample}
    percents = calc_percent_of_full_length_reads(result_sample)
    percents_other_svs = calc_percent_of_reads_with_other_large_svs(result_sample)
    labels_control = {
        label for label, prefix in labels.items() if names[prefix].split("|")[1:3] == ["control", "intact"]
    }
    original_alleles = find_original_alleles(sequences, read_numbers, labels_control)
    return {
        prefix.capitalize(): {
            "Percent of full-length reads": percents[label],
            "Percent of reads with other large mutations": percents_other_svs[label],
            "Possible sequencing errors of": ", ".join(
                labels[original].capitalize() for original in original_alleles.get(label, [])
            ),
        }
        for label, prefix in labels.items()
    }
