from __future__ import annotations

from collections import defaultdict

from rapidfuzz.distance import Levenshtein

from DAJIN2.utils import midsv_handler

"""
Indicators to judge whether an allele, especially a minor one, really exists in the sample.
Alleles are not removed by these indicators, because true minor alleles can be similar to major alleles.
"""

MAX_UNREAD_BASES = 50
MAX_DISTANCE = 2
MAX_RATIO = 0.1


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
    labels_control = {
        label for label, prefix in labels.items() if names[prefix].split("|")[1:3] == ["control", "intact"]
    }
    original_alleles = find_original_alleles(sequences, read_numbers, labels_control)
    return {
        prefix.capitalize(): {
            "Percent of full-length reads": percents[label],
            "Possible sequencing errors of": ", ".join(
                labels[original].capitalize() for original in original_alleles.get(label, [])
            ),
        }
        for label, prefix in labels.items()
    }
