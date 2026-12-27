"""
Indel counting and normalization utilities shared between preprocess and consensus modules.
"""

from __future__ import annotations

import math
from collections.abc import Iterator
from itertools import groupby
from pathlib import Path

import numpy as np

from DAJIN2.utils import fileio, midsv_handler

MIN_LARGE_MUTATION = 50
NUM_PSEUDO_ERRORS = 20
MIN_RATIO_OF_COVERAGE = 0.1


MUTATION_TYPES = ("=", "+", "-", "*")
MAX_CACHED_TAG_LENGTH = 10


class TagTypes(dict):
    """
    Index of `MUTATION_TYPES` for each tag, or the last index + 1 for unknown bases and inversions.

    Most tags are one of a few kinds, so the types are cached. Long insertions are not cached to save memory.
    """

    def __missing__(self, tag: str) -> int:
        is_ignored = midsv_handler.is_n_tag(tag) or tag.islower() or not tag.startswith(MUTATION_TYPES)
        tag_type = len(MUTATION_TYPES) if is_ignored else MUTATION_TYPES.index(tag[0])
        if len(tag) <= MAX_CACHED_TAG_LENGTH:
            self[tag] = tag_type
        return tag_type


def count_indels(midsv_sample: Iterator[dict], sequence: str) -> dict[str, list[int]]:
    """Count indels from MIDSV data, excluding unknown-reference and inversion tags."""
    tag_types = TagTypes()
    counts = np.zeros((len(MUTATION_TYPES) + 1, len(sequence)), dtype=np.int64)
    for samp in midsv_sample:
        types = [tag_types[tag] for tag in samp["MIDSV"].split(",")]
        counts[types, np.arange(len(types))] += 1
    return dict(zip(MUTATION_TYPES, counts.tolist()))


def mask_large_mutations(midsv: str) -> str:
    """Replace the tags of insertions and deletions of `MIN_LARGE_MUTATION` bases or more with unknown bases."""
    tags = midsv.split(",")
    start = 0
    for is_deletion, group in groupby(tags, key=lambda tag: tag.startswith("-")):
        end = start + len(list(group))
        if is_deletion and end - start >= MIN_LARGE_MUTATION:
            tags[start:end] = ["=N"] * (end - start)
        start = end
    return ",".join("=N" if tag.count("|") >= MIN_LARGE_MUTATION else tag for tag in tags)


def count_small_mutations(midsv_sample: Iterator[dict], sequence: str) -> dict[str, list[int]]:
    return count_indels(({"MIDSV": mask_large_mutations(samp["MIDSV"])} for samp in midsv_sample), sequence)


def normalize_indels(count: dict[str, list[int]]) -> dict[str, np.array]:
    """Normalize indel counts by total coverage."""
    count_normalized = {}
    match_count = np.array(count["="], dtype=float)
    for mut, indel_count in count.items():
        numerator = np.array(indel_count, dtype=float)
        denominator = numerator + match_count
        ratio = np.divide(numerator, denominator, out=np.zeros_like(denominator, dtype=float), where=denominator != 0)
        count_normalized[mut] = ratio * 100
    return count_normalized


def calc_error_ratios(
    indels_sample: dict[str, np.array],
    indels_control: dict[str, np.array],
    coverages_sample: np.array,
    coverages_control: np.array,
) -> dict[str, float]:
    """
    Estimate how many times more frequent sequencing errors are in the sample than in the control.

    The quality of reads differs between sequencing runs. Most loci do not have mutations, so that the errors are
    summed up at the loci other than the quarter with the most mutations. The same loci are used for both.
    The same number of pseudo errors is added to both, because the ratio is unreliable when the control has few errors.
    Loci that few reads of the sample cover, such as those inside a large deletion, are not used.
    A ratio less than 1 is regarded as 1.
    """
    coverages_sample = np.asarray(coverages_sample)
    is_covered = coverages_sample >= max(1, coverages_sample.max(initial=0) * MIN_RATIO_OF_COVERAGE)
    if not is_covered.any():
        return {"+": 1.0, "-": 1.0, "*": 1.0}
    pseudo_errors = NUM_PSEUDO_ERRORS / max(1, np.median(coverages_control)) * 100  # The values are percentages
    ratios = {}
    for mut in ("+", "-", "*"):
        errors_sample, errors_control = (
            np.asarray(x[mut], dtype=float)[is_covered] for x in (indels_sample, indels_control)
        )
        totals = errors_sample + errors_control
        sum_sample, sum_control = (sum_except_highest(errors, totals) for errors in (errors_sample, errors_control))
        ratios[mut] = max(1.0, float((sum_sample + pseudo_errors) / (sum_control + pseudo_errors)))
    return ratios


def sum_except_highest(values: np.ndarray, totals: np.ndarray) -> float:
    """
    Sum up the values other than those of the quarter of the loci with the highest totals.

    Loci with the same total have the same weight, so that the sum does not depend on the direction of the sequence.
    """
    num_used = len(totals) - len(totals) // 4
    threshold = np.partition(totals, num_used - 1)[num_used - 1]
    is_lower, is_tied = totals < threshold, totals == threshold
    weight = (num_used - is_lower.sum()) / is_tied.sum()
    return math.fsum(values[is_lower]) + math.fsum(values[is_tied]) * weight


def minimize_mutation_counts(
    indels_control: dict[str, np.array], indels_sample: dict[str, np.array]
) -> dict[str, np.array]:
    """
    In cases where control has a larger value than sample, adjust the value of sample to match that of control.
    """
    indels_control_minimized = {}
    for mut in ["+", "-", "*"]:
        indels_control_minimized[mut] = np.minimum(indels_control[mut], indels_sample[mut])
    return indels_control_minimized


def summarize_indels(path_midsv: Path, sequence: str) -> tuple:
    """Returns indels, coverages, normalized indels, and kmer indels."""
    indels_count = count_indels(fileio.read_jsonl(path_midsv), sequence)
    indels_normalized = normalize_indels(indels_count)
    return indels_count, indels_normalized
