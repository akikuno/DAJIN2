"""
Indel counting and normalization utilities shared between preprocess and consensus modules.
"""

from __future__ import annotations

from collections.abc import Iterator
from itertools import groupby
from pathlib import Path

import numpy as np

from DAJIN2.utils import fileio, midsv_handler

MIN_LARGE_MUTATION = 50


def count_indels(midsv_sample: Iterator[dict], sequence: str) -> dict[str, list[int]]:
    """Count indels from MIDSV data, excluding unknown-reference and inversion tags."""
    len_sequence = len(sequence)
    count = {"=": [0] * len_sequence, "+": [0] * len_sequence, "-": [0] * len_sequence, "*": [0] * len_sequence}
    for samp in midsv_sample:
        for i, cs in enumerate(samp["MIDSV"].split(",")):
            if midsv_handler.is_n_tag(cs) or cs.islower():
                continue
            if cs.startswith("="):
                count["="][i] += 1
            elif cs.startswith("+"):
                count["+"][i] += 1
            elif cs.startswith("-"):
                count["-"][i] += 1
            elif cs.startswith("*"):
                count["*"][i] += 1
    return count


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
