from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import numpy as np

from DAJIN2.core.preprocess.error_correction.random_error_handler import calc_pvalues
from DAJIN2.core.preprocess.error_correction.strand_bias_handler import count_strands, is_strand_biased
from DAJIN2.utils import fileio

"""
Sequencing errors often occur at the same locus as true mutations or as errors to other bases.
If all the substitutions at a locus are evaluated together, an error passes the tests together with the true mutation
(e.g. T>C at the locus of a true T>G), and strand biases in opposite directions cancel each other.
Therefore, substitutions are evaluated for each base.
"""


def count_substitutions(path_midsv: Path, loci: set[int]) -> dict[int, dict[str, dict[str, int]]]:
    """Return {locus: {substitution: {strand: number of reads}}}."""
    counts = defaultdict(lambda: defaultdict(lambda: {"+": 0, "-": 0}))
    for read in fileio.read_jsonl(path_midsv):
        tags = read["MIDSV"].split(",")
        for i in loci:
            if tags[i].startswith("*") and tags[i].isupper():  # Lower-case tags are inversions
                counts[i][tags[i]][read["STRAND"]] += 1
    return {i: dict(substitutions) for i, substitutions in counts.items()}


def extract_substitution_errors(
    path_midsv_sample: Path,
    path_midsv_control: Path,
    matches_sample: list[int],
    matches_control: list[int],
    loci: set[int],
    alpha: float = 0.05,
) -> dict[int, set[str]]:
    """
    Extract substitutions that can be explained by chance or that are skewed to one strand: {locus: {substitution}}.
    """
    if not loci:
        return {}
    counts_sample = count_substitutions(path_midsv_sample, loci)
    counts_control = count_substitutions(path_midsv_control, loci)
    strands_overall = count_strands(path_midsv_sample)
    threshold = alpha / len(matches_sample)

    errors = defaultdict(set)
    for i, substitutions in counts_sample.items():
        for substitution, strands in substitutions.items():
            num_control = sum(counts_control.get(i, {}).get(substitution, {}).values())
            counts = (sum(strands.values()), matches_sample[i], num_control, matches_control[i])
            pvalue = calc_pvalues(*(np.array(count) for count in counts))
            if not pvalue <= threshold or is_strand_biased(strands, strands_overall):
                errors[i].add(substitution)
    return dict(errors)


def extract_loci_without_reliable_substitutions(
    path_midsv_sample: Path, loci: set[int], substitution_errors: dict[int, set[str]]
) -> set[int]:
    """Extract loci at which all the substitutions are errors."""
    counts = count_substitutions(path_midsv_sample, loci)
    return {i for i in loci if set(counts.get(i, {})) <= substitution_errors.get(i, set())}
