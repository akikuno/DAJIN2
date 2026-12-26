from __future__ import annotations

from itertools import groupby

import numpy as np
from scipy.stats import binom

"""
How frequently a base of a homopolymer is lost differs largely between bases, lengths, and loci.

A homopolymer created by a mutation does not exist in the control. Therefore, its error rate is estimated from the
homopolymers of the same base and length in the control allele. A single base is regarded as a homopolymer of length 1.
"""

PERCENTILE_OF_LOCI = 90
MIN_NUM_LOCI = 10
MAX_LOSS_RATE = 0.15
MIN_PVALUE_OF_ERRORS = 0.01


def calc_loss_rates(count_control: dict[str, list[int]], sequence_control: str) -> dict[tuple[str, int], list[float]]:
    """Return {(base, length): how frequently a base is lost in each of the homopolymers of the control}."""
    rates = {}
    start = 0
    for base, group in groupby(sequence_control.upper()):
        end = start + len(list(group))
        coverage = max(sum(count_control[mutation][i] for mutation in ("=", "+", "-", "*")) for i in range(start, end))
        if coverage and base != "N":
            num_lost = sum(count_control["-"][start:end])
            rates.setdefault((base, end - start), []).append(min(1.0, num_lost / coverage))
        start = end
    return rates


def estimate_loss_rate(loss_rates: dict[tuple[str, int], list[float]], base: str, length: int) -> float:
    """
    Return a high but possible rate of the loss of a base in the homopolymer.

    When the control does not have enough homopolymers of the base and length, those of other bases, then longer ones, and
    then shorter ones are also used. The rate can be overestimated by the longer ones up to `MAX_LOSS_RATE`. When most of
    them are shorter, it is underestimated, so that errors are retained as possible alleles.
    """
    rates = loss_rates.get((base, length), [])
    if len(rates) < MIN_NUM_LOCI:
        rates = [rate for (_, other), values in loss_rates.items() if other == length for rate in values]
    for min_length in range(length, 0, -1):
        if len(rates) >= MIN_NUM_LOCI:
            return min(MAX_LOSS_RATE, float(np.percentile(rates, PERCENTILE_OF_LOCI)))
        rates = [rate for (_, other), values in loss_rates.items() if other >= min_length for rate in values]
    return min(MAX_LOSS_RATE, float(np.percentile(rates, PERCENTILE_OF_LOCI))) if len(rates) >= MIN_NUM_LOCI else 0.0


def is_explained_by_errors(num_errors: int, num_reads: int, error_rate: float) -> bool:
    """Return True unless the errors are significantly more frequent than the rate (one-sided binomial test)."""
    return bool(binom.sf(num_errors - 1, num_reads, min(1.0, error_rate)) > MIN_PVALUE_OF_ERRORS)
