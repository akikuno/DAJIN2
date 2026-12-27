from __future__ import annotations

import numpy as np
from scipy.stats import fisher_exact

from DAJIN2.core.preprocess.error_correction.random_error_handler import calc_pvalues, extract_random_errors


def _counts(coverage: int, mutations: dict[int, int], length: int = 2500, error: int = 0) -> dict[str, list[int]]:
    deletions = [mutations.get(i, error) for i in range(length)]
    return {
        "=": [coverage - n for n in deletions],
        "-": deletions,
        "+": [0] * length,
        "*": [0] * length,
    }


def test_pvalues_are_equal_to_fisher_exact_test():
    expected = fisher_exact([[8, 92], [2, 98]], alternative="greater").pvalue
    pvalues = calc_pvalues(np.array([8, 0]), np.array([92, 100]), np.array([2, 0]), np.array([98, 100]))
    assert np.allclose(pvalues, [expected, 1.0])


def test_differences_by_chance_are_errors_but_minor_alleles_are_not():
    control = _counts(1000, {}, error=10)  # 1% errors
    sample = _counts(1000, {100: 25, 200: 60, 300: 500}, error=10)  # 1.5% excess by chance, 5% and 49% alleles
    loci = {"-": {100, 200, 300}, "+": set(), "*": set()}

    assert extract_random_errors(sample, control, loci) == {"-": {100}, "+": set(), "*": set()}


def test_loci_without_reads_are_errors():
    empty = _counts(0, {})
    assert extract_random_errors(empty, empty, {"-": {1}, "+": set(), "*": set()})["-"] == {1}


def test_loci_are_errors_when_the_whole_sample_has_more_errors_than_the_control():
    control = _counts(1000, {100: 28, 200: 10}, error=8)
    sample = _counts(1000, {100: 84, 200: 100}, error=16)  # 100: twice as many errors, 200: a true allele
    loci = {"-": {100, 200}, "+": set(), "*": set()}

    assert extract_random_errors(sample, control, loci)["-"] == set()
    assert extract_random_errors(sample, control, loci, {"-": 2.5, "+": 1.0, "*": 1.0})["-"] == {100}


def test_error_ratio_does_not_exceed_the_coverage():
    control = _counts(100, {100: 60})
    sample = _counts(100, {100: 100})
    loci = {"-": {100}, "+": set(), "*": set()}

    assert extract_random_errors(sample, control, loci, {"-": 3.0, "+": 1.0, "*": 1.0})["-"] == {100}
