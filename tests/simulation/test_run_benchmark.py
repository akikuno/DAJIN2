from __future__ import annotations

import random

import pytest

pytest.importorskip("resource")  # Not available on Windows

from tests.simulation.run_benchmark import compare, reverse_alleles  # noqa: E402
from tests.simulation.simulator import Case, build_cases, write_inputs  # noqa: E402

CASE = Case({"control": ("ACGTACGT", 60), "variant": ("ACGTTCGT", 40)}, {"control": "ACGTACGT"})


def test_compare_passes_only_identical_sequences():
    result = compare(CASE, {"a": ("ACGTACGT", 58), "b": ("ACGTTCGT", 42)})
    assert result["passed"]
    assert result["percent_errors"] == {"control": -2, "variant": 2}


def test_compare_reports_false_and_missing_alleles():
    result = compare(CASE, {"a": ("ACGTACGT", 60), "b": ("ACGTTCG", 40)})
    assert not result["passed"]
    assert result["missing"] == ["variant"]
    assert result["false_alleles"] == [{"name": "b", "percent": 40, "nearest": "variant", "distance": 1}]


def test_compare_fails_when_percentages_differ_from_truth():
    assert not compare(CASE, {"a": ("ACGTACGT", 70), "b": ("ACGTTCGT", 30)})["passed"]


def test_cases_are_reproducible_and_percentages_sum_to_100(tmp_path):
    cases = build_cases(random.Random(1))
    assert cases == build_cases(random.Random(1))
    for name, case in cases.items():
        assert sum(percent for _, percent in case.truth.values()) == 100
        assert sum(write_inputs(tmp_path / name, case, seed=1, num_reads=20, error_rate=0.03).values()) == 20


def test_reverse_alleles_changes_only_the_strand_of_the_alleles(tmp_path):
    case = reverse_alleles(tmp_path, Case({"variant": ("AACG", 100)}, {"control": "AAACG"}))
    assert case.truth == {"variant": ("CGTT", 100)}
    assert case.alleles == {"control": "CGTTT"}
    assert (tmp_path / "alleles.fa").read_text() == ">control\nCGTTT\n"
