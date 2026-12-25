from __future__ import annotations

import pytest

from DAJIN2.core.report import reliability_evaluator


@pytest.mark.parametrize(
    "num_start, num_end, expected",
    [(0, 0, True), (50, 50, True), (51, 0, False), (0, 51, False), (200, 0, False)],
)
def test_is_full_length(num_start, num_end, expected):
    tags = ["=N"] * num_start + ["=A"] * (200 - num_start - num_end) + ["=N"] * num_end
    assert reliability_evaluator.is_full_length(",".join(tags)) is expected


def _reads(label: int, num_reads: int, midsv: str = "=A,=C") -> list[dict]:
    return [{"LABEL": label, "READNUM": num_reads, "MIDSV": midsv}] * num_reads


def test_evaluate_reliability():
    control = "ACGT" * 10
    substitution = control[:20] + "T" + control[21:]
    cons_sequences = {
        "allele01|control|intact|50%": control,
        "allele02|control|indels|45%": substitution,
        "allele03|control|indels|3%": control[:20] + control[21:],  # A deletion of the substituted base
        "allele04|control|indels|2%": control[:5] + "T" + control[6:],  # Similar only to the control allele
    }
    fragment = ",".join(["=N"] * 60 + ["=A"] * 100)
    result_sample = _reads(1, 100) + _reads(2, 90) + _reads(3, 6) + _reads(4, 3) + _reads(4, 1, fragment)
    result = reliability_evaluator.evaluate_reliability(result_sample, cons_sequences)

    key_error, key_length = "Possible sequencing errors of", "Percent of full-length reads"
    assert {label: r[key_error] for label, r in result.items()} == {
        "Allele01": "",
        "Allele02": "",
        "Allele03": "Allele02",
        "Allele04": "",
    }
    assert {label: r[key_length] for label, r in result.items()} == {
        "Allele01": 100.0,
        "Allele02": 100.0,
        "Allele03": 100.0,
        "Allele04": 75.0,
    }
