import pytest

from DAJIN2.utils.dna_handler import revcomp


@pytest.mark.parametrize(
    "sequence, expected",
    [("", ""), ("AACGTN", "NACGTT"), ("acgtn", "nacgt"), ("ARYKMSWBVDHN", "NDHBVWSKMRYT")],
)
def test_revcomp(sequence, expected):
    assert revcomp(sequence) == expected
    assert revcomp(expected) == sequence
