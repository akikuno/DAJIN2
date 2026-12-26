from itertools import permutations

import pytest

from src.DAJIN2.core.consensus.consensus import (
    adjust_to_100_percent,
    call_percentage,
)
from src.DAJIN2.utils.midsv_handler import call_sequence

###########################################################
# adjust_to_100_percent
###########################################################


def test_adjust_to_100_percent():
    test = [{"=A": 25, "=C": 25}, {"=N": 100}]
    expected = [{"=A": 50, "=C": 50}, {"=N": 100}]
    assert adjust_to_100_percent(test) == expected


def test_adjust_to_100_percent_float():
    test = [{"A": 20.1, "C": 19.9}]
    expected = [{"A": 50.25, "C": 49.75}]
    assert adjust_to_100_percent(test) == expected


###########################################################
# call_percentage
###########################################################


def test_call_percentage():
    midsv_tags = [["+A|=C", "-T", "=C", "=A", "=T"], ["-C", "=T", "=C", "*AT", "*TA"]]
    mutation_loci = [{"+", "-"}, {"-"}, {}, {}, {"*"}]
    sequence = "CTCAT"
    expected_output = [
        {"+A|=C": 50.0, "-C": 50.0},
        {"-T": 50.0, "=T": 50.0},
        {"=C": 100.0},
        {"=A": 100.0},
        {"=T": 50.0, "*TA": 50.0},
    ]
    assert call_percentage(midsv_tags, mutation_loci, sequence) == expected_output


def test_call_percentage_retains_inversion_at_sequence_errors():
    midsv_tags = [["=A", "+G|=c", "*ag", "-t"], ["=A", "=c", "=a", "=t"]]
    assert call_percentage(midsv_tags, [set()] * 4, "ACAT") == [
        {"=A": 100.0},
        {"=c": 100.0},
        {"=a": 100.0},
        {"=t": 100.0},
    ]


@pytest.mark.parametrize(
    "tags, expected",
    [
        (["*GA", "*GC", "=G"], "G"),
        (["-G", "=G"], "G"),
        (["*GC", "*GA"], "A"),
        (["-G", "*GA", "*GA"], "A"),
    ],
)
def test_consensus_does_not_depend_on_the_order_of_reads(tags, expected):
    for reads in permutations(tags):
        cons_percentage = call_percentage([[tag] for tag in reads], [{"-", "*"}], "G")
        assert call_sequence(cons_percentage) == expected
