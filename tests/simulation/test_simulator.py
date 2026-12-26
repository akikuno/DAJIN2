"""Check the deletion model independently of the alignment and clustering code."""

import random
from unittest.mock import Mock

import pytest

from tests.simulation.simulator import add_sequencing_errors


@pytest.mark.parametrize(
    ("sequence", "expected"),
    [
        ("A", "AT"),
        ("AA", "ATAT"),
        ("AAA", ""),
        ("CAAAG", "CTGT"),
        ("AAACCC", ""),
        ("GAAAAC", "GTCT"),
        ("AACAA", "ATATCTATAT"),
    ],
)
def test_homopolymer_deletions_include_all_bases_in_runs_of_three_or_more(sequence, expected):
    # At a 3% error rate, this draw deletes a base inside a run and inserts T elsewhere.
    rng = Mock(spec=random.Random)
    rng.random.return_value = 0.025
    rng.choice.return_value = "T"
    assert add_sequencing_errors(rng, sequence, 0.03) == expected
