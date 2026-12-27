import random
from collections import Counter

import pytest

from DAJIN2.core.preprocess.structural_variants.sv_detector import (
    call_consensus_insertion,
    get_index_and_sv_size,
    polish_sequence,
    select_sv_size,
)


@pytest.mark.parametrize(
    "misdv_string, sv_type, mutation_loci, index_converter, expected",
    [
        # Deletion: sv_size >= 10
        (
            "=G,-T,-T,-T,-T,-T,-T,-T,-T,-T,-T,=G",
            "deletion",
            [set()] + [{"+", "-", "*"}] * 10 + [set()],
            None,
            {1: 10},
        ),
        # Deletion: sv_size < 10 (returns empty dict)
        (
            "=G,-T,-T,-T,-T,-T,-T,-T,-T,-T,=G",
            "deletion",
            [set()] + [{"+", "-", "*"}] * 9 + [set()],
            None,
            {},
        ),
        # Inversion: sv_size >= 10
        (
            "=G,=t,=t,=t,=t,=t,=t,=t,=t,=t,=t,=G",
            "inversion",
            [set()] * 12,
            None,
            {1: 10},
        ),
        # Inversion: sv_size < 10 (returns empty dict)
        (
            "=G,=t,=t,=t,=t,=t,=t,=t,=t,=t,=G",
            "inversion",
            [set()] * 11,
            None,
            {},
        ),
        # Insertion: sv_size >= 10
        (
            "=G,+T|+T|+T|+T|+T|+T|+T|+T|+T|+T|,+T,=G",
            "insertion",
            [set(), {"+", "-"}, set(), set()],
            None,
            {1: 10},
        ),
        # Insertion: sv_size < 10 (returns empty dict)
        (
            "=G,+T|+T|+T|+T|+T|,+T,=G",
            "insertion",
            [set(), {"+", "-"}, set(), set()],
            None,
            {},
        ),
        # A large insertion is detected regardless of the mutation loci
        ("=G," + "+T|" * 50 + "=A,=G", "insertion", [set()] * 3, None, {1: 50}),
        ("=G," + "+T|" * 49 + "=A,=G", "insertion", [set()] * 3, None, {}),
        # The first base of an inversion can have inserted bases
        ("=G,+A|+C|=t" + ",=t" * 9 + ",=G", "inversion", [set()] * 12, None, {1: 10}),
        # Test index_converter application
        (
            "=G,-T,-T,-T,-T,-T,-T,-T,-T,-T,-T,=G",
            "deletion",
            [set()] + [{"+", "-", "*"}] * 10 + [set()],
            {1: 100},  # 1 should be mapped to 100
            {100: 10},
        ),
    ],
)
def test_get_index_and_sv_size(misdv_string, sv_type, mutation_loci, index_converter, expected):
    result = get_index_and_sv_size(misdv_string, sv_type, mutation_loci, index_converter)
    assert result == expected


def _to_insertion_tag(sequence: str, anchor: str = "=G") -> str:
    return "|".join([*(f"+{base}" for base in sequence), anchor])


def test_call_consensus_insertion():
    rng = random.Random(0)
    truth = "".join(rng.choices("ACGT", k=200))
    reads = []
    for _ in range(50):
        read = list(truth)
        for i in rng.sample(range(200), 6):  # Every read has errors
            read[i] = rng.choice(["", "A", "C", "G", "T", read[i] * 2])
        reads.append("".join(read))
    tags = [_to_insertion_tag(read) for read in reads if read != truth]
    size = Counter(tag.count("|") for tag in tags).most_common(1)[0][0]
    assert call_consensus_insertion(Counter(tags), size) == _to_insertion_tag(truth)
    assert call_consensus_insertion(Counter(reversed(tags)), size) == _to_insertion_tag(truth)


def test_call_consensus_insertion_of_identical_reads():
    assert call_consensus_insertion(Counter({_to_insertion_tag("ACGT", "-G"): 3}), 4) == _to_insertion_tag(
        "ACGT", "-G"
    )
    assert call_consensus_insertion(Counter(), 4) is None


def test_consensus_insertion_exists_when_other_lengths_are_abundant():
    """The draft is selected from all reads, not from those in the first part of the file."""
    counts = Counter({_to_insertion_tag("A" * i + "C" * (100 - i)): 1 for i in range(50)})
    counts.update({_to_insertion_tag("ACGT" * 24): 1000})
    assert call_consensus_insertion(counts, 100) is not None
    assert call_consensus_insertion(Counter(dict(reversed(counts.items()))), 100) == call_consensus_insertion(
        counts, 100
    )


@pytest.mark.parametrize(
    "draft, sequences, expected",
    [
        ("ACGT", ["ACT", "ACT", "ACGT"], "ACT"),
        ("ACT", ["ACGT", "ACGT", "ACT"], "ACGT"),
        ("ACGT", ["AGGT", "AGGT", "ACGT"], "AGGT"),
        ("ACGT", ["AGGT", "ACGT"], "ACGT"),  # The draft is retained in the case of a tie
    ],
)
def test_polish_sequence(draft, sequences, expected):
    assert polish_sequence(draft, sequences) == expected


@pytest.mark.parametrize(
    "sizes, expected",
    [([60, 60, 90], 60), ([57, 61, 60, 90, 20], 60), ([58, 58, 62, 62], 62), ([100, 100, 60, 60, 98], 100)],
)
def test_select_sv_size_does_not_depend_on_the_order_of_reads(sizes, expected):
    for values in (sizes, sizes[::-1], sorted(sizes)):
        assert select_sv_size(dict(Counter(values))) == expected
