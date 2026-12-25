import random

import pytest

from DAJIN2.core.preprocess.alignment.junction_realigner import realign_junctions


def _restore_read(tags: list[str]) -> str:
    read = ""
    for tag in tags:
        for token in tag.split("|"):
            if token[0] in "+=":
                read += token[1]
            elif token[0] == "*":
                read += token[2]
    return read


def _restore_reference(tags: list[str]) -> str:
    return "".join(tag.split("|")[-1][1] for tag in tags)


def _describe(reference: str, start: int, end: int, insertion: str) -> str:
    """Describe a deletion of reference[start:end] with inserted bases."""
    tags = [f"={base}" for base in reference]
    tags[start:end] = [f"-{base}" for base in reference[start:end]]
    tags[end] = "".join(f"+{base}|" for base in insertion) + tags[end]
    return ",".join(tags)


REFERENCE = "".join(random.Random(1).choices("ACGT", k=300))


@pytest.mark.parametrize("num_left, num_right", [(0, 8), (8, 0), (6, 9), (30, 25)])
def test_exact_bases_are_returned_to_both_sides(num_left, num_right):
    # The actual deletion is REFERENCE[100:200], but the alignments ended before the junction
    insertion = REFERENCE[100 - num_left : 100] + REFERENCE[200 : 200 + num_right]
    midsv = _describe(REFERENCE, 100 - num_left, 200 + num_right, insertion)
    tags = realign_junctions(midsv).split(",")
    assert _restore_read(tags) == REFERENCE[:100] + REFERENCE[200:]
    assert _restore_reference(tags) == REFERENCE
    assert sum(tag.startswith("-") for tag in tags) == 100
    assert not any("+" in tag for tag in tags)


@pytest.mark.parametrize("error", ["substitution", "insertion", "deletion"])
@pytest.mark.parametrize("is_left", [True, False])
def test_sequence_errors_are_allowed(error, is_left):
    start, end = (80, 100) if is_left else (200, 220)
    bases = list(REFERENCE[start:end])
    if error == "substitution":
        bases[10] = "A" if bases[10] != "A" else "C"
    elif error == "insertion":
        bases.insert(10, "A" if bases[10] != "A" else "C")
    else:
        bases.pop(10)
    midsv = _describe(REFERENCE, 80 if is_left else 100, 200 if is_left else 220, "".join(bases))
    tags = realign_junctions(midsv).split(",")
    assert _restore_read(tags) == _restore_read(midsv.split(","))
    assert _restore_reference(tags) == REFERENCE
    num_deleted = sum(tag.startswith("-") for tag in tags)
    assert num_deleted == 100 + (error == "deletion")
    assert sum(tag.count("+") for tag in tags) == (error == "insertion")


def test_inserted_bases_unrelated_to_the_flanks_are_retained():
    reference = "ACGT" * 5 + "A" * 100 + "ACGT" * 5
    midsv = _describe(reference, 20, 120, "CGCGCG")
    assert realign_junctions(midsv) == midsv


@pytest.mark.parametrize("seed", range(20))
def test_bases_are_never_lost(seed):
    rng = random.Random(seed)
    insertion = "".join(rng.choices("ACGTN", k=rng.randint(1, 100)))
    start = rng.randint(1, 100)
    midsv = _describe(REFERENCE, start, start + rng.randint(50, 150), insertion)
    tags = realign_junctions(midsv).split(",")
    assert _restore_read(tags) == _restore_read(midsv.split(","))
    assert len(tags) == len(REFERENCE)
    assert all(
        tag.split("|")[-1][1] in (base, "N") and not tag.split("|")[-1].startswith("+")
        for tag, base in zip(tags, REFERENCE)
    )


@pytest.mark.parametrize(
    "midsv",
    [
        # Small deletion
        _describe(REFERENCE, 100, 140, REFERENCE[132:140]),
        # Large insertion
        _describe(REFERENCE, 50, 200, REFERENCE[99:200]),
        # Next to an inversion
        "=a," + _describe(REFERENCE, 0, 100, REFERENCE[92:100]),
        # Without insertions
        _describe(REFERENCE, 100, 200, ""),
    ],
)
def test_other_patterns_are_not_changed(midsv):
    assert realign_junctions(midsv) == midsv
