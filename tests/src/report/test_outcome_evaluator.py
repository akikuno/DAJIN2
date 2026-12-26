from __future__ import annotations

import random

import pytest

from DAJIN2.core.report.outcome_evaluator import evaluate_outcomes

random.seed(1)
CONTROL = "".join(random.choices("ACGT", k=1000))
LOXP = "ATAACTTCGTATAGCATACATTATACGAAGTTAT"
CARGO = "".join(random.choices("ACGT", k=300))
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def substitute(sequence: str, *loci: int) -> str:
    for i in loci:
        sequence = sequence[:i] + {"A": "C", "C": "A", "G": "T", "T": "G"}[sequence[i]] + sequence[i + 1 :]
    return sequence


FLOX = CONTROL[:300] + LOXP + CONTROL[300:700] + LOXP + CONTROL[700:]
LEFT = CONTROL[:300] + LOXP + CONTROL[300:]
KI = CONTROL[:500] + CARGO + CONTROL[500:]
PM = substitute(CONTROL, 500, 506)
DEL = CONTROL[:400] + CONTROL[600:]

CASES = {
    "unedited": ({"flox": FLOX}, CONTROL, ("Unedited", "", "")),
    "exact": ({"flox": FLOX}, FLOX, ("Target", "flox", "2/2")),
    "additional": ({"flox": FLOX}, substitute(FLOX, 100), ("Target with additional mutations", "flox", "2/2")),
    "one_loxp": ({"flox": FLOX}, LEFT, ("Partial", "flox", "1/2")),
    "one_loxp_given": ({"flox": FLOX, "left": LEFT}, LEFT, ("Target", "left", "1/1")),
    "flox_with_left": (
        {"flox": FLOX, "left": LEFT},
        substitute(FLOX, 100),
        ("Target with additional mutations", "flox", "2/2"),
    ),
    "part_of_insertion": (
        {"ki": KI},
        CONTROL[:500] + CARGO[:120] + CONTROL[500:],
        ("Partial", "ki", "0/1"),
    ),
    "one_of_adjacent_substitutions": ({"pm": PM}, substitute(CONTROL, 500), ("Partial", "pm", "0/1")),
    "deletion": ({"del": DEL}, DEL, ("Target", "del", "1/1")),
    "deletion_and_substitution": (
        {"del": DEL},
        substitute(DEL, 700),
        ("Target with additional mutations", "del", "1/1"),
    ),
    "larger_deletion": (
        {"del": DEL},
        CONTROL[:300] + CONTROL[650:],
        ("Target region deleted with different junctions", "del", "0/1"),
    ),
    "shorter_deletion": ({"del": DEL}, CONTROL[:400] + CONTROL[550:], ("Unintended mutations", "", "")),
    "indel_at_the_cut_site": ({"ki": KI}, CONTROL[:500] + CONTROL[503:], ("Unintended mutations", "", "")),
    "unread": ({"pm": PM}, CONTROL[:450] + "N" * 100 + CONTROL[550:], ("Not determined", "", "")),
    "no_target": ({}, substitute(CONTROL, 100), ("Unintended mutations", "", "")),
}


@pytest.mark.parametrize("is_reversed", [False, True])
@pytest.mark.parametrize("case", CASES)
def test_evaluate_outcomes(case, is_reversed):
    targets, sequence, expected = CASES[case]
    targets = {"control": CONTROL, **targets}
    if is_reversed:
        targets = {name: target.translate(COMPLEMENT)[::-1] for name, target in targets.items()}
        sequence = sequence.translate(COMPLEMENT)[::-1]
    for ordered in (targets, dict(reversed(targets.items()))):
        assert tuple(evaluate_outcomes({"Allele01": sequence}, ordered)["Allele01"].values()) == expected


@pytest.mark.parametrize("num_deleted", [1, 2])
def test_deletion_in_homopolymer(num_deleted):
    control = CONTROL[:500] + "C" + "A" * 8 + "G" + CONTROL[500:]
    target = control.replace("C" + "A" * 8 + "G", "C" + "A" * 7 + "G")
    sequence = control.replace("C" + "A" * 8 + "G", "C" + "A" * (8 - num_deleted) + "G")
    expected = "Target" if num_deleted == 1 else "Unintended mutations"
    assert (
        evaluate_outcomes({"Allele01": sequence}, {"control": control, "del": target})["Allele01"]["Editing outcome"]
        == expected
    )
