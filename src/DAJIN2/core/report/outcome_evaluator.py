from __future__ import annotations

from DAJIN2.core.report.reliability_evaluator import (
    MAX_FLANK,
    MAX_SHIFT,
    MIN_FLANK,
    MIN_LARGE_SV,
    extract_corresponding_sequence,
    extract_matches_from_both_ends,
    extract_mutated_regions,
)

"""
Compare each allele with the alleles given by the user, and report whether the intended edits are introduced.
"""

MIN_INSERTED_BASES = 20

TARGET = "Target"
TARGET_WITH_OTHERS = "Target with additional mutations"
DIFFERENT_JUNCTIONS = "Target region deleted with different junctions"
PARTIAL = "Partial"
UNINTENDED = "Unintended mutations"
UNEDITED = "Unedited"
UNKNOWN = "Not determined"
OUTCOMES = [TARGET, TARGET_WITH_OTHERS, DIFFERENT_JUNCTIONS, PARTIAL, UNINTENDED, UNKNOWN]


def extract_window(sequence_control: str, target: str, region: tuple[int, int, int, int]) -> str | None:
    """Return the sequence around the edit, which is extended until it distinguishes the target from the control."""
    start_control, end_control, start, end = region
    for flank in range(MIN_FLANK, MAX_FLANK + 1):
        window = target[max(0, start - flank) : end + flank]
        original = sequence_control[max(0, start_control - flank) : end_control + flank]
        if window not in sequence_control and original not in target:
            return window
    return None


def has_part_of_substitutions(
    sequence_control: str, target: str, sequence: str, region: tuple[int, int, int, int], blocks: list
) -> bool:
    """Return True when some of the adjacent substitutions are introduced."""
    start_control, end_control, start, end = region
    original, edited = sequence_control[start_control:end_control], target[start:end]
    observed = extract_corresponding_sequence(sequence, blocks, (start_control, end_control))
    if len(original) != len(edited) or observed is None or len(observed) != len(edited):
        return False
    return any(x != y and y == z for x, y, z in zip(original, edited, observed))


def has_part_of_insertion(
    sequence_control: str, target: str, sequence: str, region: tuple[int, int, int, int]
) -> bool:
    """Return True when consecutive bases of the insertion, which are not found in the control, are introduced."""
    _, _, start, end = region
    kmers = {target[i : i + MIN_INSERTED_BASES] for i in range(start, end - MIN_INSERTED_BASES + 1)}
    return any(kmer in sequence and kmer not in sequence_control for kmer in kmers)


def is_deleted_with_different_junctions(
    region: tuple[int, int, int, int], regions_allele: list[tuple[int, int, int, int]]
) -> bool:
    """Return True when the allele lacks the whole region of a large deletion, but the ends of the deletion differ."""
    start_control, end_control, start, end = region
    if (end_control - start_control) - (end - start) < MIN_LARGE_SV:
        return False
    return any(
        x[0] <= start_control + MAX_SHIFT
        and x[1] >= end_control - MAX_SHIFT
        and (x[1] - x[0]) - (x[3] - x[2]) >= MIN_LARGE_SV
        for x in regions_allele
    )


def evaluate_outcome(sequence_control: str, target: str, sequence: str) -> tuple[str, int, int]:
    """Return (outcome, number of introduced edits, number of edits of the target)."""
    regions = [
        (region, window)
        for region in extract_mutated_regions(sequence_control, target)
        if (window := extract_window(sequence_control, target, region))
    ]
    num_edits = len(regions)
    if sequence == target:
        return TARGET, num_edits, num_edits
    missing = [region for region, window in regions if window not in sequence]
    num_introduced = num_edits - len(missing)
    if num_edits and not missing:
        return TARGET_WITH_OTHERS, num_introduced, num_edits
    regions_allele = extract_mutated_regions(sequence_control, sequence)
    if missing and all(is_deleted_with_different_junctions(region, regions_allele) for region in missing):
        return DIFFERENT_JUNCTIONS, num_introduced, num_edits
    if num_introduced or any(has_part_of_insertion(sequence_control, target, sequence, region) for region in missing):
        return PARTIAL, num_introduced, num_edits
    for blocks in extract_matches_from_both_ends(sequence_control, sequence):
        if any(has_part_of_substitutions(sequence_control, target, sequence, region, blocks) for region in missing):
            return PARTIAL, num_introduced, num_edits
    if not num_edits or "N" in sequence:  # The edits may be in the unread bases
        return UNKNOWN, num_introduced, num_edits
    return UNINTENDED, num_introduced, num_edits


def evaluate_outcomes(sequences: dict[str, str], targets: dict[str, str]) -> dict[str, dict[str, str]]:
    """
    Report the target allele closest to each allele and how it is edited.

    `targets` are the alleles given by the user, including the control allele.
    """
    sequence_control = targets["control"].upper()
    targets = {name: target.upper() for name, target in targets.items() if target.upper() != sequence_control}
    outcomes = {}
    for label, sequence in sequences.items():
        sequence = sequence.upper()
        if sequence == sequence_control or not targets:
            outcome = UNEDITED if sequence == sequence_control else UNINTENDED
            outcomes[label] = {"Editing outcome": outcome, "Closest target": "", "Introduced edits": ""}
            continue
        results = []
        for name, target in targets.items():
            outcome, num_introduced, num_edits = evaluate_outcome(sequence_control, target, sequence)
            # A target with more edits is preferred when all of them are introduced
            results.append((OUTCOMES.index(outcome), -num_introduced, num_edits, name))
        rank, num_introduced, num_edits, name = min(results)
        is_target = OUTCOMES[rank] in {TARGET, TARGET_WITH_OTHERS, DIFFERENT_JUNCTIONS, PARTIAL}
        outcomes[label] = {
            "Editing outcome": OUTCOMES[rank],
            "Closest target": name if is_target else "",
            "Introduced edits": f"{-num_introduced}/{num_edits}" if is_target else "",
        }
    return outcomes
