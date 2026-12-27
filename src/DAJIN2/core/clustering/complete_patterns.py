"""Separate fully resolved, repeatedly observed read sequences in no-filter mode."""

import re
from collections import Counter, defaultdict
from pathlib import Path

from DAJIN2.core.mutation.strand_bias_handler import is_strand_biased
from DAJIN2.utils import fileio
from DAJIN2.utils.midsv_handler import convert_midsvs_to_sequence

RESOLVED = re.compile(r"(?:\+[ACGT]\|)*(?:[=-][ACGT]|\*[ACGT]{2})")


def indel_neighborhood(reference: str, positions: set[int]) -> set[int]:
    """Include both potential anchors and every position in a touching run."""
    result = set()
    for i in positions:
        for step in (-1, 1):
            j = i + step
            while 0 <= j < len(reference) and j not in result:
                result.add(j)
                if not 0 <= j + step < len(reference) or reference[j] != reference[j + step]:
                    break
                j += step
    return result | positions


def complete_patterns(reads: list[dict], control: Path, minimum: int = 10) -> dict[str, int] | None:
    """Group by bases rather than the aligner's choice of insertion or deletion anchor."""
    if len(reads) < 2 * minimum:
        return None
    totals = Counter()
    patterns = {}
    for r in reads:
        tag = r["MIDSV"]
        if tag not in patterns:
            if len(patterns) >= len(reads) // minimum:
                return None
            patterns[tag] = Counter()
        patterns[tag][r["STRAND"]] += 1
        totals[r["STRAND"]] += 1
    if len(patterns) < 2:
        return None

    changed, indels = set(), set()
    reference = None
    sequence_by_pattern = {}
    support = defaultdict(Counter)
    for pattern, counts in patterns.items():
        tags = pattern.split(",")
        if not all(RESOLVED.fullmatch(t) for t in tags):
            return None
        ref = "".join(t.rsplit("|", 1)[-1][1] for t in tags)
        if reference is not None and ref != reference:
            return None
        reference = ref
        changed.update(i for i, t in enumerate(tags) if t.startswith("*"))
        indels.update(i for i, t in enumerate(tags) if t.startswith(("+", "-")))
        sequence = convert_midsvs_to_sequence(tags)
        if not sequence:
            return None
        sequence_by_pattern[pattern] = sequence
        support[sequence].update(counts)

    if len(support) < 2 or any(
        c.total() < minimum or min(c["+"], c["-"]) < 2 or is_strand_biased(c, totals) for c in support.values()
    ):
        return None
    changed.update(indel_neighborhood(reference, indels))
    if not changed:
        return None
    strands = Counter()
    for r in fileio.read_jsonl(control):
        tags = r["MIDSV"].split(",")
        if len(tags) != len(reference) or any(tags[i] != "=" + reference[i] for i in changed):
            return None
        strands[r["STRAND"]] += 1
    if min(strands["+"], strands["-"]) < 2 or strands.total() < minimum:
        return None
    labels = {seq: i for i, seq in enumerate(sorted(support))}
    return {pattern: labels[seq] for pattern, seq in sequence_by_pattern.items()}
