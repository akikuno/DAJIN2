"""Measure local net length between matched reference bases."""

from collections import Counter
from itertools import groupby

from DAJIN2.core.clustering.complete_patterns import RESOLVED
from DAJIN2.utils.midsv_handler import convert_midsvs_to_sequence

RADIUS = 24
FLANK = 4


def _boundary(tags):
    """Find the outermost complete match run on one side, outside the central 20 bases."""
    run = 0
    for j, tag in enumerate(tags[: RADIUS - 10]):
        run = run + 1 if tag.startswith("=") else 0
        if run == FLANK:
            return j + 1
    # Substitutions alone cannot shift a boundary; a gap without a
    # matching flank is ambiguous and must not be assigned by force.
    if all(t[0] in "=*" for t in tags[: RADIUS - 10]):
        return FLANK
    return None


def anchored_word(tags):
    """Return three flanking bases per side plus any inserted sequence."""
    if len(tags) != 2 * RADIUS or any(len(t) > 64 or not RESOLVED.fullmatch(t) for t in tags):
        return None
    left, right = _boundary(tags), _boundary(tags[::-1])
    if left is None or right is None:
        return None
    seq = convert_midsvs_to_sequence(tags[left:-right])
    delta = len(seq) - (len(tags) - left - right)
    if delta < 0:
        return None
    start = RADIUS - left - 3
    return seq[start : start + 6 + delta]


def unresolved_reference_labels(reads):
    """Flag final intact control groups contradicted by strong local net gains.

    Input is sorted by final label. Use all retained reads, including those
    without resolved flanks in the denominator. Do not modify assignments.
    """
    result = set()
    for label, group in groupby(reads, key=lambda read: read["LABEL"]):
        cluster = list(group)
        first = cluster[0]
        if first["ALLELE"] != "control" or first["NAME"].rsplit("_", 2)[-2] != "intact":
            continue
        if len(cluster) < 5:
            continue
        counts = Counter(i for read in cluster for i, t in enumerate(read["MIDSV"].split(",")) if t.startswith("+"))
        if not counts:
            continue
        site = min(counts, key=lambda i: (-counts[i], i))
        if site < RADIUS or sum(n for i, n in counts.items() if abs(i - site) <= 10) < 0.8 * len(cluster):
            continue
        support = 0
        for read in cluster:
            tags = read["MIDSV"].split(",", site + RADIUS)[site - RADIUS : site + RADIUS]
            word = anchored_word(tags)
            if word and len(word) > 6:
                support += 1
        if support >= 0.8 * len(cluster):
            result.add(label)
    return result
