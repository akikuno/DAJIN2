"""Retain distinct insertion lengths in the clustering scores when multiple lengths have independent support."""

from collections import Counter
from collections.abc import Iterable, Iterator
from pathlib import Path

from DAJIN2.core.clustering.score_handler import calc_threshold, is_more_frequent_than_control
from DAJIN2.core.preprocess.error_correction.strand_bias_handler import is_strand_biased
from DAJIN2.utils import fileio
from DAJIN2.utils.midsv_handler import is_n_tag

MIN_INSERTION_SHARE = 0.20
MIN_COMBINED_SHARE = 0.80


def count_lengths(
    path: Path, sites: Iterable[int], *, control: bool = False
) -> tuple[dict[int, Counter], dict[int, Counter]]:
    """Count covered reads and insertions by strand, without retaining per-read tag lists."""
    coverage = {i: Counter() for i in sites}
    counts = {i: Counter() for i in coverage}
    for read in fileio.read_jsonl(path):
        tags = read["MIDSV"].split(",")
        strand = read["STRAND"]
        for i in coverage:
            tag = tags[i]
            if is_n_tag(tag):
                continue
            coverage[i][strand] += 1
            if tag.startswith("+"):
                # Unresolved insertions count towards the denominator but cannot establish
                # a new group. In the control count even ambiguous evidence against a split.
                length = tag.count("|") if control or "N" not in tag.upper() else 0
                counts[i][length, strand] += 1
    return coverage, counts


def supported_lengths(counts: Counter, coverage: Counter, minimum: int) -> list[int]:
    """Require support on both strands relative to all insertions at this site."""
    cutoff = max(minimum, MIN_INSERTION_SHARE * counts.total())
    supported = []
    for length in sorted({length for length, _ in counts if length}):
        strands = {strand: counts[length, strand] for strand in ("+", "-")}
        if min(strands.values()) and sum(strands.values()) >= cutoff and not is_strand_biased(strands, coverage):
            supported.append(length)
    return supported


def insertion_features(
    sample: Path,
    control: Path,
    scores: list[dict[str, float]],
    mutation_loci: list[set[str]],
    excluded: set[int],
    minimum: int,
) -> list[tuple[int, int]]:
    """Keep the shared insertion score. Only add length columns at sites with two or more enriched lengths."""
    sites = [
        i
        for i, score in enumerate(scores)
        if i not in excluded and any(k.split(",")[1].startswith("+") for k in score)
    ]
    if not sites:
        return []
    depth, counts = count_lengths(sample, sites)
    candidates = {i: supported_lengths(counts[i], depth[i], minimum) for i in sites}
    candidates = {i: lengths for i, lengths in candidates.items() if len(lengths) >= 2}
    if not candidates:
        return []

    control_depth, control_counts = count_lengths(control, candidates, control=True)
    threshold = calc_threshold(mutation_loci)
    features = []
    for i, lengths in candidates.items():
        if not control_depth[i].total():
            continue
        enriched = []
        represented = 0
        for length in lengths:
            n = counts[i][length, "+"] + counts[i][length, "-"]
            m = control_counts[i][length, "+"] + control_counts[i][length, "-"]
            if is_more_frequent_than_control(
                n, m, depth[i].total(), control_depth[i].total(), threshold / len(lengths)
            ):
                enriched.append((i, length))
                represented += n
        # Avoid subdividing a diffuse mixture based on a fraction of its insertions.
        if len(enriched) >= 2 and represented >= MIN_COMBINED_SHARE * counts[i].total():
            features.extend(enriched)
    return features


def add_length_scores(
    rows: Iterator[list[float]], features: list[tuple[int, int]], sample: Path | None = None
) -> Iterator[list[float]]:
    """Append a separate column for each length, even if two lengths have equal support."""
    if not features:
        yield from rows
    elif sample is None:
        for row in rows:
            row.extend([0] * len(features))
            yield row
    else:
        for row, read in zip(rows, fileio.read_jsonl(sample), strict=True):
            tags = read["MIDSV"].split(",")
            for i, length in features:
                row.append(row[i] if tags[i].startswith("+") and tags[i].count("|") == length else 0)
            yield row
