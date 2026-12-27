"""Exploratory no-filter split for one isolated, shared short insertion."""

from collections import Counter, defaultdict
from math import prod
from pathlib import Path

from rapidfuzz.distance import Levenshtein
from scipy.stats import poisson

from DAJIN2.core.clustering.anchored_length import RADIUS, anchored_word
from DAJIN2.core.clustering.complete_patterns import RESOLVED
from DAJIN2.core.mutation.strand_bias_handler import is_strand_biased
from DAJIN2.utils import fileio
from DAJIN2.utils.midsv_handler import convert_midsvs_to_sequence

MAX_INSERTION = 20


def local_insertion_labels(
    reads: list[dict], control: Path, loci: list[set[str]], rates: dict[str, float]
) -> list[int] | None:
    """Recover observed templates before insertion compression. Abstain outside a narrow case."""
    sites = [i for i, types in enumerate(loci) if types]
    if not sites or sites[-1] - sites[0] > 6 or any(loci[i] != {"+"} for i in sites) or len(reads) < 20:
        return None
    changes = {"*" + a + b for a in "ACGT" for b in "ACGT" if a != b}
    if not changes.issubset(rates) or any(not 0 < rates[key] < 1 for key in changes):
        return None
    if any(sum(rates["*" + a + b] for b in "ACGT" if b != a) >= 0.1 for a in "ACGT"):
        return None
    for radius in (3, 5, 7):
        labels = _split_window(reads, control, loci, sites, radius, rates)
        if labels is not None:
            return labels
    bounds = _displaced_bounds(reads, sites, len(loci), radius)
    if bounds is None:
        return None
    return _split_window(reads, control, loci, sites, radius, rates, bounds=bounds)


def _displaced_bounds(reads, sites, length, radius):
    """Extend only toward an observed, unambiguous gap beyond the last window.

    A shifted alignment can separate a deletion from its compensating insertion.
    Keep the original sequence, support and control checks over the expanded
    interval. Do not impute missing insertions or search beyond one short event.
    """
    start, stop = sites[0] - radius, sites[-1] + radius + 1
    if start < 0 or stop > length:
        return None
    left, right = start, stop
    low, high = max(0, sites[0] - MAX_INSERTION), min(length, sites[-1] + MAX_INSERTION + 1)
    for read in reads:
        tags = read["MIDSV"].split(",", high)
        central = tags[start:stop]
        if len(central) != stop - start or any(len(t) > 64 or not RESOLVED.fullmatch(t) for t in central):
            return None
        if len(convert_midsvs_to_sequence(central)) > stop - start:
            continue
        gaps = [i for i in range(low, min(high, len(tags))) if tags[i].startswith("+")]
        if len(gaps) != 1 or start <= gaps[0] < stop:
            return None
        left, right = min(left, gaps[0]), max(right, gaps[0] + 1)
    if (left, right) == (start, stop):
        return None
    return left, right


def _split_window(reads, control, loci, sites, radius, rates, *, bounds=None):
    """Reconstruct the same region across all reads even when gap placement varies."""
    start, stop = bounds or (sites[0] - radius, sites[-1] + radius + 1)
    if start < 0 or stop > len(loci):
        return None

    def window(read):
        return read["MIDSV"].split(",", stop)[start:stop]

    totals = Counter()
    support = defaultdict(Counter)
    keys = []
    ref = None
    for read in reads:
        tags = window(read)
        if len(tags) != stop - start or any(len(t) > 64 or not RESOLVED.fullmatch(t) for t in tags):
            return None
        reference = "".join(t.rsplit("|", 1)[-1][1] for t in tags)
        if ref is None:
            ref = reference
        if ref != reference:
            return None
        seq = convert_midsvs_to_sequence(tags)
        if not 1 <= len(seq) - len(ref) <= MAX_INSERTION:
            return None
        support[seq][read["STRAND"]] += 1
        if len(support) > 2048:
            return None
        totals[read["STRAND"]] += 1
        keys.append(seq)

    # Use exact copies as the denominator, so the transition odds compare
    # replacement with correct base calling at each differing position.
    correct = {a: 1 - sum(rates["*" + a + b] for b in "ACGT" if b != a) for a in "ACGT"}
    # Distinct gap placements may encode the same inserted sequence.
    # Require a common single-gap explanation across all credible templates.
    anchors = {i - start for i in sites}
    seeds = []
    for seq in sorted(support, key=lambda k: (-support[k].total(), k)):
        c = support[seq]
        if c.total() < 10:
            break
        expected = sum(
            support[other].total() * prod(rates["*" + a + b] / correct[a] for a, b in zip(other, seq) if a != b)
            for other in seeds
            if len(other) == len(seq)
        )
        if c.total() <= 1.5 * expected or poisson.sf(c.total() - 1, expected) > 0.01 / len(support):
            continue
        anchors = {i for i in anchors if seq.startswith(ref[:i]) and seq.endswith(ref[i:])}
        if not anchors:
            return None
        if min(c["+"], c["-"]) < 2 or is_strand_biased(c, totals):
            return None
        seeds.append(seq)
        if len(seeds) > 100:
            return None
    interpolated = sum(support[s].total() / prod(correct[b] for b in s) for s in seeds)
    if len(seeds) < 2 or interpolated < 0.8 * len(reads) or sum(support[s].total() for s in seeds) < 0.6 * len(reads):
        return None
    strands = Counter()
    for read in fileio.read_jsonl(control):
        tags = window(read)
        if len(tags) != len(ref) or any(
            t[0:1] not in ("=", "*") or t[1:2] != b or not RESOLVED.fullmatch(t) for t, b in zip(tags, ref)
        ):
            return None
        strands[read["STRAND"]] += 1
    if min(strands["+"], strands["-"]) < 2 or strands.total() < 10:
        return None
    labels = {s: i for i, s in enumerate(seeds)}
    for key in support:
        if key not in labels:
            labels[key] = min(
                range(len(seeds)), key=lambda i: (Levenshtein.distance(key, seeds[i]), abs(len(key) - len(seeds[i])))
            )
    return [labels[k] for k in keys]


def stable_single_insertion(reads, control, loci, rates):
    """Check the net length between matching flanks before treating scattered gaps as WT.

    Only applicable to a single, isolated, dominant one-base insertion. Reject
    conflicting lengths and local sequences with support beyond control noise.
    """
    sites = [i for i, types in enumerate(loci) if types]
    if len(sites) != 1 or len(reads) < 20:
        return None
    i = sites[0]
    if not {"+"} <= loci[i] <= {"+", "-"} or i < RADIUS or i + RADIUS > len(loci):
        return None
    correct = {}
    for a in "ACGT":
        errors = [rates.get("*" + a + b, 0) for b in "ACGT" if a != b]
        if not all(v > 0 for v in errors) or not sum(errors) < 0.1:
            return None
        correct[a] = 1 - sum(errors)

    def window(read):
        return read["MIDSV"].split(",", i + RADIUS)[i - RADIUS : i + RADIUS]

    ref = None
    groups = [Counter(), Counter()]
    words = [Counter(), Counter()]
    labels = []
    for read in reads:
        tags = window(read)
        word = anchored_word(tags)
        if word is None or len(word) not in (6, 7):
            return None
        reference = "".join(t.rsplit("|", 1)[-1][1] for t in tags)
        if ref is None:
            ref = reference
        if ref != reference:
            return None
        delta = len(word) - 6
        words[delta][word] += 1
        groups[delta][read["STRAND"]] += 1
        labels.append(1 - delta)
    if groups[1].total() < 0.8 * len(reads):
        return None
    # A comparable, gap-free local control is necessary but does not rule out
    # sample-specific sequencing errors.
    strands = Counter()
    mismatches = 0
    for read in fileio.read_jsonl(control):
        tags = window(read)
        if len(tags) != len(ref) or any(
            t[:1] not in ("=", "*") or t[1:2] != b or not RESOLVED.fullmatch(t) for t, b in zip(tags, ref)
        ):
            return None
        strands[read["STRAND"]] += 1
        mismatches += sum(t.startswith("*") for t in tags)
    if min(strands["+"], strands["-"]) < 2 or strands.total() < 10:
        return None

    # Estimate one local error multiplier. Preserve the relative rates of
    # different substitutions rather than fitting 12 sparse local counts.
    predicted = strands.total() * sum(1 - correct[b] for b in ref)
    if not predicted or not mismatches:
        return None
    scale = mismatches / predicted
    rates = {tag: rate * scale for tag, rate in rates.items()}
    correct = {a: 1 - scale * (1 - prob) for a, prob in correct.items()}
    if min(correct.values()) <= 0.9:
        return None
    total = groups[0] + groups[1]
    for delta, counts in enumerate(groups):
        if not counts:
            continue
        if min(counts["+"], counts["-"]) < 2 or counts.total() < 10 or is_strand_biased(counts, total):
            return None
        candidates = words[delta]
        word, n = candidates.most_common(1)[0]
        if n < 0.8 * counts.total() or word[:3] + word[3 + delta :] != ref[RADIUS - 3 : RADIUS + 3]:
            return None
        for other, freq in candidates.items():
            if other == word or freq < 5:
                continue
            expected = n * prod(rates["*" + a + b] / correct[a] for a, b in zip(word, other) if a != b)
            if poisson.sf(freq - 1, expected) <= 0.01 / len(candidates):
                return None
    return labels
