"""Exploratory substitution-only clustering in no-filter mode."""

from collections import Counter, defaultdict
from math import prod

from scipy.stats import poisson

from DAJIN2.core.clustering.linked_substitutions import linked_substitutions
from DAJIN2.core.mutation.strand_bias_handler import is_strand_biased


def projected_labels(reads, scores, sequence, rates, *, minimum=10, control=None):
    """Compare repeated substitution patterns with their expected counts from other patterns."""
    alleles = {}
    for i, column in enumerate(scores):
        if not column:
            continue
        changes = {tag.split(",")[1] for tag in column}
        if any(len(t) != 3 or not t.startswith("*") or t[-1] not in "ACGT" for t in changes):
            return None
        alleles[i] = {"=" + sequence[i].upper(), *changes}
    if not reads or not 2 <= len(alleles) <= 32 or not rates:
        return None

    extras = linked_substitutions(reads, scores, sequence, control)
    for i, t in sorted(extras):
        alleles.setdefault(i, {"=" + sequence[i]}).add(t)
    if len(alleles) > 32:
        return None
    alleles = dict(sorted(alleles.items()))

    def pattern(read):
        tags = read["MIDSV"].split(",")
        return "".join(tags[i][-1] if tags[i] in tags_i else "?" for i, tags_i in alleles.items())

    counts = defaultdict(Counter)
    totals = Counter()
    keys = []
    for read in reads:
        key = pattern(read)
        keys.append(key)
        counts[key][read["STRAND"]] += 1
        totals[read["STRAND"]] += 1
        if len(counts) > 2048:
            return None
    complete = {key: c.total() for key, c in counts.items() if "?" not in key}
    if sum(complete.values()) < 0.8 * len(reads):
        return None

    unknown_rate = max(rates.values())

    def transition(source, target):
        return prod(
            max(rates.get("*" + a + b, unknown_rate), extras.get((i, "*" + a + b), 0.0))
            for i, a, b in zip(alleles, source, target)
            if a != b
        )

    seeds = []
    dominant = min(complete, key=lambda k: (-complete[k], k))
    for key in sorted(complete, key=lambda s: (-complete[s], s)):
        c = counts[key]
        distance = sum(a != b for a, b in zip(dominant, key))
        floor = 6 if extras and distance >= 2 else minimum
        if complete[key] < floor or min(c["+"], c["-"]) < 2 or is_strand_biased(c, totals):
            continue
        expected = sum(n * transition(k, key) for k, n in complete.items() if k != key)
        if key != dominant and complete[key] <= 2 * expected:
            continue
        if poisson.sf(complete[key] - 1, expected) <= 0.01 / len(complete):
            seeds.append(key)
    if not 2 <= len(seeds) <= 256:
        return None

    labels = {key: i for i, key in enumerate(seeds)}
    for key in counts:
        if key not in labels:
            labels[key] = min(range(len(seeds)), key=lambda i: sum(a != b and b != "?" for a, b in zip(seeds[i], key)))
    return [labels[key] for key in keys]
