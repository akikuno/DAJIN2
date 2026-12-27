"""Explore candidate substitutions conditional on the read's allele at scored sites."""

from collections import Counter

from scipy.stats import hypergeom

from DAJIN2.utils import fileio


def linked_substitutions(reads, scores, sequence, control):
    anchors = [i for i, column in enumerate(scores) if sum(column.values()) > 50]
    if not anchors or len(anchors) > 32 or control is None:
        return {}
    minority = Counter()
    strands = Counter()
    for read in reads:
        tags = read["MIDSV"].split(",")
        if not any(tags[i] == "=" + sequence[i] for i in anchors):
            continue
        for i, t in enumerate(tags):
            if not scores[i] and len(t) == 3 and t[0] == "*" and t[1] == sequence[i] and t[2] in "ACGT":
                minority[i, t] += 1
                strands[i, t, read["STRAND"]] += 1

    candidates = [
        (i, t) for (i, t), n in minority.items() if n >= 6 and min(strands[i, t, "+"], strands[i, t, "-"]) >= 2
    ]
    if not candidates or len(candidates) > 256:
        return {}

    def tables(rows, is_control):
        total, hits = Counter(), Counter()
        for row in rows:
            tags = row["MIDSV"].split(",")
            if is_control:
                group = "control"
            elif any(tags[i] == "=" + sequence[i] for i in anchors):
                group = "minor"
            elif all(tags[i].startswith("*") and tags[i][-1] in "ACGT" for i in anchors):
                group = "major"
            else:
                continue
            for i, t in candidates:
                if tags[i] in (t, "=" + sequence[i]):
                    total[group, i, t] += 1
                    if tags[i] == t:
                        hits[group, i, t] += 1
        return total, hits

    total, hits = tables(reads, False)
    ct, ch = tables(fileio.read_jsonl(control), True)
    total.update(ct)
    hits.update(ch)
    threshold = 0.01 / (3 * len(sequence))
    result = {}
    for i, t in candidates:
        n = total["minor", i, t]
        k = hits["minor", i, t]
        for group in ("major", "control"):
            m = total[group, i, t]
            h = hits[group, i, t]
            if m == 0 or hypergeom.sf(k - 1, n + m, k + h, n) > threshold:
                break
        else:
            result[i, t] = hits["control", i, t] / total["control", i, t]
    return result
