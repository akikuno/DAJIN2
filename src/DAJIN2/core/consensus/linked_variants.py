"""Keep linked changes together when a cluster contains several local sequences."""

from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator
from itertools import pairwise

from DAJIN2.utils.midsv_handler import convert_midsvs_to_sequence

MIN_SECOND_PERCENT = 20
MIN_INSERTION_PERCENT = 80
MAX_GAP = 30
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def group_insertions(cluster: list[dict], minimum: int) -> list[str] | None:
    """Group by the inserted sequence and adjacent bases, ignoring distant errors.

    An N supports the length but cannot found a group. Assign an incomplete
    read only when exactly one independently supported sequence fits it.
    """
    first = cluster[0]["MIDSV"].split(",")
    windows = {i: [] for i in range(len(first) - 1) if first[i].startswith("+") or first[i + 1].startswith("+")}
    for read in cluster:
        if not windows:
            return None
        row = read["MIDSV"].split(",")
        for i in list(windows):
            pair = row[i : i + 2]
            if sum(t.startswith("+") for t in pair) != 1 or any(t.split("|")[-1].startswith("-") for t in pair):
                del windows[i]
                continue
            windows[i].append(convert_midsvs_to_sequence(pair))

    partitions = {}
    for keys in windows.values():
        if len(set(map(len, keys))) != 1:
            continue
        support = defaultdict(Counter)
        for read, key in zip(cluster, keys):
            if set(key) <= set("ACGT"):
                support[key][read["STRAND"]] += 1
        if len(support) < 2 or not all(
            c["+"] and c["-"] and c.total() >= max(minimum, len(cluster) * MIN_SECOND_PERCENT / 100)
            for c in support.values()
        ):
            continue
        resolved = []
        for key in keys:
            if key in support:
                resolved.append(key)
                continue
            matches = [k for k in support if all(x == "N" or x == y for x, y in zip(key, k))]
            if len(matches) != 1:
                break
            resolved.append(matches[0])
        else:
            # Two overlapping windows can describe exactly the same partition.
            order = {}
            partition = tuple(order.setdefault(k, len(order)) for k in resolved)
            partitions[partition] = resolved
    return next(iter(partitions.values())) if len(partitions) == 1 else None


def group_substitutions(cluster: list[dict], minimum: int) -> list[str] | None:
    """Require repeated complete patterns on both strands at linked substitutions."""
    counts = Counter(read["MIDSV"] for read in cluster)
    if len(counts) < 2 or min(counts.values()) < minimum:
        return None
    strands = defaultdict(set)
    for read in cluster:
        strands[read["MIDSV"]].add(read["STRAND"])
    if any(not {"+", "-"} <= s for s in strands.values()):
        return None
    patterns = [s.split(",") for s in counts]
    variable = [i for i, tags in enumerate(zip(*patterns)) if len(set(tags)) > 1]
    if len(variable) < 2 or any(b - a > MAX_GAP for a, b in pairwise(variable)):
        return None
    if any(not row[i].startswith("*") or row[i][-1] not in "ACGT" for row in patterns for i in variable):
        return None
    return [read["MIDSV"] for read in cluster]


def merge_incomplete_insertions(clusters: dict[int, list[dict]]) -> None:
    """Rejoin an upstream split explained by one unread base in an insertion tag.

    Require identical reads within both clusters, the same reference and
    exactly one compatible complete sequence. Leave the raw reads unchanged.
    """
    incomplete = {}
    candidates = defaultdict(set)
    uniform = set()
    for label, cluster in clusters.items():
        first = cluster[0]
        tags = first["MIDSV"]
        if "+" not in tags or any(r["MIDSV"] != tags for r in cluster):
            continue
        uniform.add(label)
        if "N" not in tags:
            continue
        parts = tags.split(",")
        bases = convert_midsvs_to_sequence(parts)
        if set(bases) - set("ACGTN") or bases.count("N") != 1:
            continue
        if not any(t.startswith("+") and "N" in t for t in parts):
            continue
        incomplete[label] = set()
        for base in "ACGT":
            candidates[first.get("ALLELE"), bases.replace("N", base)].add(label)

    if not incomplete:
        return
    # A heterogeneous cluster cannot receive reads, but a matching read
    # inside it still makes assignment to another cluster ambiguous.
    for label, cluster in clusters.items():
        allele = cluster[0].get("ALLELE")
        for tags in {r["MIDSV"] for r in cluster}:
            if "N" in tags:
                continue
            bases = convert_midsvs_to_sequence(tags.split(","))
            for source in candidates.get((allele, bases), ()):
                incomplete[source].add(label)

    sizes = {label: len(cluster) for label, cluster in clusters.items()}
    for label, matches in incomplete.items():
        if len(matches) != 1:
            continue
        target = next(iter(matches))
        if target not in uniform or sizes[target] <= sizes[label]:
            continue
        for read in clusters[label]:
            read["LABEL"] = target
        clusters[target].extend(clusters.pop(label))


def split_linked_variants(reads: list[dict]) -> None:
    """Separate well-supported groups before computing read counts."""
    minimum = max(5, len(reads) // 200)
    clusters = defaultdict(list)
    for read in reads:
        clusters[read["LABEL"]].append(read)
    merge_incomplete_insertions(clusters)
    next_label = max(clusters, default=0) + 1
    for cluster in clusters.values():
        if len(cluster) < 2 * minimum:
            continue
        keys = group_insertions(cluster, minimum) or group_substitutions(cluster, minimum)
        if not keys:
            continue
        unique = sorted(set(keys))
        labels = dict(zip(unique, [cluster[0]["LABEL"], *range(next_label, next_label + len(unique) - 1)]))
        next_label += len(unique) - 1
        for read, key in zip(cluster, keys):
            read["LABEL"] = labels[key]


class ClusterTags:
    """Iterate over a cluster without retaining all the split MIDSV strings."""

    def __init__(self, reads: list[dict]) -> None:
        self.reads = reads

    def __len__(self) -> int:
        return len(self.reads)

    def __iter__(self) -> Iterator[list[str]]:
        for read in self.reads:
            yield read["MIDSV"].split(",")


def restore_shared_insertions(rows: list[list[str]] | ClusterTags, loci: list[set[str]]) -> set[int]:
    """Restore two alternate anchors for a single, strongly supported insertion.

    Count the presence of one insertion before filtering either anchor.
    Its length is a separate choice made from the retained read patterns.
    """
    if len(rows) < 4:
        return set()
    counts = Counter(i for row in rows for i, t in enumerate(row) if t.startswith("+"))
    anchors = {i for i, n in counts.items() if n >= 2 and 100 * n >= MIN_SECOND_PERCENT * len(rows)}
    pairs = set()
    for i in anchors:
        if i + 1 not in anchors or i - 1 in anchors or i + 2 in anchors:
            continue
        if 100 * (counts[i] + counts[i + 1]) < MIN_INSERTION_PERCENT * len(rows):
            continue
        windows = (row[i : i + 2] for row in rows)
        supported = sum(
            sum(t.startswith("+") for t in pair) == 1 and not any(t.split("|")[-1].startswith("-") for t in pair)
            for pair in windows
        )
        if 100 * supported < MIN_INSERTION_PERCENT * len(rows):
            continue
        for j in (i, i + 1):
            loci[j] = loci[j] | {"+"}
        pairs.add(i)
    return pairs


def insertion_length(tags: tuple[str, ...]) -> int:
    """Count inserted bases, including unread ones. Zero means no single insertion."""
    if sum(tag.startswith("+") for tag in tags) != 1:
        return 0
    if any(t.split("|")[-1].startswith("-") for t in tags):
        return 0
    return sum(t.count("|") for t in tags)


def insertion_support(votes: Counter, windows: list[slice]) -> tuple[list[tuple[slice, set[int]]], bool]:
    """Keep equally supported lengths together and flag uncertain or pooled calls."""
    required = []
    mixed = False
    total = votes.total()
    for window in windows:
        lengths = Counter()
        local = Counter()
        for tags, n in votes.items():
            fragment = tags[window]
            size = insertion_length(fragment)
            if not size:
                continue
            lengths[size] += n
            bases = convert_midsvs_to_sequence(list(fragment))
            if "N" not in bases.upper():
                local[bases] += n
        if sum(n >= 2 and 100 * n >= MIN_SECOND_PERCENT * total for n in local.values()) > 1:
            mixed = True
        if not lengths or 100 * lengths.total() < MIN_INSERTION_PERCENT * total:
            continue
        peak = max(lengths.values())
        if 100 * peak < MIN_INSERTION_PERCENT * total:
            mixed = True
        required.append((window, {size for size, n in lengths.items() if n == peak}))
    return required, mixed


def select_linked_calls(
    calls: list[str],
    percentages: list[dict[str, float]],
    rows: Iterable[list[str]],
    sequence: str,
    insertion_pairs: set[int] | None = None,
) -> bool:
    """Resolve unsupported combinations of common, nearby tags using one observed pattern.

    Leave marginal frequencies intact for inspection. Return a warning when
    the consensus needed a joint choice or the available bases were incomplete.
    """
    # A rare alternative can be the only evidence against a synthetic
    # combination. Only replacement candidates need a frequency threshold.
    variable = [i for i, p in enumerate(percentages) if len(p) > 1]
    mixed = any(t.startswith("+") and "N" in t.upper() for t in calls)
    if not variable:
        return mixed
    # One anchor can also represent several incompatible local sequences.
    # Check before skipping single-site groups. Count raw votes, not rounded percentages.
    shared = {i for i in variable if sum(t.startswith("+") for t in percentages[i]) >= 2}
    if len(variable) == 1 and not shared:
        return mixed
    forward = sequence <= sequence.translate(COMPLEMENT)[::-1]
    boundaries = [0, *(j for j, (a, b) in enumerate(pairwise(variable), 1) if b - a > MAX_GAP), len(variable)]
    observed = [tuple(row[i] for i in variable) for row in rows]
    for a, b in pairwise(boundaries):
        loci = variable[a:b]
        if len(loci) < 2 and loci[0] not in shared:
            continue
        votes = Counter(row[a:b] for row in observed)
        current = tuple(calls[i] for i in loci)
        windows = [
            slice(j, j + 2)
            for j, i in enumerate(loci[:-1])
            if insertion_pairs and i in insertion_pairs and loci[j + 1] == i + 1
        ]
        paired = {j for w in windows for j in range(w.start, w.stop)}
        windows.extend(slice(j, j + 1) for j, i in enumerate(loci) if j not in paired and i in shared)
        required, uncertain = insertion_support(votes, windows)
        mixed |= uncertain
        constrained = {j for window, _ in required for j in range(window.start, window.stop)}

        def consistent(tags, required=required):
            return not any("N" in tag.upper() for tag in tags) and all(
                insertion_length(tags[window]) in sizes for window, sizes in required
            )

        if current in votes and consistent(current):
            continue
        mixed = True
        candidates = [
            tags
            for tags, n in votes.items()
            if n >= 2
            and consistent(tags)
            # A supported length can be distributed over many different tags.
            and all(
                j in constrained or percentages[i].get(tag, 0) >= MIN_SECOND_PERCENT - 1e-9
                for j, (i, tag) in enumerate(zip(loci, tags))
            )
        ]
        if not candidates:
            continue

        def priority(tags, votes=votes):
            bases = convert_midsvs_to_sequence(list(tags))
            canonical = bases if forward else bases.translate(COMPLEMENT)[::-1]
            return -votes[tags], canonical, tags

        for i, tag in zip(loci, min(candidates, key=priority)):
            calls[i] = tag
    return mixed
