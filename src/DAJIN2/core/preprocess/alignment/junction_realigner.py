"""
Realign the inserted bases at the junction of a large deletion.

An aligner stops an alignment before the junction when sequence errors are close to the junction. The remaining bases
of the read are described as an insertion next to the deletion, and the deletion becomes longer than the actual one.
For example, "=A,-C,-G, ... ,-A,-T,-T,+A|+T|+T|=G" is converted to "=A,-C,-G, ... ,=A,=T,=T,=G".
"""

from __future__ import annotations

from collections.abc import Iterator

MIN_DELETION_LENGTH = 50
MAX_INSERTION_LENGTH = 100
BAND_WIDTH = 5

MATCH = 1
MISMATCH = -2
GAP = -2


def _calculate_scores(query: str, reference: str) -> list[list[float]]:
    """Calculate the scores of the alignments between query[:i] and reference[:j]."""
    scores = [[float("-inf")] * (len(reference) + 1) for _ in range(len(query) + 1)]
    for i in range(len(query) + 1):
        for j in range(max(0, i - BAND_WIDTH), min(len(reference), i + BAND_WIDTH) + 1):
            if i == 0 or j == 0:
                scores[i][j] = GAP * (i + j)
                continue
            substitution = MATCH if query[i - 1] == reference[j - 1] else MISMATCH
            scores[i][j] = max(scores[i - 1][j - 1] + substitution, scores[i - 1][j] + GAP, scores[i][j - 1] + GAP)
    return scores


def _find_best_ends(query: str, reference: str, scores: list[list[float]]) -> list[tuple[float, int]]:
    """For each length of the query, find the best score and the reference length of alignments ending with a match."""
    best_ends = [(0.0, 0)]
    for i in range(1, len(query) + 1):
        ends = [
            (scores[i - 1][j - 1] + MATCH, -j)
            for j in range(1, len(reference) + 1)
            if query[i - 1] == reference[j - 1]
        ]
        score, j = max(ends, default=(float("-inf"), 0))
        best_ends.append((score, -j))
    return best_ends


def _trace_back(query: str, reference: str, scores: list[list[float]], i: int, j: int) -> list[tuple[str, str]]:
    """Return pairs of (query base, reference base) from the start. An empty string represents a gap."""
    pairs = []
    is_end = True
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            substitution = MATCH if query[i - 1] == reference[j - 1] else MISMATCH
            if is_end or scores[i][j] == scores[i - 1][j - 1] + substitution:
                pairs.append((query[i - 1], reference[j - 1]))
                i, j, is_end = i - 1, j - 1, False
                continue
        if i > 0 and scores[i][j] == scores[i - 1][j] + GAP:
            pairs.append((query[i - 1], ""))
            i -= 1
        else:
            pairs.append(("", reference[j - 1]))
            j -= 1
    return pairs[::-1]


def _align_to_flanks(insertion: str, deletion: str) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    """Align the prefix and the suffix of the insertion to the start and the end of the deletion, respectively."""
    flank_length = min(len(insertion) + BAND_WIDTH, len(deletion) // 2)
    query_left, reference_left = insertion, deletion[:flank_length]
    query_right, reference_right = insertion[::-1], deletion[::-1][:flank_length]

    scores_left = _calculate_scores(query_left, reference_left)
    scores_right = _calculate_scores(query_right, reference_right)
    ends_left = _find_best_ends(query_left, reference_left, scores_left)
    ends_right = _find_best_ends(query_right, reference_right, scores_right)

    # Ties prefer the longer prefix, as MIDSV places the bases shared by both sides on the left side
    best_score, best_left, best_right = 0.0, 0, 0
    right = 0
    for left in range(len(insertion), -1, -1):
        num_remaining = len(insertion) - left
        if ends_right[num_remaining][0] > ends_right[right][0]:
            right = num_remaining
        score = ends_left[left][0] + ends_right[right][0]
        if score > best_score:
            best_score, best_left, best_right = score, left, right

    pairs_left = _trace_back(query_left, reference_left, scores_left, best_left, ends_left[best_left][1])
    pairs_right = _trace_back(query_right, reference_right, scores_right, best_right, ends_right[best_right][1])
    return pairs_left, pairs_right[::-1]


def _to_tags(pairs: list[tuple[str, str]]) -> tuple[list[str], str]:
    """Convert pairs of bases to MIDSV tags. Inserted bases without a following base are returned separately."""
    tags = []
    insertion = ""
    for query, reference in pairs:
        if not reference:
            insertion += f"+{query}|"
            continue
        if not query:
            tag = f"-{reference}"
        elif query == reference or query == "N":
            tag = f"={query}"
        else:
            tag = f"*{reference}{query}"
        tags.append(insertion + tag)
        insertion = ""
    return tags, insertion


def realign_junctions(midsv: str) -> str:
    """Realign the inserted bases that immediately follow a large deletion."""
    if "+" not in midsv:
        return midsv

    tags = midsv.split(",")
    length_deletion = 0
    for i, tag in enumerate(tags):
        if tag.startswith("-"):
            length_deletion += 1
            continue
        start, length_deletion = i - length_deletion, 0
        if i - start < MIN_DELETION_LENGTH or not tag.startswith("+"):
            continue

        *inserted, anchor = tag.split("|")
        insertion = "".join(base[1:] for base in inserted)
        deletion = "".join(base[1:] for base in tags[start:i])
        # The strand of the inserted bases is unknown next to an inversion
        is_inversion = anchor[-1].islower() or (start > 0 and tags[start - 1][-1].islower())
        if len(insertion) > MAX_INSERTION_LENGTH or is_inversion or not (insertion + deletion).isupper():
            continue

        pairs_left, pairs_right = _align_to_flanks(insertion, deletion)
        if not pairs_left and not pairs_right:
            continue

        # The bases between both sides are described as an insertion after the deletion
        num_left = sum(bool(query) for query, _ in pairs_left)
        num_right = sum(bool(query) for query, _ in pairs_right)
        unaligned = [(base, "") for base in insertion[num_left : len(insertion) - num_right]]
        tags_left, _ = _to_tags(pairs_left)
        tags_right, insertion_before_anchor = _to_tags(unaligned + pairs_right)

        tags[start : start + len(tags_left)] = tags_left
        tags[i - len(tags_right) : i] = tags_right
        tags[i] = insertion_before_anchor + anchor
    return ",".join(tags)


def realign_junctions_of_reads(midsv_sample: Iterator[dict]) -> Iterator[dict]:
    for m in midsv_sample:
        m["MIDSV"] = realign_junctions(m["MIDSV"])
        yield m
