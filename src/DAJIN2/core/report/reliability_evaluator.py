from __future__ import annotations

import os
import re
from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator
from itertools import groupby, permutations

from rapidfuzz.distance import Levenshtein

from DAJIN2.core.clustering.homopolymer_error_handler import is_explained_by_errors
from DAJIN2.utils import midsv_handler

"""
Indicators to judge whether an allele, especially a minor one, really exists in the sample.
Alleles are not removed by these indicators, because true minor alleles can be similar to major alleles.
"""

MAX_UNREAD_BASES = 50
MAX_DISTANCE = 2
MAX_RATIO = 0.1
MIN_LARGE_SV = 50
MAX_SHIFT = 30
MIN_MATCHES_BETWEEN_MUTATIONS = 10
MIN_FLANK = 5
MAX_FLANK = 50
MAX_WINDOW = 20
MARGIN = 10
MIN_OVERLAP = 20
MIN_RATIO_OF_PARENTS = 2
MIN_RATIO_TO_EXPECTED = 2  # The rate of errors varies between loci


def count_unread_bases(midsv_tags: list[str]) -> int:
    """Count the consecutive unknown bases from the first base."""
    for i, tag in enumerate(midsv_tags):
        if not midsv_handler.is_n_tag(tag):
            return i
    return len(midsv_tags)


def is_full_length(midsv: str) -> bool:
    """Most of the reads of PCR amplicons reach both ends of the allele, whereas fragments do not."""
    midsv_tags = midsv.split(",")
    return max(count_unread_bases(midsv_tags), count_unread_bases(midsv_tags[::-1])) <= MAX_UNREAD_BASES


def calc_percent_of_full_length_reads(result_sample: list[dict]) -> dict[int, float]:
    counts = defaultdict(lambda: [0, 0])
    for read in result_sample:
        counts[read["LABEL"]][0] += is_full_length(read["MIDSV"])
        counts[read["LABEL"]][1] += 1
    return {label: round(num_full / num_all * 100, 1) for label, (num_full, num_all) in counts.items()}


def extract_large_svs(midsv_tags: list[str]) -> list[tuple[str, int, int]]:
    """
    Extract deletions, inversions, and insertions of 50 bases or more as (type, start, end).

    The end of an insertion is the start plus its length, so that insertions with different lengths are distinguished.
    """

    def get_type(tag: str) -> str:
        if tag.split("|")[-1].startswith("-"):  # The first deleted base can follow an insertion (e.g. +A|-C)
            return "deletion"
        return "inversion" if midsv_handler.is_inversion_tag(tag) else ""

    large_svs = []
    start = 0
    for sv_type, tags in groupby(midsv_tags, key=get_type):
        end = start + len(list(tags))
        if sv_type and end - start >= MIN_LARGE_SV:
            large_svs.append((sv_type, start, end))
        start = end
    for i, tag in enumerate(midsv_tags):
        num_inserted = tag.count("|")
        if num_inserted >= MIN_LARGE_SV:
            large_svs.append(("insertion", i, i + num_inserted))
    return large_svs


def is_similar(large_sv: tuple[str, int, int], other: tuple[str, int, int]) -> bool:
    """The start and end positions vary between reads because of sequencing errors."""
    return large_sv[0] == other[0] and all(abs(x - y) <= MAX_SHIFT for x, y in zip(large_sv[1:], other[1:]))


def count_reads_with_other_large_svs(large_svs_by_read: list[list[tuple[str, int, int]]]) -> int:
    """Count reads with large mutations that are not shared by half or more of the reads of the allele."""
    # A mutation shared by half of the reads is found in a part of the sorted mutations regardless of the order of reads
    all_svs = sorted(large_sv for large_svs in large_svs_by_read for large_sv in large_svs)
    candidates = set(all_svs[:: len(all_svs) // 100 + 1])
    shared = [
        candidate
        for candidate in candidates
        if sum(any(is_similar(large_sv, candidate) for large_sv in large_svs) for large_svs in large_svs_by_read)
        >= len(large_svs_by_read) / 2
    ]
    return sum(
        any(not any(is_similar(large_sv, other) for other in shared) for large_sv in large_svs)
        for large_svs in large_svs_by_read
    )


def calc_percent_of_reads_with_other_large_svs(result_sample: list[dict]) -> dict[int, float]:
    """
    Calculate the percentage of reads with large deletions, insertions, or inversions that the allele does not have.

    Diverse mutations, each of which is found in only a few reads, do not form alleles.
    Their reads are included in the most similar allele, which can be reported as intact.
    The reads are compared with each other, because their positions are on the sequence of the assigned allele,
    whereas the annotations of the consensus sequences are on the control allele.
    """
    large_svs_by_label = defaultdict(list)
    for read in result_sample:
        large_svs_by_label[read["LABEL"]].append(extract_large_svs(read["MIDSV"].split(",")))
    return {
        label: round(count_reads_with_other_large_svs(large_svs) / len(large_svs) * 100, 1)
        for label, large_svs in large_svs_by_label.items()
    }


def find_original_alleles(
    sequences: dict[int, str], read_numbers: dict[int, int], labels_control: set[int]
) -> dict[int, list[int]]:
    """
    Find the alleles from which each minor allele could be derived by sequencing errors.

    Errors in the reads of an allele can form a cluster (e.g. a 1-base deletion in a homopolymer created by a mutation).
    Such an allele differs from a much more abundant allele only by one or two bases.
    An allele closer to the control allele is not derived from mutant alleles, and the errors in the reads of the control
    allele are not evaluated here, because they have already been compared with the control sample.
    """
    original_alleles = {}
    for label, sequence in sequences.items():
        distances = {
            other: Levenshtein.distance(sequence, sequences[other], score_cutoff=MAX_DISTANCE)
            for other in sequences
            if other in labels_control or read_numbers[label] <= read_numbers[other] * MAX_RATIO
        }
        min_distance = min(distances.values(), default=MAX_DISTANCE + 1)
        if min_distance <= MAX_DISTANCE and label not in labels_control:
            nearest_alleles = {other for other, distance in distances.items() if distance == min_distance}
            original_alleles[label] = sorted(nearest_alleles - labels_control)
    return original_alleles


###########################################################
# Comparison with the control sample
###########################################################


def is_overlapped(range_: tuple[int, int], other: tuple[int, int]) -> bool:
    return range_[0] < other[1] and other[0] < range_[1]


def convert_midsv_to_sequence(midsv: str) -> str:
    if re.search("[a-z]", midsv):
        return midsv_handler.convert_midsvs_to_sequence(midsv.split(",")).upper()
    # Remove the deleted bases, the original bases of substitutions, and the symbols
    return re.sub(r"-[A-Z]|\*[A-Z]|[^A-Z]", "", midsv)


def trim_matches(sequence_control: str, sequence: str, region: list[int]) -> tuple[int, int, int, int]:
    """Exclude the same bases at both ends of the region."""
    start_control, end_control, start, end = region
    while start_control < end_control and start < end and sequence_control[start_control] == sequence[start]:
        start_control, start = start_control + 1, start + 1
    while start_control < end_control and start < end and sequence_control[end_control - 1] == sequence[end - 1]:
        end_control, end = end_control - 1, end - 1
    return start_control, end_control, start, end


def extract_mutated_regions(sequence_control: str, sequence: str) -> list[tuple[int, int, int, int]]:
    """
    Return (start and end on the control allele, start and end on the allele). Adjacent mutations are combined.

    A large insertion can be divided into many insertions around it, because some of its bases match by chance.
    """
    regions = []
    for opcode in Levenshtein.opcodes(sequence_control, sequence):
        if opcode.tag == "equal":
            continue
        start = (opcode.src_start, opcode.dest_start)
        if regions and all(x - y < MIN_MATCHES_BETWEEN_MUTATIONS for x, y in zip(start, regions[-1][1::2])):
            regions[-1][1::2] = opcode.src_end, opcode.dest_end
        else:
            regions.append([opcode.src_start, opcode.src_end, opcode.dest_start, opcode.dest_end])
    return [trim_matches(sequence_control, sequence, region) for region in regions]


def extract_specific_sequences(
    sequence_control: str, sequence: str
) -> list[tuple[str, str, tuple[int, int], tuple[int, int]]]:
    """
    Extract short sequences around each mutation.

    Each item is (sequence of the allele, that of the control, its range on the control, range of the whole mutation).

    The flanks are extended until the sequences are specific, so that they cover the whole homopolymer or repeat.
    Large mutations are represented by both of their junctions, because long sequences always contain sequencing errors.
    """
    specific_sequences = []
    for start_control, end_control, start, end in extract_mutated_regions(sequence_control, sequence):
        loci = [(start_control, end_control, start, end)]
        if max(end_control - start_control, end - start) > MAX_WINDOW:
            loci = [(start_control, start_control, start, start), (end_control, end_control, end, end)]
        for locus_start_control, locus_end_control, locus_start, locus_end in loci:
            for flank in range(MIN_FLANK, MAX_FLANK + 1):
                window = max(0, locus_start_control - flank), min(len(sequence_control), locus_end_control + flank)
                mutated = sequence[max(0, locus_start - flank) : locus_end + flank]
                original = sequence_control[slice(*window)]
                if mutated not in sequence_control and original not in sequence:
                    if "N" not in mutated:
                        # The alignments around the mutation vary between reads
                        whole = (
                            max(0, start_control - flank - MARGIN),
                            min(len(sequence_control), end_control + flank + MARGIN),
                        )
                        specific_sequences.append((mutated, original, window, whole))
                    break
    return specific_sequences


def extract_matches(sequence_control: str, sequence: str) -> list[tuple[int, int, int]]:
    """Return [(start on the control allele, start on the allele, length)] of the matches."""
    regions = extract_mutated_regions(sequence_control, sequence)
    starts = [(0, 0), *((end_control, end) for _, end_control, _, end in regions)]
    ends = [
        *((start_control, start) for start_control, _, start, _ in regions),
        (len(sequence_control), len(sequence)),
    ]
    matches = [
        (start_control, start, end_control - start_control)
        for (start_control, start), (end_control, _) in zip(starts, ends)
    ]
    # Matches inside a small region are also reliable
    small_regions = [region for region in regions if max(region[1] - region[0], region[3] - region[2]) <= MAX_WINDOW]
    for x in Levenshtein.opcodes(sequence_control, sequence):
        if x.tag == "equal" and any(
            region[0] <= x.src_start
            and x.src_end <= region[1]
            and region[2] <= x.dest_start
            and x.dest_end <= region[3]
            for region in small_regions
        ):
            matches.append((x.src_start, x.dest_start, x.src_end - x.src_start))
    return sorted(matches)


def extract_matches_from_both_ends(sequence_control: str, sequence: str) -> list[list[tuple[int, int, int]]]:
    """
    Return the matches of the two alignments, in which gaps are placed at the opposite ends of repeats.

    They are used together so that the results do not depend on the strand of the alleles.
    """
    matches_reversed = [
        (len(sequence_control) - start_control - n, len(sequence) - start - n, n)
        for start_control, start, n in extract_matches(sequence_control[::-1], sequence[::-1])
    ]
    return [extract_matches(sequence_control, sequence), sorted(matches_reversed)]


def convert_range(blocks: list[tuple[int, int, int]], window: tuple[int, int]) -> slice:
    """
    Convert the range on the control allele to that on the allele. It is extended to the nearest matches.

    The bases inserted at the ends of the allele are included when the range reaches the ends of the control allele.
    """
    first, last = window
    length_control = max((start_control + n for start_control, _, n in blocks), default=0)
    starts = [start + min(first - start_control, n) for start_control, start, n in blocks if start_control <= first]
    ends = [start + max(last - start_control, 0) for start_control, start, n in blocks if start_control + n >= last]
    return slice(
        max(starts, default=0) if first > 0 else 0,
        min(ends, default=None) if last < length_control else None,
    )


def extract_corresponding_sequence(
    sequence: str, blocks: list[tuple[int, int, int]], window: tuple[int, int]
) -> str | None:
    """
    Return the sequence of the allele aligned to the window on the control allele.

    `blocks` are (start on the control allele, start on the allele, length) of the matches.
    """
    boundaries = []
    for position in window:
        # The boundaries must be aligned to the control allele
        shifts = [
            start - start_control
            for start_control, start, n in blocks
            if start_control <= position <= start_control + n
        ]
        if not shifts:
            return None
        boundaries.append((position + shifts[0], position + shifts[-1]))
    (start, _), (_, end) = boundaries
    return sequence[start:end]


def extract_unshared_mutations(
    sequence: str, other: str, blocks: list[tuple[int, int, int]]
) -> list[tuple[int, int, str]]:
    """
    Return the mutations that the other allele does not have: [(start and end on the control allele, mutated bases)].

    `blocks` are the matches between the control allele and the other allele. The mutations that overlap with those of the
    other allele are not included.
    """
    mutations = []
    for start_other, end_other, start, end in extract_mutated_regions(other, sequence):
        for start_control, start_block, n in blocks:
            if start_block <= start_other and end_other <= start_block + n:
                shift = start_control - start_block
                mutations.append((start_other + shift, end_other + shift, sequence[start:end]))
                break
    return mutations


def apply_mutations(sequence_control: str, window: tuple[int, int], mutations: list[tuple[int, int, str]]) -> str:
    """Return the sequence of the window on the control allele with the mutations inside it."""
    first, last = window
    sequence, position = "", first
    for start, end, bases in sorted(mutations):
        if position <= start and end <= last:
            sequence += sequence_control[position:start] + bases
            position = end
    return sequence + sequence_control[position:last]


def extract_control_sequences_with_unshared_mutations(
    sequence_control: str, window: tuple[int, int], sequence: str, other: str
) -> set[str]:
    """Return the sequences of the control allele that have only the mutations that the other allele does not have."""
    return {
        apply_mutations(sequence_control, window, extract_unshared_mutations(sequence, other, blocks))
        for blocks in extract_matches_from_both_ends(sequence_control, other)
    }


def extract_sequences_of_other_allele(
    sequence: str,
    blocks: list[tuple[int, int, int]],
    windows: tuple[tuple[int, int], tuple[int, int]],
    sequence_control: str,
    specific_sequences: list[tuple[str, str, tuple[int, int], tuple[int, int]]],
) -> set[str]:
    """
    Return short sequences that show that a read is derived from the other allele at the locus.

    `windows` are the range of the short sequence and that of the whole mutation. The mutations of the other allele in the
    latter (`specific_sequences`) are used when the ends of the former are mutated in the other allele, or when it has a
    long insertion, because long sequences always contain sequencing errors.
    """
    window, whole = windows
    corresponding = extract_corresponding_sequence(sequence, blocks, window)
    if corresponding and len(corresponding) <= window[1] - window[0] + MAX_WINDOW:
        sequences = {corresponding}
    else:
        sequences = {
            mutated for mutated, _, (start, end), _ in specific_sequences if whole[0] <= start and end <= whole[1]
        }
    return {seq for seq in sequences if seq not in sequence_control[slice(*whole)]}


def extract_mutations_inside_shared_insertions(
    sequence_control: str, sequence: str, other: str
) -> tuple[list[tuple[str, str, tuple[int, int], tuple[int, int]]], list[tuple[int, int]]]:
    """
    Extract short sequences around the mutations that the other allele does not have at the same insertion.

    Each item is (sequence of the allele, that of the other allele, range of the insertion on the control allele, range of
    the short sequence on the allele). The ranges of the mutations outside the insertion are also returned.
    """
    regions = extract_mutated_regions(sequence_control, sequence)
    regions_other = extract_mutated_regions(other, sequence)
    mutations, ranges_outside = [], []
    for start_other, end_other, start, end in regions_other:
        region = next((r for r in regions if r[3] - r[2] > MAX_WINDOW and r[2] <= start and end <= r[3]), None)
        if region is None:
            ranges_outside.append((start, end))
            continue
        if max(end_other - start_other, end - start) > MAX_WINDOW:
            continue
        margin = MIN_FLANK + MARGIN
        whole = max(0, region[0] - margin), min(len(sequence_control), region[1] + margin)
        # A mutation next to a large mutation can be aligned as a part of it. The bases on either side of such a mutation
        # are the same as those of the control, whereas neither side of a mutation inside an insertion is.
        # An insertion can also have a copy of the adjacent bases. Therefore, all the bases between the mutation and the
        # end of the large mutation must exist on the control allele.
        start_side, end_side = start_other - (start - region[2]), end_other + region[3] - end
        sides = (
            (other[max(0, start_side - MARGIN) : end_other], end_other - start_side),
            (other[start_other : end_side + MARGIN], end_side - start_other),
        )
        if any(
            len(side) >= MARGIN and 0 < length <= region[1] - region[0] and side in sequence_control[slice(*whole)]
            for side, length in sides
        ):
            ranges_outside.append((start, end))
            continue
        for flank in range(MIN_FLANK, MAX_FLANK + 1):
            mutated = sequence[max(0, start - flank) : end + flank]
            original = other[max(0, start_other - flank) : end_other + flank]
            if mutated not in other and original not in sequence:
                if mutated not in sequence_control and "N" not in mutated:
                    mutations.append(
                        (mutated, original, whole, (max(0, start - flank), min(len(sequence), end + flank)))
                    )
                break
    return mutations, ranges_outside


def count_reads_with_sequences(
    reads: Iterable[tuple[str, str]],
    loci: dict[tuple[str, str, tuple[int, int]], set[str]],
    blocks_by_allele: dict[str, list[tuple[int, int, int]]],
    alternatives: dict[tuple[str, str, tuple[int, int]], set[str]] | None = None,
) -> dict[tuple[str, str, tuple[int, int]], list[int]]:
    """
    Count the reads with the mutated sequence, and those with the original sequence or the sequences of other alleles.

    `reads` are (MIDSV, allele to which the read is aligned). The keys of `loci` are (mutated sequence, original
    sequence, range on the control allele), and the values are the sequences of other alleles.
    Only the bases aligned to the range are used, because similar sequences can exist at other loci.
    `alternatives` are the sequences regarded as the mutated sequence.
    """
    counts = {locus: [0, 0] for locus in loci}
    ranges_by_allele = {}
    for midsv, allele in reads:
        if allele not in ranges_by_allele:
            ranges_by_allele[allele] = {
                window: convert_range(blocks_by_allele[allele], window) for window in {window for _, _, window in loci}
            }
        midsv_tags = midsv.split(",")
        sequences = {
            window: convert_midsv_to_sequence(",".join(midsv_tags[range_allele]))
            for window, range_allele in ranges_by_allele[allele].items()
        }
        for locus, others in loci.items():
            mutated, original, window = locus
            read = sequences[window]
            if original in read:
                counts[locus][1] += 1
            elif mutated in read or any(seq in read for seq in (alternatives or {}).get(locus, ())):
                counts[locus][0] += 1
            elif any(other in read for other in others):
                counts[locus][1] += 1
    return counts


def calc_percents_of_reads_with_mutation(
    sequences: dict[int, str],
    fasta_alleles: dict[str, str],
    read_numbers: dict[int, int],
    reads_sample: Iterable[tuple[str, str]],
    midsvs_control: Iterable[str],
) -> dict[int, tuple[float, float | None]]:
    """
    Calculate the percentages of the reads of the sample and the control that have the mutation of each allele.

    The denominators are the reads that have the sequence of any of the alleles at the locus.
    Mutations shared with a more abundant allele are not used, if the allele has others, because they do not indicate
    whether the allele exists. When several mutations remain, the one that is the most frequent in the control is used.
    The percentages are compared directly rather than by P values, because differences in the error rate between
    the sample and the control are statistically significant when there are many reads.
    When a mutation is next to one shared with a more abundant allele, no control reads have both of them. The control reads
    that have only the former are therefore counted as those with the mutation. When two or more alleles as abundant as the allele are
    the most similar, the mutations that any of them does not have are used.
    When all the mutations are shared but the bases inside a large insertion are different, the latter are used. The control
    does not have the insertion, so that the percentage of the control is None.
    `reads_sample` are (MIDSV, allele to which the read is aligned), and the control reads are aligned to the control.
    """
    sequence_control = fasta_alleles["control"]
    blocks = {label: extract_matches(sequence_control, sequence) for label, sequence in sequences.items()}
    specific_sequences = {
        label: extract_specific_sequences(sequence_control, sequence) for label, sequence in sequences.items()
    }
    loci = {}
    loci_by_label = {}
    loci_inside_insertions = set()
    alternatives = defaultdict(set)
    for label, sequence in sequences.items():
        loci_all, loci_unshared = [], []
        others = [other for other in sequences if other != label]
        abundant = [other for other in others if read_numbers[other] >= read_numbers[label]]
        distances = {other: Levenshtein.distance(sequence, sequences[other]) for other in abundant}
        nearest = [other for other in abundant if distances[other] == min(distances.values())]
        for mutated, original, window, whole in specific_sequences[label]:
            locus = (mutated, original, whole)
            loci_all.append(locus)
            loci.setdefault(locus, set())
            for other in nearest:
                alternatives[locus] |= {
                    seq
                    for seq in extract_control_sequences_with_unshared_mutations(
                        sequence_control, window, sequence, sequences[other]
                    )
                    if seq not in sequence_control[slice(*whole)] and original not in seq
                }
            if not any(mutated in sequences[other][convert_range(blocks[other], whole)] for other in abundant):
                loci_unshared.append(locus)
            # A part of a shared mutation does not indicate that the read is derived from the other allele
            sequence_local = sequence[convert_range(blocks[label], whole)]
            for other in others:
                sequences_other = extract_sequences_of_other_allele(
                    sequences[other], blocks[other], (window, whole), sequence_control, specific_sequences[other]
                )
                loci[locus] |= {seq for seq in sequences_other if seq not in sequence_local}

        loci_inside, ranges_outside = [], []
        for other in nearest:
            mutations_inside, ranges = extract_mutations_inside_shared_insertions(
                sequence_control, sequence, sequences[other]
            )
            ranges_outside.extend(ranges)
            for mutated, original, whole, window in mutations_inside:
                locus = (mutated, original, whole)
                loci_inside.append(locus)
                loci_overlapped = [x for x in loci_all if is_overlapped(whole, x[2])]
                loci.setdefault(locus, set()).update(
                    *(loci[x] for x in loci_overlapped), (original for _, original, _ in loci_overlapped)
                )
                # The other alleles that share the insertion can have different bases at the same position
                for another in others:
                    corresponding = extract_corresponding_sequence(
                        sequences[another], extract_matches(sequence, sequences[another]), window
                    )
                    if (
                        corresponding
                        and corresponding not in sequence
                        and len(corresponding) <= len(mutated) + MAX_WINDOW
                    ):
                        loci[locus].add(corresponding)
        loci_inside_insertions |= set(loci_inside)
        # The junctions of a shared insertion can include the mutations inside it, which the control cannot have
        loci_unshared = [
            x
            for x in loci_unshared
            if not any(is_overlapped(x[2], whole) for _, _, whole in loci_inside)
            or any(x[0] in sequence[max(0, start - len(x[0])) : end + len(x[0])] for start, end in ranges_outside)
        ]
        loci_by_label[label] = loci_unshared or loci_inside or loci_all
    if not loci:
        return {}
    blocks_by_allele = {
        allele: extract_matches(sequence_control, sequence.upper()) for allele, sequence in fasta_alleles.items()
    }
    counts_sample = count_reads_with_sequences(reads_sample, loci, blocks_by_allele)
    counts_control = count_reads_with_sequences(
        ((midsv, "control") for midsv in midsvs_control), loci, blocks_by_allele, alternatives
    )

    def calc_percent(count: list[int]) -> float:
        # No reads have the sequences when all the reads have other mutations at the locus
        return round(count[0] / max(1, sum(count)) * 100, 1)

    percents = {}
    for label, loci_label in loci_by_label.items():
        candidates = [
            (calc_percent(counts_control[locus]), calc_percent(counts_sample[locus]))
            for locus in loci_label
            if sum(counts_control[locus]) and locus not in loci_inside_insertions
        ]
        candidates_inside = [
            calc_percent(counts_sample[locus]) for locus in loci_label if locus in loci_inside_insertions
        ]
        if candidates:
            # When the percentages of the control are the same, the mutation less frequent in the sample is used
            percent_control, percent_sample = min(candidates, key=lambda x: (-x[0], x[1]))
            percents[label] = (percent_sample, percent_control)
        elif candidates_inside:
            percents[label] = (min(candidates_inside), None)
    return percents


###########################################################
# Alleles with the same sequence as the control allele
###########################################################


def count_errors(midsvs: Iterable[str], counts: Counter) -> Iterator[str]:
    """Count the bases and the errors of a single base in the reads, while passing the reads through."""
    for midsv in midsvs:
        for base in "ACGT":
            counts[base] += midsv.count(f"={base}")
        counts.update(re.findall(r"\*[ACGT]{2}", midsv))
        counts.update(re.findall(r"(?<!-[ACGT],)-[ACGT](?!,-)", midsv))
        counts.update(re.findall(r"(?<!\|)\+[ACGT](?=\|[=*-])", midsv))
        yield midsv


def calc_rate_of_reversions(sequence: str, sequence_control: str, counts: Counter) -> float:
    """Return how frequently a single error changes the allele into the control allele. It is 0 when it is impossible."""
    editops = Levenshtein.editops(sequence, sequence_control)
    if len(editops) != 1:
        return 0.0
    tag, position, position_control = editops[0]
    if tag == "insert":
        return counts[f"+{sequence_control[position_control]}"] / max(1, sum(counts[base] for base in "ACGT"))
    base = sequence[position]
    error = f"-{base}" if tag == "delete" else f"*{base}{sequence_control[position_control]}"
    return counts[error] / max(1, counts[base])


def combine_overlapped_loci(
    loci: list[tuple[str, str, tuple[int, int]]],
) -> list[list[tuple[str, str, tuple[int, int]]]]:
    """Alleles can have different mutations at the same locus. A read has only one of them."""
    regions = []
    end_region = 0
    for locus in sorted(loci, key=lambda x: (x[2], x)):
        start, end = locus[2]
        if regions and start < end_region:
            regions[-1].append(locus)
        else:
            regions.append([locus])
            end_region = 0
        end_region = max(end_region, end)
    return regions


def count_reads_with_original_sequences(
    reads: Iterable[tuple[str, str, int]],
    loci: list[tuple[str, str, tuple[int, int]]],
    blocks_by_allele: dict[str, list[tuple[int, int, int]]],
) -> tuple[int, Counter]:
    """
    Count the reads with the original sequences at all the loci, and the other reads with the sequences of any alleles.

    The latter are counted for each allele to which the reads belong. `reads` are (MIDSV, allele to which the read is
    aligned, label of the reported allele). `loci` are (mutated sequence, original sequence, range on the control allele).
    """
    num_original = 0
    counts_mutated = Counter()
    regions = combine_overlapped_loci(loci)
    windows = {window for _, _, window in loci}
    ranges = {
        allele: {window: convert_range(blocks, window) for window in windows}
        for allele, blocks in blocks_by_allele.items()
    }
    for midsv, allele, label in reads:
        midsv_tags = midsv.split(",")
        sequences = {
            window: convert_midsv_to_sequence(",".join(midsv_tags[range_allele]))
            for window, range_allele in ranges[allele].items()
        }
        has_original = [all(original in sequences[window] for _, original, window in region) for region in regions]
        if all(has_original):
            num_original += 1
        elif all(
            x or any(mutated in sequences[window] for mutated, _, window in region)
            for x, region in zip(has_original, regions)
        ):
            counts_mutated[label] += 1
    return num_original, counts_mutated


def evaluate_alleles_identical_to_control(
    sequences: dict[int, str],
    fasta_alleles: dict[str, str],
    read_numbers: dict[int, int],
    reads_sample: list[tuple[str, str, int]],
    counts_errors: Counter,
) -> tuple[dict[int, float], dict[int, list[int]]]:
    """
    Evaluate alleles that have the same sequence as the control allele and are less abundant than a mutant allele.

    Return (the percentages of the sample reads that have the original sequences at the mutations of the more abundant
    alleles, the abundant allele from which the reads can be derived). Errors in the reads of an abundant allele can
    restore the original sequence, when the allele differs from the control only by one base. The abundant alleles are
    also returned when no reads have the original sequence, because the allele can be a mixture of errors.
    `counts_errors` are the numbers of errors in the control reads.
    `reads_sample` are (MIDSV, allele to which the read is aligned, label of the reported allele).
    """
    sequence_control = fasta_alleles["control"]
    percents, original_alleles = {}, {}
    for label, sequence in sequences.items():
        if sequence != sequence_control:
            continue
        abundant = [other for other in sequences if read_numbers[other] > read_numbers[label]]
        loci = [
            (mutated, original, whole)
            for other in abundant
            for mutated, original, _, whole in extract_specific_sequences(sequence_control, sequences[other])
        ]
        if not loci:
            continue
        blocks_by_allele = {
            allele: extract_matches(sequence_control, sequence_allele.upper())
            for allele, sequence_allele in fasta_alleles.items()
        }
        num_original, counts_mutated = count_reads_with_original_sequences(reads_sample, loci, blocks_by_allele)
        num_evaluated = num_original + sum(counts_mutated.values())
        if not num_evaluated:
            continue
        percents[label] = round(num_original / num_evaluated * 100, 1)

        # The errors expected in the reads of all the alleles from which the original sequence is restored are summed up
        candidates = [other for other in abundant if read_numbers[label] <= read_numbers[other] * MAX_RATIO]
        if num_original:
            rates = {
                other: calc_rate_of_reversions(sequences[other], sequence_control, counts_errors)
                * MIN_RATIO_TO_EXPECTED
                for other in candidates
            }
            # Reads that cannot be evaluated because of other errors are not counted
            candidates = [other for other in candidates if rates[other] and counts_mutated[other]]
            if not candidates:
                continue
            num_parents = sum(counts_mutated[other] for other in candidates)
            rate = sum(rates[other] * counts_mutated[other] for other in candidates) / num_parents
            if not is_explained_by_errors(num_original, num_original + num_parents, rate):
                continue
        if candidates:
            original_alleles[label] = candidates
    return percents, original_alleles


###########################################################
# PCR chimeras
###########################################################


def count_known_bases(sequence: str) -> int:
    return len(sequence) - sequence.count("N")


def find_parents_of_chimeras(sequences: dict[int, str], read_numbers: dict[int, int]) -> dict[int, tuple[int, int]]:
    """
    Find two alleles, twice or more as abundant as the allele, whose first and second parts compose each allele.

    An incompletely extended strand can anneal to another allele in the next cycle of PCR (template switching).
    The two alleles must share the sequence at the junction.
    """
    parents = {}
    for label, sequence in sequences.items():
        abundant = [other for other in sequences if read_numbers[other] >= read_numbers[label] * MIN_RATIO_OF_PARENTS]
        prefixes = {other: len(os.path.commonprefix([sequence, sequences[other]])) for other in abundant}
        suffixes = {other: len(os.path.commonprefix([sequence[::-1], sequences[other][::-1]])) for other in abundant}
        candidates = [
            (first, second)
            for first, second in permutations(abundant, 2)
            if prefixes[first] + suffixes[second] >= len(sequence) + MIN_OVERLAP
            and count_known_bases(sequence[len(sequence) - suffixes[second] : prefixes[first]]) >= MIN_OVERLAP
        ]
        if candidates:
            parents[label] = max(candidates, key=lambda pair: sum(read_numbers[other] for other in pair))
    return parents


###########################################################
# main
###########################################################


def evaluate_reliability(
    result_sample: list[dict],
    cons_sequences: dict[str, str],
    fasta_alleles: dict[str, str],
    midsvs_control: Iterable[str],
) -> dict[str, dict]:
    """Return {label (e.g. Allele01): indicators}. The keys of `cons_sequences` are such as "allele01|control|intact|50%"."""
    names = {name.split("|")[0]: name for name in cons_sequences}
    labels = {int(prefix.removeprefix("allele")): prefix for prefix in names}
    sequences = {label: cons_sequences[names[prefix]] for label, prefix in labels.items()}
    read_numbers = {read["LABEL"]: read["READNUM"] for read in result_sample}
    percents = calc_percent_of_full_length_reads(result_sample)
    percents_other_svs = calc_percent_of_reads_with_other_large_svs(result_sample)
    labels_control = {
        label for label, prefix in labels.items() if names[prefix].split("|")[1:3] == ["control", "intact"]
    }
    original_alleles = find_original_alleles(sequences, read_numbers, labels_control)
    parents = find_parents_of_chimeras(sequences, read_numbers)
    reads_sample = [(read["MIDSV"], read["ALLELE"]) for read in result_sample]
    counts_errors = Counter()
    percents_mutation = calc_percents_of_reads_with_mutation(
        sequences, fasta_alleles, read_numbers, reads_sample, count_errors(midsvs_control, counts_errors)
    )
    percents_original, original_alleles_control = evaluate_alleles_identical_to_control(
        sequences,
        fasta_alleles,
        read_numbers,
        [(read["MIDSV"], read["ALLELE"], read["LABEL"]) for read in result_sample],
        counts_errors,
    )
    percents_mutation |= {label: (percent, None) for label, percent in percents_original.items()}
    original_alleles |= original_alleles_control

    def join_names(labels_joined: Iterable[int], separator: str) -> str:
        return separator.join(labels[label].capitalize() for label in labels_joined)

    return {
        prefix.capitalize(): {
            "Percent of full-length reads": percents[label],
            "Percent of reads with other large mutations": percents_other_svs[label],
            "Percent of sample reads with the same mutation": percents_mutation.get(label, (None, None))[0],
            "Percent of control reads with the same mutation": percents_mutation.get(label, (None, None))[1],
            "Possible sequencing errors of": join_names(original_alleles.get(label, []), ", "),
            "Possible PCR chimera of": join_names(parents.get(label, []), " + "),
        }
        for label, prefix in labels.items()
    }
