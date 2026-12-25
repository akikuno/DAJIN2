from __future__ import annotations

import os
import re
from collections import defaultdict
from collections.abc import Iterable
from itertools import groupby, permutations

from rapidfuzz.distance import Levenshtein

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
MIN_OVERLAP = 20
MIN_RATIO_OF_PARENTS = 2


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


def convert_midsv_to_sequence(midsv: str) -> str:
    if re.search("[a-z]", midsv):
        return midsv_handler.convert_midsvs_to_sequence(midsv.split(",")).upper()
    # Remove the deleted bases, the original bases of substitutions, and the symbols
    return re.sub(r"-[A-Z]|\*[A-Z]|[^A-Z]", "", midsv)


def extract_mutated_regions(sequence_control: str, sequence: str) -> list[tuple[int, int, int, int]]:
    """Return (start and end on the control allele, start and end on the allele). Adjacent mutations are combined."""
    regions = []
    for opcode in Levenshtein.opcodes(sequence_control, sequence):
        if opcode.tag == "equal":
            continue
        start = (opcode.src_start, opcode.dest_start)
        if regions and all(x - y < MIN_MATCHES_BETWEEN_MUTATIONS for x, y in zip(start, regions[-1][1::2])):
            regions[-1][1::2] = opcode.src_end, opcode.dest_end
        else:
            regions.append([opcode.src_start, opcode.src_end, opcode.dest_start, opcode.dest_end])
    return [tuple(region) for region in regions]


def extract_specific_sequences(sequence_control: str, sequence: str) -> list[tuple[str, str, tuple[int, int]]]:
    """
    Extract short sequences around each mutation: (sequence of the allele, that of the control, its range on the control).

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
                        specific_sequences.append((mutated, original, window))
                    break
    return specific_sequences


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


def count_reads_with_sequences(
    midsvs: Iterable[str], loci: dict[tuple[str, str], set[str]]
) -> dict[tuple[str, str], list[int]]:
    """
    Count the reads with the mutated sequence, and those with the original sequence or the sequences of other alleles.

    The keys of `loci` are (mutated sequence, original sequence), and the values are the sequences of other alleles.
    """
    counts = {pair: [0, 0] for pair in loci}
    for midsv in midsvs:
        read = convert_midsv_to_sequence(midsv)
        for (mutated, original), others in loci.items():
            # The allele does not have the original sequence. Reads with both have a similar sequence at another locus
            if original in read:
                counts[mutated, original][1] += 1
            elif mutated in read:
                counts[mutated, original][0] += 1
            elif any(other in read for other in others):
                counts[mutated, original][1] += 1
    return counts


def calc_percents_of_reads_with_mutation(
    sequences: dict[int, str],
    sequence_control: str,
    read_numbers: dict[int, int],
    midsvs_sample: Iterable[str],
    midsvs_control: Iterable[str],
) -> dict[int, tuple[float, float]]:
    """
    Calculate the percentages of the reads of the sample and the control that have the mutation of each allele.

    The denominators are the reads that have the sequence of any of the alleles at the locus.
    Mutations shared with a more abundant allele are not used, if the allele has others, because they do not indicate
    whether the allele exists. When several mutations remain, the one that is the most frequent in the control is used.
    The percentages are compared directly rather than by P values, because differences in the error rate between
    the sample and the control are statistically significant when there are many reads.
    """
    blocks = {
        label: [(x.src_start, x.dest_start, x.src_end - x.src_start) for x in opcodes if x.tag == "equal"]
        for label, opcodes in (
            (label, Levenshtein.opcodes(sequence_control, sequence)) for label, sequence in sequences.items()
        )
    }
    loci = defaultdict(set)
    pairs_by_label = {}
    for label, sequence in sequences.items():
        pairs, pairs_unshared = [], []
        for mutated, original, window in extract_specific_sequences(sequence_control, sequence):
            others = {
                other: extract_corresponding_sequence(sequences[other], blocks[other], window)
                for other in sequences
                if other != label
            }
            pairs.append((mutated, original))
            if not any(seq == mutated and read_numbers[other] > read_numbers[label] for other, seq in others.items()):
                pairs_unshared.append((mutated, original))
            loci[mutated, original] |= {seq for seq in others.values() if seq and seq not in {mutated, original}}
        pairs_by_label[label] = pairs_unshared or pairs
    if not loci:
        return {}
    counts_sample = count_reads_with_sequences(midsvs_sample, loci)
    counts_control = count_reads_with_sequences(midsvs_control, loci)

    def calc_percent(count: list[int]) -> float:
        # No reads have the sequences when all the reads have other mutations at the locus
        return round(count[0] / max(1, sum(count)) * 100, 1)

    percents = {}
    for label, pairs in pairs_by_label.items():
        candidates = [
            (calc_percent(counts_control[pair]), calc_percent(counts_sample[pair]))
            for pair in pairs
            if sum(counts_control[pair])
        ]
        if candidates:
            # When the percentages of the control are the same, the mutation less frequent in the sample is used
            percent_control, percent_sample = min(candidates, key=lambda x: (-x[0], x[1]))
            percents[label] = (percent_sample, percent_control)
    return percents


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
    result_sample: list[dict], cons_sequences: dict[str, str], sequence_control: str, midsvs_control: Iterable[str]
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
    percents_mutation = calc_percents_of_reads_with_mutation(
        sequences, sequence_control, read_numbers, (read["MIDSV"] for read in result_sample), midsvs_control
    )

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
