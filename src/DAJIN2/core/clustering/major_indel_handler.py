from __future__ import annotations

from collections import Counter
from itertools import groupby

from rapidfuzz.distance import Levenshtein

from DAJIN2.utils.midsv_handler import convert_midsvs_to_sequence, is_inversion_tag, is_n_tag

"""
Sequencing errors near an insertion or a deletion shared by many reads change its alignment (e.g. one deletion is
divided into two), and the reads would be reported as other alleles.

Such errors are diverse, whereas the reads of an allele share the same sequence. Therefore, infrequent sequences around
the insertion or deletion are replaced with a similar and much more frequent sequence.
The sequence without mutations is not replaced, because it can be derived from unedited reads.
"""

MIN_PERCENT_OF_MAJOR_INDELS = 20
NUM_BASES_AROUND_INDELS = 10
MAX_LENGTH_OF_REGION = 100
MAX_DISTANCE = 2
MAX_RATIO_OF_ERRORS = 0.03
MAX_RATIO_OF_HOMOPOLYMER_ERRORS = 0.15  # The length of a homopolymer is frequently misread
MIN_LENGTH_OF_HOMOPOLYMER = 3
MIN_RATIO_OF_SUPPORTED_MUTATIONS = 0.05  # The sum of the reads that have the mutation and any other errors


def count_indels(reads: list[dict]) -> tuple[Counter, Counter]:
    """Return the numbers of reads with an insertion or a deletion, and with an unknown base at each locus."""
    indels, unknowns = Counter(), Counter()
    for read in reads:
        # Most of the tags are matches (`=A`)
        differences = [(i, tag) for i, tag in enumerate(read["MIDSV"].split(",")) if tag[0] != "=" or tag[1] in "Nn"]
        indels.update(i for i, tag in differences if tag[0] in "+-")
        unknowns.update(i for i, tag in differences if tag[0] == "=")
    return indels, unknowns


def extract_regions(reads: list[dict], count_control: dict[str, list[int]]) -> list[tuple[int, int]]:
    """Return regions [start, end) around the insertions and deletions that many reads have but the control does not."""
    indels, unknowns = count_indels(reads)
    length = len(count_control["="])
    regions = []
    for i in sorted(indels):
        coverage_control = sum(count_control[key][i] for key in ("=", "+", "-", "*"))
        percent_control = (count_control["+"][i] + count_control["-"][i]) / max(1, coverage_control) * 100
        if indels[i] / (len(reads) - unknowns[i]) * 100 - percent_control < MIN_PERCENT_OF_MAJOR_INDELS:
            continue
        start, end = max(0, i - NUM_BASES_AROUND_INDELS), min(length, i + NUM_BASES_AROUND_INDELS + 1)
        if regions and start <= regions[-1][1]:
            regions[-1] = (regions[-1][0], end)
        else:
            regions.append((start, end))
    return [(start, end) for start, end in regions if end - start <= MAX_LENGTH_OF_REGION]


def differs_in_homopolymer(sequence: str, other: str) -> bool:
    """Return True when the only difference is the length of a homopolymer of `other` by one base."""
    runs, runs_other = ([(base, len(list(run))) for base, run in groupby(s)] for s in (sequence, other))
    if [base for base, _ in runs] != [base for base, _ in runs_other]:
        return False
    differences = [
        (length, length_other) for (_, length), (_, length_other) in zip(runs, runs_other) if length != length_other
    ]
    return (
        len(differences) == 1
        and abs(differences[0][0] - differences[0][1]) == 1
        and (differences[0][1] >= MIN_LENGTH_OF_HOMOPOLYMER)
    )


def is_homopolymer_error(sequence: str, position: int, base: str) -> bool:
    """Return True when the insertion or deletion of the base at the position changes the length of a homopolymer."""
    start = end = position
    while start > 0 and sequence[start - 1] == base:
        start -= 1
    while end < len(sequence) and sequence[end] == base:
        end += 1
    return end - start >= MIN_LENGTH_OF_HOMOPOLYMER


def retain_supported_mutations(replacements: dict[str, str], counts: Counter) -> dict[str, str]:
    """
    Exclude the sequences with a mutation that is too frequent to be an error.

    Reads of a minor allele can have different errors, so that each sequence is infrequent but they share a mutation.
    """
    mutations = {}
    num_reads = Counter()
    for sequence, other in replacements.items():
        mutations[sequence] = set()
        for tag, position, position_sequence in Levenshtein.editops(other, sequence):
            base = other[position] if tag == "delete" else sequence[position_sequence]
            is_homopolymer = tag != "replace" and is_homopolymer_error(other, position, base)
            mutations[sequence].add((other, tag, position, base, is_homopolymer))
        num_reads.update(dict.fromkeys(mutations[sequence], counts[sequence]))

    supported = {
        mutation
        for mutation, count in num_reads.items()
        if count / counts[mutation[0]]
        >= (MAX_RATIO_OF_HOMOPOLYMER_ERRORS if mutation[-1] else MIN_RATIO_OF_SUPPORTED_MUTATIONS)
    }
    return {sequence: other for sequence, other in replacements.items() if supported.isdisjoint(mutations[sequence])}


def find_replacements(counts: Counter, sequence_reference: str) -> dict[str, str]:
    """Return {infrequent sequence: similar and much more frequent sequence}."""
    ranked = sorted(counts, key=lambda sequence: (-counts[sequence], sequence))
    replacements = {}
    for sequence in ranked:
        if sequence == sequence_reference:
            continue
        distances = {}
        for other in ranked:
            ratio = counts[sequence] / counts[other]
            if ratio >= MAX_RATIO_OF_HOMOPOLYMER_ERRORS:
                break
            if other in replacements:
                continue
            if ratio >= MAX_RATIO_OF_ERRORS and not differs_in_homopolymer(sequence, other):
                continue
            distance = Levenshtein.distance(sequence, other, score_cutoff=MAX_DISTANCE)
            if distance <= MAX_DISTANCE:
                distances[other] = distance
        nearest = [other for other, distance in distances.items() if distance == min(distances.values())]
        if len(nearest) == 1:
            replacements[sequence] = nearest[0]
    return retain_supported_mutations(replacements, counts)


def correct_alignments(alignments: list[tuple[str, ...]], sequence_reference: str) -> list[tuple[str, ...]]:
    """Correct the MIDSV tags of the reads in a region."""
    counts_alignments: dict[str, Counter] = {}
    sequences = {}
    for tags, count in Counter(alignments).items():
        if any(is_n_tag(tag) or is_inversion_tag(tag) for tag in tags):
            continue
        sequences[tags] = convert_midsvs_to_sequence(tags)
        counts_alignments.setdefault(sequences[tags], Counter())[tags] = count

    counts = Counter({sequence: sum(count.values()) for sequence, count in counts_alignments.items()})
    replacements = find_replacements(counts, sequence_reference)

    # Reads with the same sequence share the most frequent alignment
    representatives = {s: max(count, key=lambda tags: (count[tags], tags)) for s, count in counts_alignments.items()}
    corrected = {tags: representatives[replacements.get(s, s)] for tags, s in sequences.items()}
    return [corrected.get(tags, tags) for tags in alignments]


def correct_errors_around_major_indels(
    reads: list[dict], count_control: dict[str, list[int]], sequence_reference: str
) -> list[dict]:
    """Correct the MIDSV tags around major insertions and deletions. The input reads are not modified."""
    regions = extract_regions(reads, count_control)
    if not regions:
        return reads

    # Only the tags in the regions are kept to save memory
    alignments = [[] for _ in regions]
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        for region, (start, end) in zip(alignments, regions):
            region.append(tuple(midsv_tags[start:end]))
    corrected = [
        correct_alignments(region, sequence_reference[start:end].upper())
        for region, (start, end) in zip(alignments, regions)
    ]

    reads_corrected = []
    for read, before, after in zip(reads, zip(*alignments), zip(*corrected)):
        if before != after:
            midsv_tags = read["MIDSV"].split(",")
            for (start, end), tags in zip(regions, after):
                midsv_tags[start:end] = tags
            read = read | {"MIDSV": ",".join(midsv_tags)}
        reads_corrected.append(read)
    return reads_corrected
