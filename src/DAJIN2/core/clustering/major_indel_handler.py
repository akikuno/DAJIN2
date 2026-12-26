from __future__ import annotations

from collections import Counter
from itertools import groupby

from rapidfuzz.distance import Levenshtein

from DAJIN2.core.clustering.homopolymer_error_handler import (
    estimate_loss_rate,
    is_explained_by_errors,
)
from DAJIN2.utils.midsv_handler import convert_midsvs_to_sequence, is_inversion_tag, is_n_tag

"""
Sequencing errors near an insertion or a deletion shared by many reads change its alignment (e.g. one deletion is
divided into two), and the reads would be reported as other alleles. The same applies to substitutions close to each
other, such as those of a codon.

Such errors are diverse, whereas the reads of an allele share the same sequence. Therefore, infrequent sequences around
the mutations are replaced with a similar and much more frequent sequence.
The sequence without mutations is not replaced, because it can be derived from unedited reads.
"""

MIN_PERCENT_OF_MAJOR_MUTATIONS = 20
MAX_DISTANCE_OF_SUBSTITUTIONS = 10
NUM_BASES_AROUND_MUTATIONS = 10
MAX_LENGTH_OF_REGION = 100
MAX_DISTANCE = 2
MAX_RATIO_OF_ERRORS = 0.03
MAX_RATIO_OF_LOST_BASES = 0.5  # Homopolymers whose bases are lost more frequently are regarded as mutations
MIN_LENGTH_OF_HOMOPOLYMER = 3
MIN_LENGTH_OF_REPEATED_BASES = 2
MAX_RATIO_OF_OTHER_ERRORS = 0.1  # The other errors of the reads that have a mutation, relative to the length
MIN_RATIO_OF_SUPPORTED_MUTATIONS = 0.05  # The sum of the reads that have the mutation and any other errors


def count_differences(reads: list[dict]) -> tuple[Counter, Counter, Counter]:
    """Return the numbers of reads with an indel, a substitution, and an unknown base at each locus."""
    indels, substitutions, unknowns = Counter(), Counter(), Counter()
    for read in reads:
        # Most of the tags are matches (`=A`)
        differences = [(i, tag) for i, tag in enumerate(read["MIDSV"].split(",")) if tag[0] != "=" or tag[1] in "Nn"]
        indels.update(i for i, tag in differences if tag[0] in "+-")
        substitutions.update(i for i, tag in differences if tag[0] == "*")
        unknowns.update(i for i, tag in differences if tag[0] == "=")
    return indels, substitutions, unknowns


def extract_regions(reads: list[dict], count_control: dict[str, list[int]]) -> list[tuple[int, int]]:
    """
    Return regions [start, end) around the major mutations, which many reads have but the control does not.

    The mutations are insertions, deletions, and substitutions close to each other. A single substitution is not included.
    """
    indels, substitutions, unknowns = count_differences(reads)
    length = len(count_control["="])

    def is_major(i: int, num_reads: int, mutations: str) -> bool:
        coverage_control = sum(count_control[key][i] for key in ("=", "+", "-", "*"))
        percent_control = sum(count_control[key][i] for key in mutations) / max(1, coverage_control) * 100
        percent = num_reads / max(1, len(reads) - unknowns[i]) * 100
        return percent - percent_control >= MIN_PERCENT_OF_MAJOR_MUTATIONS

    loci = {i for i, count in indels.items() if is_major(i, count, "+-")}
    loci_substitutions = sorted(i for i, count in substitutions.items() if is_major(i, count, "*"))
    for i, j in zip(loci_substitutions, loci_substitutions[1:]):
        if j - i <= MAX_DISTANCE_OF_SUBSTITUTIONS:
            loci |= {i, j}

    regions = []
    for i in sorted(loci):
        start, end = max(0, i - NUM_BASES_AROUND_MUTATIONS), min(length, i + NUM_BASES_AROUND_MUTATIONS + 1)
        if regions and start <= regions[-1][1]:
            regions[-1] = (regions[-1][0], end)
        else:
            regions.append((start, end))
    return [(start, end) for start, end in regions if end - start <= MAX_LENGTH_OF_REGION]


def find_misread_homopolymer(sequence: str, other: str) -> tuple[str, int] | None:
    """
    Return (base, length) of the homopolymer of `other` when the only difference is that the sequence lost its one base.

    Insertions into homopolymers are not included, because they are much rarer than deletions.
    """
    runs, runs_other = ([(base, len(list(run))) for base, run in groupby(s)] for s in (sequence, other))
    if [base for base, _ in runs] != [base for base, _ in runs_other]:
        return None
    differences = [run + (length,) for run, (_, length) in zip(runs_other, runs) if run[1] != length]
    if len(differences) != 1:
        return None
    base, length_other, length = differences[0]
    if length != length_other - 1 or length_other < MIN_LENGTH_OF_REPEATED_BASES:
        return None
    return base, length_other


def get_length_of_homopolymer(sequence: str, position: int, base: str) -> int:
    """Return the length of the homopolymer from which the base is deleted."""
    start = end = position
    while start > 0 and sequence[start - 1] == base:
        start -= 1
    while end < len(sequence) and sequence[end] == base:
        end += 1
    return end - start


def extract_mutations(other: str, sequence: str) -> dict[str, tuple[str, int]]:
    """
    Return {`other` with one of the differences: (base, length of the homopolymer from which the base is deleted)}.

    Mutations are represented by the resulting sequences, because the same mutation can be aligned to different positions
    (e.g. a deletion in a homopolymer). The sequences are aligned from both ends, so that the mutations do not depend on
    the strand of the allele.
    """
    mutations = {}
    for step in (1, -1):
        original, mutated = other[::step], sequence[::step]
        for tag, position, position_mutated in Levenshtein.editops(original, mutated):
            if tag == "delete":
                base = original[position]
                length = get_length_of_homopolymer(original, position, base)
                variant = original[:position] + original[position + 1 :]
            else:
                base, length = mutated[position_mutated], 0
                variant = original[:position] + base + original[position + (tag == "replace") :]
            mutations[variant[::step]] = (base, length)
    return mutations


def retain_supported_mutations(
    replacements: dict[str, str],
    counts: Counter,
    sequence_reference: str,
    loss_rates: dict[tuple[str, int], list[float]],
) -> dict[str, str]:
    """
    Exclude the sequences with a mutation that is too frequent to be an error.

    Reads of a minor allele can have different errors, so that each sequence is infrequent but they share a mutation.
    A sequence has the mutation when it is closer to `other` with the mutation than to `other`.
    The reads are counted regardless of whether their sequences are replaced, because the sequence of the minor allele
    without other errors can be frequent enough not to be replaced.
    The reads of another allele (e.g. the control allele when `other` has a 1-base deletion) are not counted, because
    their number does not indicate how frequently errors occur in the reads of `other`. Another allele is a sequence that
    is not replaced and is as frequent as the supported mutations, even if none of its reads have errors.
    """
    retained = set()
    for other in set(replacements.values()):
        min_count = counts[other] * MIN_RATIO_OF_SUPPORTED_MUTATIONS
        alleles = {sequence for sequence in counts if sequence not in replacements and counts[sequence] >= min_count}
        alleles |= set(replacements.values()) | {sequence_reference}
        max_errors = calc_max_errors(other)
        distances = {sequence: Levenshtein.distance(other, sequence) for sequence in counts if sequence != other}
        distances = {sequence: distance for sequence, distance in distances.items() if distance <= max_errors + 1}
        replaced = [sequence for sequence in distances if replacements.get(sequence) == other]
        mutations = {}
        for sequence in replaced:
            mutations |= extract_mutations(other, sequence)
        closer_to_alleles = {
            allele: {
                sequence
                for sequence, distance in distances.items()
                if Levenshtein.distance(allele, sequence, score_cutoff=distance - 1) < distance
            }
            for allele in alleles - {other}
        }

        for variant, (base, length) in mutations.items():
            supporting = {
                sequence
                for sequence, distance in distances.items()
                if Levenshtein.distance(variant, sequence, score_cutoff=distance - 1) < distance
            }
            # Sequences closer to another allele without the mutation are derived from it
            derived = set().union(
                *(closer for allele, closer in closer_to_alleles.items() if allele not in supporting)
            )
            count = sum(counts[sequence] for sequence in supporting - derived)
            # The reads without the mutation are also counted with other errors, so that both numbers are comparable
            num_others = counts[other] + sum(
                counts[sequence]
                for sequence, distance in distances.items()
                if sequence not in supporting | derived and distance <= max_errors
            )
            max_ratio = MIN_RATIO_OF_SUPPORTED_MUTATIONS
            is_in_homopolymer = length >= MIN_LENGTH_OF_HOMOPOLYMER
            if is_in_homopolymer:
                max_ratio = max(max_ratio, estimate_loss_rate(loss_rates, base, length))
            if count / num_others >= max_ratio and not (
                is_in_homopolymer and is_explained_by_errors(count, count + num_others, max_ratio)
            ):
                retained |= (supporting - derived).intersection(replaced)
    return {sequence: other for sequence, other in replacements.items() if sequence not in retained}


def calc_max_errors(sequence: str) -> int:
    """Return the maximum number of errors in a read. Long regions contain more errors."""
    return max(MAX_DISTANCE, int(len(sequence) * MAX_RATIO_OF_OTHER_ERRORS))


def count_nearest_reads(sequence: str, other: str, sequence_reference: str, counts: Counter) -> tuple[int, int]:
    """Count the reads closest to the sequence and those closest to the other, regardless of their other errors."""
    num_sequence = num_other = 0
    max_errors = calc_max_errors(other)
    for read, count in counts.items():
        distance = Levenshtein.distance(read, sequence, score_cutoff=max_errors)
        distance_other = Levenshtein.distance(read, other, score_cutoff=max_errors)
        nearest = min(distance, distance_other)
        if nearest > max_errors or Levenshtein.distance(read, sequence_reference, score_cutoff=nearest) < nearest:
            continue
        num_sequence += count * (distance < distance_other)
        num_other += count * (distance_other < distance)
    return num_sequence, num_other


def is_misread(
    sequence: str,
    other: str,
    counts: Counter,
    sequence_reference: str,
    loss_rates: dict[tuple[str, int], list[float]],
) -> bool:
    """
    Return True when the sequence is so infrequent that it can be derived from the other by errors.

    In long regions, only a small part of the reads have no other errors, and their numbers vary by chance. Therefore, the
    reads that have other errors are also counted.
    """
    if counts[sequence] < counts[other] * MAX_RATIO_OF_ERRORS:
        return True
    num_sequence, num_other = count_nearest_reads(sequence, other, sequence_reference, counts)
    if num_sequence < num_other * MAX_RATIO_OF_ERRORS:
        return True
    homopolymer = find_misread_homopolymer(sequence, other)
    if homopolymer is None:
        return False
    loss_rate = max(MAX_RATIO_OF_ERRORS, estimate_loss_rate(loss_rates, *homopolymer))
    return is_explained_by_errors(num_sequence, num_sequence + num_other, loss_rate)


def has_scattered_errors(sequence: str, other: str, distance: int, frequent_sequences: list[str]) -> bool:
    """
    Return True when the read has more errors than `MAX_DISTANCE` but no sign of another allele.

    Three or more consecutive mutated bases are hardly derived from errors. The read can be derived from any of the more
    frequent sequences (e.g. a minor allele) when they are as similar to the read as `other`.
    """
    if any(
        max(x.src_end - x.src_start, x.dest_end - x.dest_start) > MAX_DISTANCE
        for x in Levenshtein.opcodes(other, sequence)
        if x.tag != "equal"
    ):
        return False
    return all(
        Levenshtein.distance(sequence, frequent, score_cutoff=distance) > distance
        for frequent in frequent_sequences
        if frequent != other
    )


def find_replacements(
    counts: Counter, sequence_reference: str, loss_rates: dict[tuple[str, int], list[float]]
) -> dict[str, str]:
    """Return {infrequent sequence: similar and much more frequent sequence}."""
    ranked = sorted(counts, key=lambda sequence: (-counts[sequence], sequence))
    replacements = {}
    for sequence in ranked:
        if sequence == sequence_reference:
            continue
        distances = {}
        for other in ranked:
            if counts[sequence] >= counts[other] * MAX_RATIO_OF_LOST_BASES:
                break
            if other in replacements:
                continue
            max_errors = calc_max_errors(other)
            distance = Levenshtein.distance(sequence, other, score_cutoff=max_errors)
            if distance <= max_errors and is_misread(sequence, other, counts, sequence_reference, loss_rates):
                distances[other] = distance
        nearest = [other for other, distance in distances.items() if distance == min(distances.values())]
        if len(nearest) != 1:
            continue
        if distances[nearest[0]] > MAX_DISTANCE:
            min_count = max(counts[sequence] + 1, counts[nearest[0]] * MIN_RATIO_OF_SUPPORTED_MUTATIONS)
            frequent_sequences = [
                other for other in ranked if counts[other] >= min_count and other not in replacements
            ]
            if not has_scattered_errors(
                sequence, nearest[0], distances[nearest[0]], [*frequent_sequences, sequence_reference]
            ):
                continue
        replacements[sequence] = nearest[0]
    return retain_supported_mutations(replacements, counts, sequence_reference, loss_rates)


def correct_alignments(
    alignments: list[tuple[str, ...]], sequence_reference: str, loss_rates: dict[tuple[str, int], list[float]]
) -> list[tuple[str, ...]]:
    """Correct the MIDSV tags of the reads in a region."""
    counts_alignments: dict[str, Counter] = {}
    sequences = {}
    for tags, count in Counter(alignments).items():
        if any(is_n_tag(tag) or is_inversion_tag(tag) for tag in tags):
            continue
        sequences[tags] = convert_midsvs_to_sequence(tags)
        counts_alignments.setdefault(sequences[tags], Counter())[tags] = count

    counts = Counter({sequence: sum(count.values()) for sequence, count in counts_alignments.items()})
    replacements = find_replacements(counts, sequence_reference, loss_rates)

    # Reads with the same sequence share the most frequent alignment
    representatives = {s: max(count, key=lambda tags: (count[tags], tags)) for s, count in counts_alignments.items()}
    corrected = {tags: representatives[replacements.get(s, s)] for tags, s in sequences.items()}
    return [corrected.get(tags, tags) for tags in alignments]


def correct_errors_around_major_mutations(
    reads: list[dict],
    regions: list[tuple[int, int]],
    sequence_reference: str,
    loss_rates: dict[tuple[str, int], list[float]],
    loci_reverted: list[set[int]],
) -> list[dict]:
    """
    Correct the MIDSV tags around major mutations. The input reads are not modified.

    `loci_reverted` are the loci at which each read has the original base that must not be corrected.
    """
    if not regions:
        return reads

    # Only the tags in the regions are kept to save memory
    alignments = [[] for _ in regions]
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        for region, (start, end) in zip(alignments, regions):
            region.append(tuple(midsv_tags[start:end]))
    corrected = [
        correct_alignments(region, sequence_reference[start:end].upper(), loss_rates)
        for region, (start, end) in zip(alignments, regions)
    ]

    reads_corrected = []
    for read, loci, before, after in zip(reads, loci_reverted, zip(*alignments), zip(*corrected)):
        if loci:
            after = tuple(
                tags_before
                if any(start <= i < end and tags_before[i - start] != tags_after[i - start] for i in loci)
                else tags_after
                for (start, end), tags_before, tags_after in zip(regions, before, after)
            )
        if before != after:
            midsv_tags = read["MIDSV"].split(",")
            for (start, end), tags in zip(regions, after):
                midsv_tags[start:end] = tags
            read = read | {"MIDSV": ",".join(midsv_tags)}
        reads_corrected.append(read)
    return reads_corrected
