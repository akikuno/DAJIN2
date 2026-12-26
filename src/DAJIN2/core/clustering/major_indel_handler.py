from __future__ import annotations

from collections import Counter
from collections.abc import Callable
from functools import cache, lru_cache
from itertools import groupby
from os.path import commonprefix

import numpy as np
from rapidfuzz.distance import Levenshtein
from rapidfuzz.process import cdist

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
MAX_BYTES_OF_CACHED_DISTANCES = 2**25
MIN_NUM_CACHED_SEQUENCES = 256
MIN_NUM_READS_OF_ALLELE = 3
MIN_RATIO_OF_ALLELE = 0.02  # Relative to the reads of the more frequent sequence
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


def extract_larger_mutations(sequence: str, other: str) -> list[str]:
    """
    Return the sequences with one more mutation in or next to the homopolymer of `other` that lost one base in `sequence`.

    They are the loss of two bases, that of a base and its adjacent base, and that of a base with a substitution at the end
    of the homopolymer or the adjacent base. Their reads do not indicate how many reads lost only one base.
    """
    end = len(commonprefix([sequence, other]))  # The base is regarded as lost from the end of the homopolymer
    start = end
    while start > 0 and sequence[start - 1] == other[end]:
        start -= 1
    # The homopolymer error model applies only from three bases.
    # For shorter runs, keep the original comparison with a two-base loss.
    if end - start + 1 < MIN_LENGTH_OF_HOMOPOLYMER:
        return [sequence[:start] + sequence[start + 1 :]]
    positions = {i for i in (start - 1, start, end - 1, end) if 0 <= i < len(sequence)}
    mutated = {sequence[:i] + base + sequence[i + 1 :] for i in positions for base in ("", *"ACGT")}
    return sorted(mutated - {sequence, other})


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
        sequences = [sequence for sequence in counts if sequence != other]
        distances = calc_distances(other, sequences, max_errors + 1)
        alleles |= set(extract_other_alleles(other, sequences, distances, counts)) - replacements.keys()
        sequences = [sequence for sequence, distance in zip(sequences, distances) if distance <= max_errors + 1]
        distances = distances[distances <= max_errors + 1]
        num_reads = np.array([counts[sequence] for sequence in sequences])
        is_replaced = np.array([replacements.get(sequence) == other for sequence in sequences])
        indexes = {sequence: i for i, sequence in enumerate(sequences)}
        mutations = {}
        for sequence, replaced in zip(sequences, is_replaced):
            if replaced:
                mutations |= extract_mutations(other, sequence)
        distances_to_alleles = [
            (indexes.get(allele), calc_distances(allele, sequences, max_errors + 1)) for allele in alleles - {other}
        ]

        for variant, (base, length) in mutations.items():
            distances_to_variant = calc_distances(variant, sequences, max_errors + 1)
            supporting = distances_to_variant < distances
            # Sequences closer to another allele without the mutation are derived from it
            derived = np.zeros(len(sequences), dtype=bool)
            is_of_allele = np.zeros(len(sequences), dtype=bool)
            for index, distances_to_allele in distances_to_alleles:
                if index is None or not supporting[index]:
                    derived |= distances_to_allele < distances
                if length:
                    is_of_allele |= distances_to_allele < distances_to_variant
            if length >= MIN_LENGTH_OF_REPEATED_BASES:
                # The reads of an allele with a larger mutation can be divided into many sequences by their other errors
                distances_to_larger = calc_min_distances(
                    extract_larger_mutations(variant, other), sequences, max_errors + 1
                )
                is_of_allele |= distances_to_larger < distances_to_variant
            supporting &= ~derived
            # The reads without the mutation are also counted with other errors, so that both numbers are comparable
            num_others = counts[other] + int(num_reads[~(supporting | derived) & (distances <= max_errors)].sum())
            max_ratio = loss_rate = MIN_RATIO_OF_SUPPORTED_MUTATIONS
            is_in_homopolymer = length >= MIN_LENGTH_OF_HOMOPOLYMER
            if is_in_homopolymer:
                # The minimum ratio is not a rate of errors, so that it is not used for the test
                loss_rate = max(MAX_RATIO_OF_ERRORS, estimate_loss_rate(loss_rates, base, length))
                max_ratio = max(max_ratio, loss_rate)
            # The reads of an allele with a larger deletion also support a 1-base deletion, but they do not indicate that
            # the reads with only the latter are of another allele
            for evaluated, evidence in ((supporting & is_of_allele, supporting), (supporting & ~is_of_allele,) * 2):
                count = int(num_reads[evidence].sum())
                if count / num_others >= max_ratio and not (
                    is_in_homopolymer and is_explained_by_errors(count, count + num_others, loss_rate)
                ):
                    retained |= {sequences[i] for i in np.flatnonzero(evaluated & is_replaced)}
    return {sequence: other for sequence, other in replacements.items() if sequence not in retained}


def calc_distances(sequence: str, sequences: list[str], max_distance: int) -> np.ndarray:
    """Return the distances to the sequences. Those longer than `max_distance` are `max_distance + 1`."""
    if not sequences:
        return np.zeros(0, dtype=np.int32)
    return cdist([sequence], sequences, scorer=Levenshtein.distance, score_cutoff=max_distance, dtype=np.int32)[0]


def calc_min_distances(queries: list[str], sequences: list[str], max_distance: int) -> np.ndarray:
    """Return the distances from each of the sequences to the nearest query."""
    if not sequences:
        return np.zeros(0, dtype=np.int32)
    return cdist(queries, sequences, scorer=Levenshtein.distance, score_cutoff=max_distance, dtype=np.int32).min(
        axis=0
    )


def extract_other_alleles(other: str, sequences: list[str], distances: np.ndarray, counts: Counter) -> list[str]:
    """Return the sequences too frequent to be derived from `other` by two or more errors (e.g. a 3-base deletion)."""
    min_count = max(MIN_NUM_READS_OF_ALLELE, counts[other] * MIN_RATIO_OF_ALLELE)
    return [
        sequence for sequence, distance in zip(sequences, distances) if distance > 1 and counts[sequence] >= min_count
    ]


def is_derived_by_single_error(
    sequence: str, other: str, counts: Counter, loss_rates: dict[tuple[str, int], list[float]]
) -> bool:
    """
    Return True when the number of the reads can be explained by the rate of the error.

    The sequences with the same number of reads are not derived from each other, so that the result does not depend on
    the order of the reads.
    """
    if counts[sequence] >= counts[other]:
        return False
    if Levenshtein.distance(sequence, other, score_cutoff=1) > 1:
        return False
    error_rate = MAX_RATIO_OF_ERRORS
    homopolymer = find_misread_homopolymer(sequence, other)
    if homopolymer is not None:
        error_rate = max(error_rate, estimate_loss_rate(loss_rates, *homopolymer))
    return is_explained_by_errors(counts[sequence], counts[sequence] + counts[other], error_rate)


def calc_max_errors(sequence: str) -> int:
    """Return the maximum number of errors in a read. Long regions contain more errors."""
    return max(MAX_DISTANCE, int(len(sequence) * MAX_RATIO_OF_OTHER_ERRORS))


def count_nearest_reads(
    distances: np.ndarray,
    distances_other: np.ndarray,
    distances_alleles: list[np.ndarray],
    num_reads: np.ndarray,
    other: str,
) -> tuple[int, int]:
    """
    Count the reads closest to the sequence and those closest to the other, regardless of their other errors.

    The reads closer to the other alleles are not counted.
    """
    nearest = np.minimum(distances, distances_other)
    is_evaluated = nearest <= calc_max_errors(other)
    for distances_allele in distances_alleles:
        is_evaluated &= distances_allele >= nearest
    num_sequence = int(num_reads[is_evaluated & (distances < distances_other)].sum())
    num_other = int(num_reads[is_evaluated & (distances_other < distances)].sum())
    return num_sequence, num_other


def is_misread(
    sequence: str,
    other: str,
    counts: Counter,
    alleles: list[str],
    get_distances: Callable[[str], np.ndarray],
    get_distances_to_larger: Callable[[str, str], np.ndarray],
    num_reads: np.ndarray,
    loss_rates: dict[tuple[str, int], list[float]],
) -> bool:
    """
    Return True when the sequence is so infrequent that it can be derived from the other by errors.

    In long regions, only a small part of the reads have no other errors, and their numbers vary by chance. Therefore, the
    reads that have other errors are also counted.
    """
    if counts[sequence] < counts[other] * MAX_RATIO_OF_ERRORS:
        return True
    homopolymer = find_misread_homopolymer(sequence, other)
    distances_alleles = [get_distances(allele) for allele in alleles]
    if homopolymer is not None:
        distances_alleles.append(get_distances_to_larger(sequence, other))
    num_sequence, num_other = count_nearest_reads(
        get_distances(sequence), get_distances(other), distances_alleles, num_reads, other
    )
    if num_sequence < num_other * MAX_RATIO_OF_ERRORS:
        return True
    if homopolymer is None:
        return False
    loss_rate = max(MAX_RATIO_OF_ERRORS, estimate_loss_rate(loss_rates, *homopolymer))
    return is_explained_by_errors(num_sequence, num_sequence + num_other, loss_rate)


def has_scattered_errors(sequence: str, other: str, distance: int, frequent_sequences: list[str]) -> bool:
    """
    Return True when the read has more errors than `MAX_DISTANCE` but no sign of another allele.

    Three or more consecutive mutated bases are hardly derived from errors. The sequences are aligned from both ends, so
    that the result does not depend on the strand of the allele. The read can be derived from any of the more
    frequent sequences (e.g. a minor allele) when they are as similar to the read as `other`.
    """
    if any(
        max(x.src_end - x.src_start, x.dest_end - x.dest_start) > MAX_DISTANCE
        for step in (1, -1)
        for x in Levenshtein.opcodes(other[::step], sequence[::step])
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
    num_reads = np.array([counts[sequence] for sequence in ranked])
    max_distance = max((calc_max_errors(sequence) for sequence in ranked), default=0)

    # The cached distances are limited to save memory
    max_num_cached = MAX_BYTES_OF_CACHED_DISTANCES // (np.dtype(np.int32).itemsize * max(1, len(ranked)))

    @lru_cache(maxsize=max(MIN_NUM_CACHED_SEQUENCES, max_num_cached))
    def get_distances(sequence: str) -> np.ndarray:
        return calc_distances(sequence, ranked, max_distance)

    def get_distances_to_larger(sequence: str, other: str) -> np.ndarray:
        return calc_min_distances(extract_larger_mutations(sequence, other), ranked, max_distance)

    @cache
    def get_other_alleles(other: str) -> list[str]:
        return extract_other_alleles(other, ranked, get_distances(other), counts)

    def get_alleles_to_exclude(sequence: str, other: str) -> list[str]:
        """
        Return the alleles whose reads must not be counted as those of the sequence or the other.

        An allele can be similar to the sequence (e.g. a 2-base deletion and the loss of one of the two bases). Its reads
        are not counted even so, because they do not indicate that the reads of the sequence are of another allele. This
        also applies to a sequence that can be derived from an allele other than the evaluated one by an error.
        When the evaluated sequence itself is too frequent to be derived from the other by errors, the sequences derived
        from it by an error are counted as its reads.
        """
        alleles = [allele for allele in get_other_alleles(other) if allele not in replacements]
        if sequence in alleles:
            alleles = [
                allele
                for allele in alleles
                if allele != sequence and not is_derived_by_single_error(allele, sequence, counts, loss_rates)
            ]
        return [*alleles, sequence_reference]

    replacements = {}
    # The sequences with the same number of reads are evaluated under the same conditions, so that the results do not depend
    # on the alphabetical order, which is reversed when the alleles are reverse complemented
    for _, sequences in groupby(ranked, key=lambda sequence: counts[sequence]):
        replacements_same_count = {}
        for sequence in sequences:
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
                if distance <= max_errors and is_misread(
                    sequence,
                    other,
                    counts,
                    get_alleles_to_exclude(sequence, other),
                    get_distances,
                    get_distances_to_larger,
                    num_reads,
                    loss_rates,
                ):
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
            replacements_same_count[sequence] = nearest[0]
        replacements |= replacements_same_count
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
