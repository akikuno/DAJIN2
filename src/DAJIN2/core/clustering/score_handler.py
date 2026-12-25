from __future__ import annotations

from collections import Counter
from collections.abc import Iterator
from itertools import groupby, islice

from scipy.stats import hypergeom

from DAJIN2.core.clustering.kmer_generator import UNREAD_KMER, generate_mutation_kmers

MIN_PERCENT_WITHOUT_CONTROL = 20
MIN_READS_WITHOUT_CONTROL = 5


def call_count(midsv_tags: Iterator[list[str]], num_reads: int = 1000) -> list[dict[str, int]]:
    """Count tags at each position. Reads are processed in chunks to avoid holding the tags of all reads."""
    midsv_tags = iter(midsv_tags)
    counts: list[Counter] = []
    while chunk := list(islice(midsv_tags, num_reads)):
        columns = zip(*chunk)
        if not counts:
            counts = [Counter(column) for column in columns]
        else:
            for count, column in zip(counts, columns):
                count.update(column)
    return [dict(count) for count in counts]


def call_coverage(count: dict[str, int]) -> int:
    """Return the number of reads that reach the locus. The others do not tell whether they have the mutation."""
    return sum(count.values()) - count.get(UNREAD_KMER, 0)


def call_percent(counts: list[dict[str, int]]) -> list[dict[str, float]]:
    return [
        {k: round(v / call_coverage(count) * 100, 3) for k, v in count.items() if k != UNREAD_KMER} for count in counts
    ]


def subtract_percentage(
    percent_sample: list[dict[str, float]], percent_control: list[dict[str, float]], knockin_loci: set[int]
) -> list[dict[str, float]]:
    """Note: The subtraction operation with collections.Counter class removes elements from the result that have a value of 0 or negative."""
    return [
        dict(samp) if i in knockin_loci else dict(Counter(samp) - Counter(cont))
        for i, (samp, cont) in enumerate(zip(percent_sample, percent_control))
    ]


def is_reliable_without_control(mutation: str, percent: float, is_homopolymer: bool) -> bool:
    """
    Determine whether a mutation can divide reads at a locus where sequencing errors cannot be estimated.

    Errors, including the loss of a mutation that all the reads have, can exceed 10% of the reads at a locus.
    They are even more frequent for insertions and deletions in homopolymers.
    """
    if is_homopolymer and mutation.startswith(("+", "-")):
        return False
    return MIN_PERCENT_WITHOUT_CONTROL <= percent <= 100 - MIN_PERCENT_WITHOUT_CONTROL


def is_more_frequent_than_control(
    count_sample: int, count_control: int, coverage_sample: int, coverage_control: int, threshold: float
) -> bool:
    """One-sided Fisher's exact test."""
    pvalue = hypergeom.sf(
        count_sample - 1, coverage_sample + coverage_control, count_sample + count_control, coverage_sample
    )
    return pvalue <= threshold


def calc_threshold(mutation_loci: list[set[str]], alpha: float = 0.05) -> float:
    return alpha / max(1, sum(1 for mutations in mutation_loci if mutations))


def extract_reliable_mutations(
    counts_sample: list[dict[str, int]],
    counts_control: list[dict[str, int]],
    mutation_loci: list[set[str]],
    loci_without_control: set[int],
    homopolymer_loci: set[int],
) -> list[set[str]]:
    """
    Extract mutations at each locus that can divide reads.

    Mutations must be more frequent than in the control beyond chance (one-sided Fisher's exact test).
    """
    threshold = calc_threshold(mutation_loci)

    def count_mutations(counts: dict[str, int]) -> Counter:
        mutation_counts = Counter()
        for kmer, count in counts.items():
            mutation_counts[kmer.split(",")[1]] += count
        return mutation_counts

    reliable_mutations = []
    for i, mutations in enumerate(mutation_loci):
        if not mutations:
            reliable_mutations.append(set())
            continue
        num_control = count_mutations(counts_control[i])
        coverage_sample = call_coverage(counts_sample[i])
        coverage_control = call_coverage(counts_control[i])
        reliable = set()
        for mutation, count in count_mutations(counts_sample[i]).items():
            if mutation.startswith(("=", "@", "N")):
                continue
            if i in loci_without_control:
                is_reliable = count >= MIN_READS_WITHOUT_CONTROL and is_reliable_without_control(
                    mutation, count / coverage_sample * 100, i in homopolymer_loci
                )
            else:
                is_reliable = is_more_frequent_than_control(
                    count, num_control[mutation], coverage_sample, coverage_control, threshold
                )
            if is_reliable:
                reliable.add(mutation)
        reliable_mutations.append(reliable)
    return reliable_mutations


def select_reliable_mutations(
    percents: list[dict[str, float]], reliable_mutations: list[set[str]]
) -> list[dict[str, float]]:
    return [
        {kmer: percent for kmer, percent in percent_by_kmer.items() if kmer.split(",")[1] in mutations}
        for percent_by_kmer, mutations in zip(percents, reliable_mutations)
    ]


def discard_errors_at_mutated_loci(
    percents: list[dict[str, float]],
    counts_sample: list[dict[str, int]],
    counts_control: list[dict[str, int]],
    mutation_loci: list[set[str]],
    loci_without_control: set[int],
) -> list[dict[str, float]]:
    """
    Discard mutations with the adjacent bases (k-mers) that are as frequent as those of the control.

    A sequencing error can be the same as a part of a true mutation (e.g. a 1-base deletion within a 5-base deletion).
    """
    threshold = calc_threshold(mutation_loci)
    percents_discarded = []
    for i, percent_by_kmer in enumerate(percents):
        if not percent_by_kmer or i in loci_without_control:
            percents_discarded.append(percent_by_kmer)
            continue
        count_sample, count_control = counts_sample[i], counts_control[i]
        coverages = call_coverage(count_sample), call_coverage(count_control)
        percents_discarded.append(
            {
                kmer: percent
                for kmer, percent in percent_by_kmer.items()
                if kmer not in count_control
                or is_more_frequent_than_control(count_sample[kmer], count_control[kmer], *coverages, threshold)
            }
        )
    return percents_discarded


def mask_unreliable_neighbors(kmer: str, i: int, mutation_scores: list[dict[str, float]]) -> str:
    """Replace the adjacent mutations that are not used as mutations at their own loci, such as sequencing errors."""
    tags = kmer.split(",")
    for j, tag in ((i - 1, tags[0]), (i + 1, tags[2])):
        if tag != "@" and all(key.split(",")[1] != tag for key in mutation_scores[j]):
            tags[j - i + 1] = "@"
    return ",".join(tags)


def merge_kmers_with_unreliable_neighbors(mutation_scores: list[dict[str, float]]) -> list[dict[str, float]]:
    merged_scores = []
    for i, scores in enumerate(mutation_scores):
        merged = Counter()
        for kmer, score in scores.items():
            merged[mask_unreliable_neighbors(kmer, i, mutation_scores)] += score
        merged_scores.append(dict(merged))
    return merged_scores


def discard_common_error(percent_subtraction: list[dict[str, float]], threshold: float = 0.5) -> list[dict]:
    return [{k: v for k, v in samp.items() if v > threshold} for samp in percent_subtraction]


def discard_substitution_errors(
    percent_discarded: list[dict[str, float]], substitution_errors: dict[int, set[str]], knockin_loci: set[int]
) -> list[dict[str, float]]:
    """Discard substitutions regarded as sequencing errors, which can be at the same loci as true mutations."""
    return [
        samp
        if i in knockin_loci or i not in substitution_errors
        else {k: v for k, v in samp.items() if k.split(",")[1] not in substitution_errors[i]}
        for i, samp in enumerate(percent_discarded)
    ]


def discard_matches_and_ns(percent_discarded: list[dict[str, float]]) -> list[dict[str, float]]:
    result = []
    for mutation_percent in percent_discarded:
        filtered_dict = {}
        for mutation, percent in mutation_percent.items():
            # Extract the center part of the mutation string
            mutation_center = mutation.split(",")[1]
            # Skip matches, which are described as '=', or as '@' when they are not candidates of mutations
            if mutation_center.startswith(("=", "@")):
                continue
            # Add to the filtered dictionary if it passed the conditions
            filtered_dict[mutation] = percent
        result.append(filtered_dict)

    return result


###############################################################################
# Handling insertions
###############################################################################


def group_consecutive_insertions(mutation_loci: dict[str, set[int]]) -> list[tuple[int]]:
    index = sorted(i for i, m in enumerate(mutation_loci) if "+" in m)
    index_grouped = []
    for _, group in groupby(enumerate(index), lambda i_x: i_x[0] - i_x[1]):
        items = [value for _, value in group]
        index_grouped.append(tuple(items))
    return index_grouped


def find_max_insertion_score_in_group(percent_discarded: list[dict[str, float]], index_group: tuple[int]) -> float:
    max_score = 0
    for i in index_group:
        for key, val in percent_discarded[i].items():
            if key.split(",")[1].startswith("+"):
                max_score = max(max_score, val)
    return max_score


def update_insertion_scores_in_group_to_max(
    percent_discarded: list[dict[str, float]], index_group: tuple[int], max_score: float
) -> list[dict[str, float]]:
    for i in index_group:
        for key in percent_discarded[i]:
            if key.split(",")[1].startswith("+"):
                percent_discarded[i][key] = max_score
    return percent_discarded


def update_insertion_score(
    percent_discarded: list[dict[str, float]], mutation_loci: dict[str, set[int]]
) -> list[dict[str, float]]:
    """Update the insertion scores in the percent_discarded list based on the max score in each group of consecutive insertions.

    This function groups consecutive insertion indices and updates the scores of insertions within those groups to the maximum score found in each group.

    Args:
        percent_discarded (list[dict[str, float]]): A list of dictionaries. Each dictionary contains the scores of mutations at a particular locus, represented as a percentage.
        mutation_loci (dict[str, set[int]]): A dictionary mapping mutation types to sets of indices where those mutations occur.

    Returns:
        list[dict[str, float]]: The updated list of dictionaries containing the new insertion scores.

    """
    index_grouped = group_consecutive_insertions(mutation_loci)
    for index_insertion in index_grouped:
        max_score = find_max_insertion_score_in_group(percent_discarded, index_insertion)
        percent_discarded = update_insertion_scores_in_group_to_max(percent_discarded, index_insertion, max_score)
    return percent_discarded


###############################################################################
# make_score
###############################################################################


def make_score(
    path_sample,
    path_control,
    mutation_loci: list[set[int]],
    knockin_loci: set[int],
    substitution_errors: dict[int, set[str]],
    loci_without_control: set[int] = frozenset(),
    homopolymer_loci: set[int] = frozenset(),
) -> list[dict[str, float]]:
    """
    Calculate the scores of mutations, which are their excess (%) over the control.

    Sequencing errors cannot be estimated from the control at `loci_without_control`, including knock-in loci.
    """
    midsv_tags_sample = generate_mutation_kmers(path_sample, mutation_loci, compress_ins=True)
    midsv_tags_control = generate_mutation_kmers(path_control, mutation_loci, compress_ins=True)
    counts_sample = call_count(midsv_tags_sample)
    counts_control = call_count(midsv_tags_control)
    percent_sample = call_percent(counts_sample)
    percent_control = call_percent(counts_control)
    reliable_mutations = extract_reliable_mutations(
        counts_sample, counts_control, mutation_loci, knockin_loci | loci_without_control, homopolymer_loci
    )
    percent_sample = select_reliable_mutations(percent_sample, reliable_mutations)
    percent_sample = discard_errors_at_mutated_loci(
        percent_sample, counts_sample, counts_control, mutation_loci, knockin_loci | loci_without_control
    )
    percent_subtraction = subtract_percentage(percent_sample, percent_control, knockin_loci)
    percent_discarded = discard_common_error(percent_subtraction, 0.5)
    percent_discarded = discard_substitution_errors(percent_discarded, substitution_errors, knockin_loci)
    percent_discarded = merge_kmers_with_unreliable_neighbors(percent_discarded)
    percent_discarded = update_insertion_score(percent_discarded, mutation_loci)
    mutation_score = discard_matches_and_ns(percent_discarded)
    return mutation_score


###############################################################################
# annotate_score
###############################################################################


def annotate_score(path_sample, mutation_score, mutation_loci, is_control=False) -> Iterator[list[float]]:
    for midsv_kmer in generate_mutation_kmers(path_sample, mutation_loci):
        score = [0 for _ in range(len(midsv_kmer))]
        for i, (cs_kmer, mut_score) in enumerate(zip(midsv_kmer, mutation_score)):
            if mut_score == {}:
                continue
            # Mutation sites are not considered in controls because they should be sample-specific.
            if is_control and cs_kmer.split(",")[1][0] in mutation_loci[i]:
                continue
            if cs_kmer in ("@,@,@", UNREAD_KMER):
                continue
            cs_kmer = mask_unreliable_neighbors(cs_kmer, i, mutation_score)
            if cs_kmer in mut_score:
                score[i] = mut_score[cs_kmer]
        yield score
