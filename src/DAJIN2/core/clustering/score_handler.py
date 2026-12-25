from __future__ import annotations

from collections import Counter
from collections.abc import Iterator
from itertools import groupby, islice

from DAJIN2.core.clustering.kmer_generator import generate_mutation_kmers

MIN_PERCENT_IN_KNOCKIN = 20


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


def call_percent(counts: list[dict[str, int]]) -> list[dict[str, float]]:
    coverage = sum(counts[0].values())
    return [{k: round(v / coverage * 100, 3) for k, v in count.items()} for count in counts]


def subtract_percentage(
    percent_sample: list[dict[str, float]], percent_control: list[dict[str, float]], knockin_loci: set[int]
) -> list[dict[str, float]]:
    """Note: The subtraction operation with collections.Counter class removes elements from the result that have a value of 0 or negative."""
    return [
        dict(samp) if i in knockin_loci else dict(Counter(samp) - Counter(cont))
        for i, (samp, cont) in enumerate(zip(percent_sample, percent_control))
    ]


def discard_unreliable_mutations_in_knockin(
    percent_sample: list[dict[str, float]], knockin_loci: set[int]
) -> list[dict[str, float]]:
    """
    Discard mutations at knock-in loci that are too rare or too common to divide reads reliably.

    The control does not have the knock-in sequence, so that sequencing errors cannot be estimated from it.
    Errors, including the loss of a mutation that all the reads have, can exceed 10% of the reads at a locus.
    """
    percent_reliable = []
    for i, percents in enumerate(percent_sample):
        if i not in knockin_loci:
            percent_reliable.append(percents)
            continue
        percent_by_mutation = Counter()
        for kmer, percent in percents.items():
            percent_by_mutation[kmer.split(",")[1]] += percent
        percent_reliable.append(
            {
                kmer: percent
                for kmer, percent in percents.items()
                if MIN_PERCENT_IN_KNOCKIN <= percent_by_mutation[kmer.split(",")[1]] <= 100 - MIN_PERCENT_IN_KNOCKIN
            }
        )
    return percent_reliable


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
) -> list[dict[str, float]]:
    midsv_tags_sample = generate_mutation_kmers(path_sample, mutation_loci, compress_ins=True)
    midsv_tags_control = generate_mutation_kmers(path_control, mutation_loci, compress_ins=True)
    counts_sample = call_count(midsv_tags_sample)
    counts_control = call_count(midsv_tags_control)
    percent_sample = call_percent(counts_sample)
    percent_control = call_percent(counts_control)
    percent_sample = discard_unreliable_mutations_in_knockin(percent_sample, knockin_loci)
    percent_subtraction = subtract_percentage(percent_sample, percent_control, knockin_loci)
    percent_discarded = discard_common_error(percent_subtraction, 0.5)
    percent_discarded = discard_substitution_errors(percent_discarded, substitution_errors, knockin_loci)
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
            if cs_kmer in mut_score:
                score[i] = mut_score[cs_kmer]
        yield score
