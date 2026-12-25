from __future__ import annotations

from collections import defaultdict
from itertools import groupby

##########################################################
# merge minor alleles
##########################################################


def group_scores_by_qname(score_of_each_alleles: list[dict]):
    sorted_scores = sorted(score_of_each_alleles, key=lambda score: score["QNAME"])
    return groupby(sorted_scores, key=lambda score: score["QNAME"])


def count_allele_with_max_score(score_of_each_alleles: list[dict]) -> dict[str, int]:
    allele_counts = defaultdict(int)
    for _, group in group_scores_by_qname(score_of_each_alleles):
        allele_predicted = max(group, key=lambda x: x["SCORE"])["ALLELE"]
        allele_counts[allele_predicted] += 1

    return dict(allele_counts)


def merge_minor_alleles(score_of_each_alleles: list[dict], threshold: int = 5) -> list[dict]:
    """
    Remove minor alleles one by one, so that their reads are assigned to the next best allele.

    An allele is minor when it is the best allele of fewer than `threshold` reads. Reads aligned only to removed
    alleles are excluded entirely. They cannot be relabeled as another allele because their MIDSV describes the
    removed allele, whose length differs. The last remaining allele is kept even if it is minor.
    """
    while True:
        allele_counts = count_allele_with_max_score(score_of_each_alleles)
        minor_alleles = [allele for allele, count in allele_counts.items() if count < threshold]
        if not minor_alleles or len(allele_counts) == 1:
            return score_of_each_alleles
        removed_allele = min(minor_alleles, key=lambda allele: allele_counts[allele])
        score_of_each_alleles = [score for score in score_of_each_alleles if score["ALLELE"] != removed_allele]
