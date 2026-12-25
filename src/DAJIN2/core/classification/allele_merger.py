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


def extract_minor_alleles(allele_counts: dict[str, int], threshold: int = 5) -> dict[str, int]:
    return {allele: value for allele, value in allele_counts.items() if value < threshold}


def extract_major_alleles(allele_counts: dict[str, int], threshold: int = 5) -> set[str]:
    return {allele for allele, value in allele_counts.items() if value >= threshold}


def split_major_minor_alleles(
    score_of_each_alleles: list[dict], minor_alleles: dict[str, int]
) -> tuple[list[dict], list[dict]]:
    score_on_minor_alleles = []
    score_on_major_alleles = []
    for _, group in group_scores_by_qname(score_of_each_alleles):
        group = list(group)
        allele_predicted = max(group, key=lambda x: x["SCORE"])["ALLELE"]
        if allele_predicted in minor_alleles:
            score_on_minor_alleles.extend(group)
        else:
            score_on_major_alleles.extend(group)

    return score_on_major_alleles, score_on_minor_alleles


def exclude_minor_allele_records(score_of_minor_alleles: list[dict]) -> list[dict]:
    """
    Exclude the records on minor alleles so that each read is assigned to its next best allele.

    Reads aligned only to minor alleles are excluded entirely. They cannot be relabeled as another allele
    because their MIDSV describes the minor allele, whose length differs.
    """
    return [score for score in score_of_minor_alleles if score["SCORE"] != float("-inf")]


def merge_minor_alleles(score_of_each_alleles: list[dict], threshold: int = 5) -> list[dict]:
    score_of_each_alleles = [score.copy() for score in score_of_each_alleles]

    all_allele_counts = count_allele_with_max_score(score_of_each_alleles)
    minor_allele_counts = extract_minor_alleles(all_allele_counts, threshold)

    score_of_alleles_merged, score_of_minor_alleles = split_major_minor_alleles(
        score_of_each_alleles, minor_allele_counts
    )

    new_major_allele = set()
    for minor_allele in sorted(minor_allele_counts, key=minor_allele_counts.get):
        if minor_allele in new_major_allele:
            continue
        for _, group in group_scores_by_qname(score_of_minor_alleles):
            group = list(group)
            allele_predicted = max(group, key=lambda x: x["SCORE"])["ALLELE"]
            if allele_predicted != minor_allele:
                continue
            for g in group:
                if g["ALLELE"] == minor_allele:
                    g["SCORE"] = float("-inf")

        allele_counts = count_allele_with_max_score(score_of_minor_alleles)
        new_major_allele |= extract_major_alleles(allele_counts, threshold)

    return score_of_alleles_merged + exclude_minor_allele_records(score_of_minor_alleles)
