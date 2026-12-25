from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable
from itertools import groupby

##########################################################
# merge minor alleles
##########################################################


def group_scores_by_qname(score_of_each_alleles: list[dict]):
    sorted_scores = sorted(score_of_each_alleles, key=lambda score: score["QNAME"])
    return groupby(sorted_scores, key=lambda score: score["QNAME"])


def extract_best_alleles(scores_of_read: Iterable[dict]) -> list[str]:
    """Return all the alleles with the highest score. A read with two or more best alleles cannot be determined."""
    scores_of_read = list(scores_of_read)
    max_score = max(score["SCORE"] for score in scores_of_read)
    return [score["ALLELE"] for score in scores_of_read if score["SCORE"] == max_score]


def count_reads_of_best_alleles(score_of_each_alleles: list[dict]) -> dict[str, int]:
    """Count the reads assigned to each allele. Alleles that are the best only in undetermined reads are counted as 0."""
    counts = defaultdict(int)
    for _, group in group_scores_by_qname(score_of_each_alleles):
        best_alleles = extract_best_alleles(group)
        for allele in best_alleles:
            counts[allele] += int(len(best_alleles) == 1)
    # Follow the order of the input, so that the result does not depend on the read names
    return {
        allele: counts[allele]
        for allele in dict.fromkeys(s["ALLELE"] for s in score_of_each_alleles)
        if allele in counts
    }


def merge_minor_alleles(score_of_each_alleles: list[dict], threshold: int = 5) -> list[dict]:
    """
    Remove minor alleles from the least supported one, so that their reads are assigned to the next best allele.

    An allele is minor when it is the only best allele of fewer than `threshold` reads. Therefore, undetermined reads
    between an allele that exists in the sample and one that does not are assigned to the former.
    Reads aligned only to removed alleles are excluded entirely. They cannot be relabeled as another allele because
    their MIDSV describes the removed allele, whose length differs. The last remaining allele is kept even if it is minor.
    When the numbers of reads are the same, the control allele is kept, because no read supports the other alleles more.
    The other alleles are removed at the same time, so that the result does not depend on the order of the alleles.
    """
    while True:
        allele_counts = count_reads_of_best_alleles(score_of_each_alleles)
        minor_alleles = [allele for allele, count in allele_counts.items() if count < threshold]
        if not minor_alleles or len(allele_counts) == 1:
            return score_of_each_alleles
        # Control is removed last
        num_reads, is_control = min((allele_counts[allele], allele == "control") for allele in minor_alleles)
        removed_alleles = {
            allele
            for allele in minor_alleles
            if (allele_counts[allele], allele == "control") == (num_reads, is_control)
        }
        if removed_alleles == {score["ALLELE"] for score in score_of_each_alleles}:
            removed_alleles.remove(min(removed_alleles))
        score_of_each_alleles = [score for score in score_of_each_alleles if score["ALLELE"] not in removed_alleles]


def split_undetermined_reads(score_of_each_alleles: list[dict]) -> tuple[list[dict], dict[tuple[str, ...], int]]:
    """
    Separate the reads that match two or more alleles equally well. They are not evidence for any of the alleles.

    The number of these reads is also returned for each combination of the alleles.
    """
    undetermined_reads = set()
    counts = Counter()
    for qname, group in group_scores_by_qname(score_of_each_alleles):
        best_alleles = extract_best_alleles(group)
        if len(best_alleles) > 1:
            undetermined_reads.add(qname)
            counts[tuple(sorted(best_alleles))] += 1
    determined = [score for score in score_of_each_alleles if score["QNAME"] not in undetermined_reads]
    return determined, dict(counts.most_common())
