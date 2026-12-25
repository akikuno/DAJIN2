from __future__ import annotations

from itertools import groupby
from pathlib import Path

from DAJIN2.core.classification.allele_merger import merge_minor_alleles
from DAJIN2.utils import fileio
from DAJIN2.utils.allele_handler import to_allele_key


def calc_match(midsv_tags: str, duplicated_length: int = 0) -> int:
    """
    Calculate how well an allele explains a whole read: matched bases minus deleted bases.

    For a given read, this ranks alleles in the same order as the negative edit cost
        -(substitutions + insertions + inverted bases + unaligned read bases + deletions),
    because every read base is either matched or one of the first four, and the read length is constant.

    Counting only the mismatches is not sufficient. Read bases that are not aligned to the allele are
    absent from the MIDSV tags, so shorter alleles would be favored simply for having fewer bases to compare.
    Unknown bases ("=N") are not evidence for the allele and are not counted as matches.

    Split alignments can place the same read bases on two reference positions. Only one of them is a match and
    the other is a deletion, so each duplicated base is subtracted twice.
    """
    num_matches = sum(midsv_tags.count(f"={base}") for base in "ACGT")
    num_deletions = midsv_tags.count("-")
    return num_matches - num_deletions - 2 * duplicated_length


def score_allele(path_midsv: Path, allele: str) -> list[dict]:
    midsv_sample = fileio.read_jsonl(path_midsv)
    scored_alleles = []
    for dict_midsv in midsv_sample:
        score = calc_match(dict_midsv["MIDSV"], dict_midsv.get("DUPLICATED_LENGTH", 0))
        dict_midsv.update({"SCORE": score, "ALLELE": allele})
        scored_alleles.append(dict_midsv)

    return scored_alleles


def extract_alleles_with_max_score(score_of_each_alleles: list[dict]) -> list[dict]:
    alleles_with_max_score = []
    score_of_each_alleles.sort(key=lambda x: x["QNAME"])
    for _, group in groupby(score_of_each_alleles, key=lambda x: x["QNAME"]):
        max_read = max(group, key=lambda x: x["SCORE"])
        del max_read["SCORE"]
        alleles_with_max_score.append(max_read)

    return alleles_with_max_score


##########################################################
# main
##########################################################


def classify_alleles(TEMPDIR: Path, FASTA_ALLELES: dict, SAMPLE_NAME: str, no_filter: bool = False) -> list[dict]:
    score_of_each_alleles = []
    for allele in FASTA_ALLELES:
        path_midsv = Path(TEMPDIR, SAMPLE_NAME, "midsv", to_allele_key(allele), f"{SAMPLE_NAME}_midsv.jsonl")
        score_of_each_alleles.extend(score_allele(path_midsv, allele))

    if no_filter:
        # Skip filtering when --no-filter is used
        score_of_each_alleles_merged = score_of_each_alleles
    else:
        # Apply existing filtering logic
        score_of_each_alleles_merged = merge_minor_alleles(score_of_each_alleles, threshold=5)

    return extract_alleles_with_max_score(score_of_each_alleles_merged)
