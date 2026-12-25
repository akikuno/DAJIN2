from __future__ import annotations

from itertools import groupby
from pathlib import Path

from DAJIN2.core.classification.allele_merger import merge_minor_alleles, split_undetermined_reads
from DAJIN2.utils import fileio
from DAJIN2.utils.allele_handler import to_allele_key


def calc_match(midsv_tags: str) -> int:
    """
    Calculate how well an allele explains a whole read: matched bases minus deleted bases.

    For a given read, this ranks alleles in the same order as the negative edit cost
        -(substitutions + insertions + inverted bases + unaligned read bases + deletions),
    because every read base is either matched or one of the first four, and the read length is constant.

    Counting only the mismatches is not sufficient. Read bases that are not aligned to the allele are
    absent from the MIDSV tags, so shorter alleles would be favored simply for having fewer bases to compare.
    Unknown bases ("=N") are not evidence for the allele and are not counted as matches.

    Split alignments can place the same read bases on two reference positions, but `midsv` (>= 0.14.0) uses each
    read base only once, so a duplicated base is not counted as two matches.
    """
    num_matches = sum(midsv_tags.count(f"={base}") for base in "ACGT")
    num_deletions = midsv_tags.count("-")
    return num_matches - num_deletions


def get_path_midsv(TEMPDIR: Path, SAMPLE_NAME: str, allele: str) -> Path:
    return Path(TEMPDIR, SAMPLE_NAME, "midsv", to_allele_key(allele), f"{SAMPLE_NAME}_midsv.jsonl")


def score_allele(path_midsv: Path, allele: str) -> list[dict]:
    """Score each read. MIDSV is not included because holding it for all reads and alleles requires much memory."""
    return [
        {
            "QNAME": dict_midsv["QNAME"],
            "SCORE": calc_match(dict_midsv["MIDSV"]),
            "ALLELE": allele,
        }
        for dict_midsv in fileio.read_jsonl(path_midsv)
    ]


def extract_alleles_with_max_score(score_of_each_alleles: list[dict]) -> list[dict]:
    alleles_with_max_score = []
    score_of_each_alleles.sort(key=lambda x: x["QNAME"])
    for _, group in groupby(score_of_each_alleles, key=lambda x: x["QNAME"]):
        max_read = max(group, key=lambda x: x["SCORE"])
        del max_read["SCORE"]
        alleles_with_max_score.append(max_read)

    return alleles_with_max_score


def load_midsv_of_assigned_alleles(TEMPDIR: Path, SAMPLE_NAME: str, alleles_with_max_score: list[dict]) -> list[dict]:
    """Load the MIDSV of each read on the allele to which it is assigned."""
    allele_by_qname = {record["QNAME"]: record["ALLELE"] for record in alleles_with_max_score}
    midsv_by_qname = {}
    for allele in dict.fromkeys(allele_by_qname.values()):
        for dict_midsv in fileio.read_jsonl(get_path_midsv(TEMPDIR, SAMPLE_NAME, allele)):
            qname = dict_midsv["QNAME"]
            if allele_by_qname.get(qname) == allele:
                midsv_by_qname[qname] = dict_midsv | {"ALLELE": allele}
    return [midsv_by_qname[qname] for qname in allele_by_qname]


##########################################################
# main
##########################################################


def classify_alleles(
    TEMPDIR: Path, FASTA_ALLELES: dict, SAMPLE_NAME: str, no_filter: bool = False
) -> tuple[list[dict], dict[tuple[str, ...], int]]:
    """Return the reads with their alleles, and the number of undetermined reads for each combination of alleles."""
    score_of_each_alleles = []
    for allele in FASTA_ALLELES:
        score_of_each_alleles.extend(score_allele(get_path_midsv(TEMPDIR, SAMPLE_NAME, allele), allele))

    if no_filter:
        # Skip filtering when --no-filter is used
        score_of_each_alleles_merged = score_of_each_alleles
    else:
        # Apply existing filtering logic
        score_of_each_alleles_merged = merge_minor_alleles(score_of_each_alleles, threshold=5)

    score_of_each_alleles_merged, counts_undetermined = split_undetermined_reads(score_of_each_alleles_merged)

    if not score_of_each_alleles_merged:
        raise ValueError(
            f"No read of {SAMPLE_NAME} can be assigned to an allele, because all of them match two or more alleles "
            "equally well. Please confirm that the reads include the loci where the alleles differ."
        )

    alleles_with_max_score = extract_alleles_with_max_score(score_of_each_alleles_merged)
    classif_sample = load_midsv_of_assigned_alleles(TEMPDIR, SAMPLE_NAME, alleles_with_max_score)
    return classif_sample, counts_undetermined
