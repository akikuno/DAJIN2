from __future__ import annotations

from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

from DAJIN2.core.consensus.consensus_formatter import merge_duplicated_cons_others, merge_duplicated_cons_sequences
from DAJIN2.core.consensus.sv_annotator import annotate_insertions_within_deletion, annotate_sv_allele
from DAJIN2.utils import fileio
from DAJIN2.utils.allele_handler import to_allele_key
from DAJIN2.utils.config import ConsensusKey
from DAJIN2.utils.midsv_handler import call_sequence, is_inversion_tag

###########################################################
# call position weight matrix (cons_pergentage)
###########################################################


def convert_to_percentage(
    midsv_tags: list[list[str]], mutation_loci: list[set[str]], sequence: str
) -> list[dict[str, float]]:
    """
    Convert sequences and mutations into percentages, annotating sequence errors as "SEQERROR".

    The tags are sorted, with the match first, so that their order does not depend on that of the reads.
    """
    # Transpose the midsv_tags to facilitate per-position processing
    midsv_tags_transposed = [list(cs) for cs in zip(*midsv_tags)]
    coverage = len(midsv_tags_transposed[0])

    cons_percentage = []
    for cs_transposed, mut_loci, nucleotide in zip(midsv_tags_transposed, mutation_loci, sequence):
        count_cs = defaultdict(float)
        for cs in cs_transposed:
            operator = cs[0]
            if operator in {"+", "-", "*"}:
                if operator not in mut_loci:
                    cs = f"={nucleotide.lower()}" if is_inversion_tag(cs) else f"={nucleotide.upper()}"
            count_cs[cs] += 1 / coverage * 100
        cons_percentage.append(dict(sorted(count_cs.items(), key=lambda item: (item[0][0] != "=", item[0]))))

    return cons_percentage


def remove_all_n(cons_percentage: list[dict[str, float]]) -> list[dict[str, float]]:
    """Remove '=N' tags unless a position contains only unknown-base calls."""
    for c in cons_percentage:
        if len(c) == 1 and any(key in c for key in {"=N", "=n"}):
            continue
        for key in {"=N", "=n"}:
            c.pop(key, None)

    return cons_percentage


def adjust_to_100_percent(cons_percentage: list[dict[str, float]]) -> list[dict[str, float]]:
    adjusted_percentages = []

    for percentage_dict in cons_percentage:
        total = sum(percentage_dict.values())
        scaling_factor = 100 / total

        adjusted_dict = {key: value * scaling_factor for key, value in percentage_dict.items()}
        adjusted_percentages.append(adjusted_dict)

    return adjusted_percentages


def call_percentage(
    midsv_tags: list[list[str]], mutation_loci: list[set[str]], sequence: str
) -> list[dict[str, float]]:
    """Call position weight matrix in different loci. Non-different loci are annotated as "Match"."""
    cons_percentage = convert_to_percentage(midsv_tags, mutation_loci, sequence)
    cons_percentage = remove_all_n(cons_percentage)
    return adjust_to_100_percent(cons_percentage)


def extract_tied_loci(cons_percentage: list[dict[str, float]]) -> list[int]:
    """Return the loci at which two or more tags have the highest percentage."""
    return [
        i
        for i, percentages in enumerate(cons_percentage)
        if len(percentages) > 1 and list(percentages.values()).count(max(percentages.values())) > 1
    ]


def prioritize_common_tags(cons_percentages: list[list[dict[str, float]]], clust_allele: list[dict]) -> None:
    """
    Move the tag shared by more reads of all the clusters of the allele to the first when the tags have the same percentage.

    The first one of the tags with the same percentage is selected as the consensus. A few reads with sequencing errors
    would be reported as another allele if the tag was selected regardless of the other clusters.
    """
    loci = {i for cons_percentage in cons_percentages for i in extract_tied_loci(cons_percentage)}
    if not loci:
        return
    counts = {i: Counter() for i in loci}
    for read in clust_allele:
        midsv_tags = read["MIDSV"].split(",")
        for i, count in counts.items():
            count[midsv_tags[i]] += 1
    for cons_percentage in cons_percentages:
        for i in extract_tied_loci(cons_percentage):
            tags = sorted(cons_percentage[i], key=lambda tag: -counts[i][tag])  # Stable sort
            cons_percentage[i] = {tag: cons_percentage[i][tag] for tag in tags}


###########################################################
# main
###########################################################


def call_consensus(
    tempdir: Path, sample_name: str, fasta_alleles: dict[str, str], clust_downsampled: list[dict]
) -> tuple[dict[list], dict[str], dict[str]]:
    cons_percentages = {}
    cons_sequences = {}
    cons_midsv_tags = {}

    clust_downsampled.sort(key=lambda x: [x["ALLELE"], x["LABEL"]])
    cons_percentages_all = {}
    for allele, group_allele in groupby(clust_downsampled, key=lambda x: x["ALLELE"]):
        clust_allele = list(group_allele)
        for label, group in groupby(clust_allele, key=lambda x: x["LABEL"]):
            clust = list(group)
            path_consensus = Path(tempdir, sample_name, "consensus", to_allele_key(allele), str(label))
            cons_mutation_loci = fileio.load_pickle(Path(path_consensus, "mutation_loci.pickle"))
            midsv_tags = [cs["MIDSV"].split(",") for cs in clust]
            key = ConsensusKey(allele, label, clust[0]["PERCENT"])
            cons_percentages_all[key] = call_percentage(midsv_tags, cons_mutation_loci, fasta_alleles[allele])
        prioritize_common_tags(
            [cons for key, cons in cons_percentages_all.items() if key.allele == allele], clust_allele
        )

    for key, cons_percentage in cons_percentages_all.items():
        allele = key.allele
        allele_key = to_allele_key(allele)
        cons_midsv_tag = [max(cons, key=cons.get) for cons in cons_percentage]

        path_sv_midsv_tag = Path(tempdir, sample_name, "midsv", f"consensus_{allele_key}_midsv.jsonl")
        if path_sv_midsv_tag.exists():
            sv_midsv_tag = list(fileio.read_jsonl(path_sv_midsv_tag))
            cons_midsv_tag = annotate_sv_allele(cons_midsv_tag, sv_midsv_tag)
            if allele.startswith("deletion"):
                cons_midsv_tag = annotate_insertions_within_deletion(cons_midsv_tag, sv_midsv_tag)

        cons_percentages[key] = cons_percentage
        cons_sequences[key] = call_sequence(cons_percentage)
        cons_midsv_tags[key] = cons_midsv_tag

    # Merge duplicate consensus sequences and percentages
    cons_sequences, label_before_to_after = merge_duplicated_cons_sequences(cons_sequences)
    cons_percentages = merge_duplicated_cons_others(cons_percentages, cons_sequences, label_before_to_after)
    cons_midsv_tags = merge_duplicated_cons_others(cons_midsv_tags, cons_sequences, label_before_to_after)

    return cons_percentages, cons_sequences, cons_midsv_tags, label_before_to_after
