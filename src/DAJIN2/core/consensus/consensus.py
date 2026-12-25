from __future__ import annotations

from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

from DAJIN2.core.consensus.consensus_formatter import merge_duplicated_cons_others, merge_duplicated_cons_sequences
from DAJIN2.core.consensus.sv_annotator import annotate_insertions_within_deletion, annotate_sv_allele
from DAJIN2.utils import fileio
from DAJIN2.utils.allele_handler import to_allele_key
from DAJIN2.utils.config import ConsensusKey
from DAJIN2.utils.midsv_handler import call_sequence, is_inversion_tag, is_n_tag

###########################################################
# call position weight matrix (cons_pergentage)
###########################################################


def convert_to_percentage(
    midsv_tags: list[list[str]], mutation_loci: list[set[str]], sequence: str
) -> list[dict[str, float]]:
    """
    Convert sequences and mutations into percentages, annotating sequence errors as "SEQERROR".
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
        cons_percentage.append(dict(count_cs))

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


# Mutations are regarded as sequencing errors unless they are more frequent than this multiple of those in the control
MIN_RATIO_TO_CONTROL = 2


def adopt_most_common_combination(
    cons_percentage: list[dict[str, float]],
    midsv_tags: list[list[str]],
    mutation_loci: list[set[str]],
    control_percentages: list[float],
) -> list[dict[str, float]]:
    """
    Replace the tags with those of the most common reads when the consensus has no mutations but few reads support it.

    Reads with different sequencing errors at the substitutions can form a cluster. No tag is found in half of the reads,
    and the errors are regarded as the original bases, so that the cluster would be reported as an allele without the
    substitutions, although no reads have such a sequence. `mutation_loci` are the loci at which the sample has mutations.

    `control_percentages` are the percentages of the control reads with any mutations at each locus. Loci at which the
    control reads have mutations as often are not used, because most of the reads can have the same errors there.
    """
    consensus = [max(percentages, key=percentages.get) for percentages in cons_percentage]
    # Reads with different large mutations can be mixed in an allele with mutations. Their tags must not be combined
    if not all(tag.startswith("=") for tag in consensus):
        return cons_percentage

    def is_explained_by_control(i: int) -> bool:
        num_mutated = sum(tags[i][0] in "+-*" for tags in midsv_tags)
        return num_mutated / len(midsv_tags) * 100 <= control_percentages[i] * MIN_RATIO_TO_CONTROL

    loci = [
        i
        for i, mutations in enumerate(mutation_loci)
        if mutations
        and sum(tags[i] == consensus[i] for tags in midsv_tags) < len(midsv_tags) / 2
        and not is_explained_by_control(i)
    ]
    combinations = Counter(tuple(tags[i] for i in loci) for tags in midsv_tags)
    combinations = {tags: count for tags, count in combinations.items() if not any(is_n_tag(tag) for tag in tags)}
    if not loci or not combinations:
        return cons_percentage
    # When two combinations are equally common, the one with more mutations is used. Few reads support the original bases
    most_common = max(
        combinations, key=lambda tags: (combinations[tags], sum(not tag.startswith("=") for tag in tags), tags)
    )
    # A combination found only in one read can have its own errors
    if combinations[most_common] == 1:
        return cons_percentage
    adopted = {i: {tag: 100.0} for i, tag in zip(loci, most_common)}
    return [adopted.get(i, percentages) for i, percentages in enumerate(cons_percentage)]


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
    for (allele, label), group in groupby(clust_downsampled, key=lambda x: [x["ALLELE"], x["LABEL"]]):
        clust = list(group)
        allele_key = to_allele_key(allele)
        sequence = fasta_alleles[allele]

        path_consensus = Path(tempdir, sample_name, "consensus", allele_key, str(label))
        cons_mutation_loci = fileio.load_pickle(Path(path_consensus, "mutation_loci.pickle"))

        midsv_tags = [cs["MIDSV"].split(",") for cs in clust]
        cons_percentage = call_percentage(midsv_tags, cons_mutation_loci, sequence)
        path_mutation_loci = Path(tempdir, sample_name, "mutation_loci", allele_key, "mutation_loci.pickle")
        indels_control = fileio.load_pickle(Path(path_consensus, "normalized_control.pickle"))
        control_percentages = [sum(percentages) for percentages in zip(*(indels_control[mut] for mut in "+-*"))]
        cons_percentage = adopt_most_common_combination(
            cons_percentage, midsv_tags, fileio.load_pickle(path_mutation_loci), control_percentages
        )

        cons_midsv_tag = [max(cons, key=cons.get) for cons in cons_percentage]

        path_sv_midsv_tag = Path(tempdir, sample_name, "midsv", f"consensus_{allele_key}_midsv.jsonl")
        if path_sv_midsv_tag.exists():
            sv_midsv_tag = list(fileio.read_jsonl(path_sv_midsv_tag))
            cons_midsv_tag = annotate_sv_allele(cons_midsv_tag, sv_midsv_tag)
            if allele.startswith("deletion"):
                cons_midsv_tag = annotate_insertions_within_deletion(cons_midsv_tag, sv_midsv_tag)

        percent = clust[0]["PERCENT"]
        key = ConsensusKey(allele, label, percent)
        cons_percentages[key] = cons_percentage
        cons_sequences[key] = call_sequence(cons_percentage)
        cons_midsv_tags[key] = cons_midsv_tag

    # Merge duplicate consensus sequences and percentages
    cons_sequences, label_before_to_after = merge_duplicated_cons_sequences(cons_sequences)
    cons_percentages = merge_duplicated_cons_others(cons_percentages, cons_sequences, label_before_to_after)
    cons_midsv_tags = merge_duplicated_cons_others(cons_midsv_tags, cons_sequences, label_before_to_after)

    return cons_percentages, cons_sequences, cons_midsv_tags, label_before_to_after
