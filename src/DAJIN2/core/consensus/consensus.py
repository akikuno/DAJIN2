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


def correct_tag(tag: str, mut_loci: set[str], nucleotide: str) -> str:
    """Replace the mutation with the match when it is a sequencing error."""
    if tag[0] in {"+", "-", "*"} and tag[0] not in mut_loci:
        return f"={nucleotide.lower()}" if is_inversion_tag(tag) else f"={nucleotide.upper()}"
    return tag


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
            count_cs[correct_tag(cs, mut_loci, nucleotide)] += 1 / coverage * 100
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


def convert_to_strandless_mutation(tag: str) -> str:
    """Return the same string for the mutation and its reverse complement (e.g. `*CT` and `*GA`)."""
    bases = "".join(x[1:] for x in tag.split("|") if x[0] == "+") if tag[0] == "+" else tag[1:]
    bases = bases.upper()
    complement = bases.translate(str.maketrans("ACGT", "TGCA"))
    return tag[0] + min(bases, complement[::-1] if tag[0] == "+" else complement)


def select_observed_tags(
    observed: Counter, tied_tags: dict[int, list[str]], counts_allele: dict[int, Counter]
) -> dict[int, str]:
    """
    Select a combination of the tied tags that the same reads have.

    Args:
        observed: {tags of a read at the tied loci: number of reads}. Tags that are not tied are None.
        tied_tags: {locus: tags with the highest percentage}
        counts_allele: {locus: number of reads with each tag in all the clusters of the allele}
    """
    loci = list(tied_tags)
    selected = {}
    # No read may have one of the tied tags at every locus, so that the remaining loci are selected from the other reads
    while len(selected) < len(loci):
        counts = Counter()
        for tags, num_reads in observed.items():
            counts[tuple(None if i in selected else tag for i, tag in zip(loci, tags))] += num_reads

        def get_priority(item: tuple[tuple[str | None, ...], int]) -> tuple:
            tags, num_reads = item
            known = [(i, tag) for i, tag in zip(loci, tags) if tag is not None]
            mutations = sorted(convert_to_strandless_mutation(tag) for _, tag in known if tag[0] != "=")
            return (
                -len(known),
                -num_reads,
                -sum(counts_allele[i][tag] for i, tag in known),
                len(mutations),
                mutations,
                known,
            )

        tags, _ = min(counts.items(), key=get_priority)
        selected |= {i: tag for i, tag in zip(loci, tags) if tag is not None}
    return selected


def prioritize_common_tags(
    cons_percentages: list[list[dict[str, float]]],
    clusters: list[list[dict]],
    mutation_loci: list[list[set[str]]],
    sequence: str,
) -> None:
    """
    Move one of the tags with the same percentage to the first, because the first one is selected as the consensus.

    When the tags are tied at two or more loci, they are selected from the combinations found in the reads of the cluster.
    Otherwise, a sequence that no read has could be reported. The combinations supported by the same number of reads are
    selected by all the clusters of the allele, because a few reads with sequencing errors would be reported as another
    allele if the tag was selected regardless of the other clusters.
    """
    loci_by_cluster = [extract_tied_loci(cons_percentage) for cons_percentage in cons_percentages]
    counts_allele = {i: Counter() for loci in loci_by_cluster for i in loci}
    if not counts_allele:
        return
    for cluster in clusters:
        for read in cluster:
            midsv_tags = read["MIDSV"].split(",")
            for i, count in counts_allele.items():
                count[midsv_tags[i]] += 1

    for cons_percentage, cluster, mut_loci, loci in zip(cons_percentages, clusters, mutation_loci, loci_by_cluster):
        tied_tags = {}
        for i in loci:
            max_percentage = max(cons_percentage[i].values())
            tied_tags[i] = [tag for tag, percentage in cons_percentage[i].items() if percentage == max_percentage]
        observed = Counter()
        for read in cluster if loci else []:
            midsv_tags = read["MIDSV"].split(",")
            tags = [correct_tag(midsv_tags[i], mut_loci[i], sequence[i]) for i in loci]
            observed[tuple(tag if tag in tied_tags[i] else None for i, tag in zip(loci, tags))] += 1
        for i, tag in select_observed_tags(observed, tied_tags, counts_allele).items():
            cons_percentage[i] = {tag: cons_percentage[i][tag]} | cons_percentage[i]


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
        clusters = [list(group) for _, group in groupby(group_allele, key=lambda x: x["LABEL"])]
        mutation_loci_allele = []
        for clust in clusters:
            label = clust[0]["LABEL"]
            path_consensus = Path(tempdir, sample_name, "consensus", to_allele_key(allele), str(label))
            cons_mutation_loci = fileio.load_pickle(Path(path_consensus, "mutation_loci.pickle"))
            mutation_loci_allele.append(cons_mutation_loci)
            midsv_tags = [cs["MIDSV"].split(",") for cs in clust]
            key = ConsensusKey(allele, label, clust[0]["PERCENT"])
            cons_percentages_all[key] = call_percentage(midsv_tags, cons_mutation_loci, fasta_alleles[allele])
        prioritize_common_tags(
            [cons for key, cons in cons_percentages_all.items() if key.allele == allele],
            clusters,
            mutation_loci_allele,
            fasta_alleles[allele],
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
