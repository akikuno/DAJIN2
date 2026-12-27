from __future__ import annotations

from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

from DAJIN2.core.consensus.consensus_formatter import merge_duplicated_cons_others, merge_duplicated_cons_sequences
from DAJIN2.core.consensus.linked_variants import ClusterTags, restore_shared_insertions, select_linked_calls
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
    midsv_tags: list[list[str]] | ClusterTags, mutation_loci: list[set[str]], sequence: str
) -> list[dict[str, float]]:
    """
    Convert sequences and mutations into percentages, annotating sequence errors as "SEQERROR".

    The tags are sorted, with the match first, so that their order does not depend on that of the reads.
    """
    # Keep only the per-position totals. Preserve read order and addition order
    # because rounding differences can change which tags are tied.
    increment = 1 / len(midsv_tags) * 100
    counts = [defaultdict(float) for _ in range(min(len(sequence), len(mutation_loci)))]
    for row in midsv_tags:
        if len(row) < len(counts):
            del counts[len(row) :]  # As with zip, stop at the shortest read.
        for count, tag, loci, base in zip(counts, row, mutation_loci, sequence):
            count[correct_tag(tag, loci, base)] += increment
    return [dict(sorted(count.items(), key=lambda item: (item[0][0] != "=", item[0]))) for count in counts]


def remove_all_n(cons_percentage: list[dict[str, float]]) -> list[dict[str, float]]:
    """Remove '=N' tags unless a position contains only unknown-base calls."""
    for c in cons_percentage:
        if not c.keys() - {"=N", "=n"}:
            c.clear()
            c["=N"] = 100.0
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
    midsv_tags: list[list[str]] | ClusterTags, mutation_loci: list[set[str]], sequence: str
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


def reverse_complement_tag(tag: str) -> str:
    """Return the tag on the opposite strand (e.g. `*CA` to `*GT`). The order of inserted bases is also reversed."""
    *inserted, last = tag.translate(str.maketrans("ACGTacgt", "TGCAtgca")).split("|")
    return "|".join([*inserted[::-1], last])


def is_forward(sequence: str) -> bool:
    """Return the same strand of the allele regardless of which strand is given."""
    sequence = sequence.upper()
    return sequence <= sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def count_conflicts(
    tags: tuple[str | None, ...], reads: list[tuple], selected: dict[int, str], loci: list[int]
) -> int:
    """
    Count the loci at which most of the reads with the combination have a tag different from the consensus.

    This is a fallback when no read supports the full consensus at the variable loci.
    """
    conflicts = Counter()
    num_all = 0
    for observed, mismatches, num_reads in reads:
        if any(tag is not None and tag != x for tag, x in zip(tags, observed)):
            continue
        num_all += num_reads
        for i in mismatches:
            conflicts[i] += num_reads
        for i, tag in zip(loci, observed):
            if i in selected and tag is not None and tag != selected[i]:
                conflicts[i] += num_reads
    return sum(count * 2 > num_all for count in conflicts.values())


def select_observed_tags(
    observed: Counter, tied_tags: dict[int, list[str]], counts_allele: dict[int, Counter], sequence: str
) -> dict[int, str]:
    """
    Select a combination of the tied tags that the same reads have.

    Args:
        observed: {(tags of a read at the tied loci, loci at which the read differs from the consensus): number of reads}.
            Tags that are not tied are None. The latter loci are those that are not tied.
        tied_tags: {locus: tags with the highest percentage}
        counts_allele: {locus: number of reads with each tag in all the clusters of the allele}
        sequence: the sequence of the allele
    """
    loci = list(tied_tags)
    reads = [(tags, mismatches, num_reads) for (tags, mismatches), num_reads in observed.items()]
    is_forward_strand = is_forward(sequence)

    def get_priority(tags: tuple[str | None, ...], num_reads: int, num_conflicts: int) -> tuple:
        known = [(i, tag) for i, tag in zip(loci, tags) if tag is not None]
        mutations = sorted(convert_to_strandless_mutation(tag) for _, tag in known if tag[0] != "=")
        return (
            -len(known),
            num_conflicts,
            -sum(counts_allele[i][tag] for i, tag in known),
            -num_reads,
            len(mutations),
            mutations,
            known if is_forward_strand else [(-i, reverse_complement_tag(tag)) for i, tag in known[::-1]],
        )

    selected = {}
    # No read may have one of the tied tags at every locus, so that the remaining loci are selected from the other reads
    while len(selected) < len(loci):
        counts = Counter()
        for tags, _, num_reads in reads:
            counts[tuple(None if i in selected else tag for i, tag in zip(loci, tags))] += num_reads
        priorities = {
            tags: get_priority(tags, num_reads, count_conflicts(tags, reads, selected, loci))
            for tags, num_reads in counts.items()
        }
        tags = min(priorities, key=priorities.get)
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
    Otherwise, a sequence that no read has could be reported. For the same reason, combinations whose reads agree with the
    consensus at the other loci are preferred. The combination more common in all the clusters of the allele
    is selected, because a few reads with sequencing errors would be reported as another allele if the tag was selected
    regardless of the other clusters.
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
        if not tied_tags:
            continue
        consensus = {
            i: max(percentages, key=percentages.get)
            for i, percentages in enumerate(cons_percentage)
            if len(percentages) > 1 and i not in tied_tags
        }
        observed = Counter()
        supported = set()
        for read in cluster:
            midsv_tags = read["MIDSV"].split(",")
            tags = [correct_tag(midsv_tags[i], mut_loci[i], sequence[i]) for i in loci]
            mismatches = tuple(
                i
                for i, tag in consensus.items()
                if midsv_tags[i] not in {"=N", "=n"} and correct_tag(midsv_tags[i], mut_loci[i], sequence[i]) != tag
            )
            candidate = tuple(tag if tag in tied_tags[i] else None for i, tag in zip(loci, tags))
            observed[(candidate, mismatches)] += 1
            if None not in candidate and not mismatches and all(midsv_tags[i] not in {"=N", "=n"} for i in consensus):
                supported.add(candidate)
        # Separate majorities at the untied loci can disagree with every read carrying a given candidate.
        # If possible, restrict the choice to combinations seen together with all those majorities.
        if supported:
            observed = Counter({key: n for key, n in observed.items() if key[0] in supported})
        for i, tag in select_observed_tags(observed, tied_tags, counts_allele, sequence).items():
            cons_percentage[i] = {tag: cons_percentage[i][tag]} | cons_percentage[i]


###########################################################
# main
###########################################################


def call_consensus(
    tempdir: Path,
    sample_name: str,
    fasta_alleles: dict[str, str],
    clust_downsampled: list[dict],
    *,
    mixed_labels: set[int] | None = None,
) -> tuple[dict, dict, dict, dict]:
    cons_percentages = {}
    cons_sequences = {}
    cons_midsv_tags = {}

    clust_downsampled.sort(key=lambda x: [x["ALLELE"], x["LABEL"]])
    cons_percentages_all = {}
    clusters_by_key = {}
    for allele, group_allele in groupby(clust_downsampled, key=lambda x: x["ALLELE"]):
        clusters = [list(group) for _, group in groupby(group_allele, key=lambda x: x["LABEL"])]
        mutation_loci_allele = []
        for clust in clusters:
            label = clust[0]["LABEL"]
            path_consensus = Path(tempdir, sample_name, "consensus", to_allele_key(allele), str(label))
            cons_mutation_loci = fileio.load_pickle(Path(path_consensus, "mutation_loci.pickle"))
            mutation_loci_allele.append(cons_mutation_loci)
            midsv_tags = ClusterTags(clust)
            key = ConsensusKey(allele, label, clust[0]["PERCENT"])
            pairs = restore_shared_insertions(midsv_tags, cons_mutation_loci)
            clusters_by_key[key] = (clust, cons_mutation_loci, pairs)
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

        cluster, loci, pairs = clusters_by_key[key]
        sequence = fasta_alleles[allele]
        rows = (
            [correct_tag(tag, m, base) for tag, m, base in zip(read["MIDSV"].split(","), loci, sequence)]
            for read in cluster
        )
        is_mixed = select_linked_calls(cons_midsv_tag, cons_percentage, rows, sequence, pairs)
        if is_mixed and mixed_labels is not None:
            mixed_labels.add(key.label)
        chosen = [{tag: 100.0} for tag in cons_midsv_tag] if is_mixed else cons_percentage
        cons_sequences[key] = call_sequence(chosen)
        path_sv_midsv_tag = Path(tempdir, sample_name, "midsv", f"consensus_{allele_key}_midsv.jsonl")
        if path_sv_midsv_tag.exists():
            sv_midsv_tag = list(fileio.read_jsonl(path_sv_midsv_tag))
            cons_midsv_tag = annotate_sv_allele(cons_midsv_tag, sv_midsv_tag)
            if allele.startswith("deletion"):
                cons_midsv_tag = annotate_insertions_within_deletion(cons_midsv_tag, sv_midsv_tag)

        cons_percentages[key] = cons_percentage
        cons_midsv_tags[key] = cons_midsv_tag

    # Merge duplicate consensus sequences and percentages
    cons_sequences, label_before_to_after = merge_duplicated_cons_sequences(cons_sequences)
    cons_percentages = merge_duplicated_cons_others(cons_percentages, cons_sequences, label_before_to_after)
    cons_midsv_tags = merge_duplicated_cons_others(cons_midsv_tags, cons_sequences, label_before_to_after)

    return cons_percentages, cons_sequences, cons_midsv_tags, label_before_to_after
