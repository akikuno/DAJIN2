from __future__ import annotations

import re
import uuid
from itertools import groupby
from pathlib import Path

from DAJIN2.core.clustering.clustering import return_labels
from DAJIN2.core.clustering.complete_patterns import complete_patterns
from DAJIN2.core.clustering.homopolymer_error_handler import calc_loss_rates
from DAJIN2.core.clustering.label_updator import relabel_with_consective_order
from DAJIN2.core.clustering.local_insertions import local_insertion_labels, stable_single_insertion
from DAJIN2.core.clustering.major_indel_handler import correct_errors_around_major_mutations, extract_regions
from DAJIN2.core.clustering.projected_patterns import projected_labels
from DAJIN2.core.clustering.score_handler import annotate_score, make_score
from DAJIN2.core.clustering.strand_bias_handler import count_strand_distribution
from DAJIN2.core.clustering.substituted_loci_handler import (
    calc_substitution_error_rates,
    extract_errors_at_substitutions,
    find_reads_without_substitutions,
    realign_around_substitutions,
    restore_reversions,
    restore_substitutions,
)
from DAJIN2.utils import fileio
from DAJIN2.utils.allele_handler import to_allele_key

NUM_BASES_AROUND_JUNCTION = 10
MIN_LENGTH_OF_HOMOPOLYMER = 3


def extract_loci_different_from_control(path_count_control: Path) -> set[int]:
    """
    Extract loci at which sequencing errors cannot be estimated from the control.

    When most of the control reads have insertions or deletions, such as at junctions of large mutations,
    alignments around the loci are not comparable between the sample and the control either.
    Substitutions do not affect the alignments of the surrounding bases.
    """
    counts: dict[str, list[int]] = fileio.load_pickle(path_count_control)
    loci = set()
    for i, (match, *indels, substitution) in enumerate(zip(counts["="], counts["+"], counts["-"], counts["*"])):
        if sum(indels) > match + substitution:
            loci.update(range(i - NUM_BASES_AROUND_JUNCTION, i + NUM_BASES_AROUND_JUNCTION + 1))
        elif sum(indels) + substitution > match:
            loci.add(i)
    return loci


def extract_homopolymer_loci(sequence: str) -> set[int]:
    pattern = rf"(.)\1{{{MIN_LENGTH_OF_HOMOPOLYMER - 1},}}"
    # An insertion at the end of a homopolymer is described at the next base
    return {i for match in re.finditer(pattern, sequence.upper()) for i in range(match.start(), match.end() + 1)}


def load_error_rates_of_control(
    TEMPDIR, SAMPLE_NAME, CONTROL_NAME
) -> tuple[dict[str, float], dict[tuple[str, int], list[float]]]:
    """Return the rates of misread bases, and those of lost bases in homopolymers."""
    control_key = to_allele_key("control")
    path_midsv = Path(TEMPDIR, CONTROL_NAME, "midsv", control_key, f"{CONTROL_NAME}_midsv.jsonl")
    path_count = Path(TEMPDIR, CONTROL_NAME, "mutation_loci", control_key, f"{CONTROL_NAME}_count.pickle")
    path_fasta = Path(TEMPDIR, SAMPLE_NAME, "fasta", f"{control_key}.fasta")
    count_control = fileio.load_pickle(path_count)
    sequence = next(iter(fileio.read_fasta(path_fasta)))["sequence"]
    midsvs = (read["MIDSV"] for read in fileio.read_jsonl(path_midsv))
    return calc_substitution_error_rates(midsvs, count_control, sequence), calc_loss_rates(count_control, sequence)


def extract_labels(classif_sample, TEMPDIR, SAMPLE_NAME, CONTROL_NAME, *, no_filter=False) -> list[int]:
    labels_result = []
    max_label = 1
    control_key = to_allele_key("control")

    strand_sample = count_strand_distribution(
        Path(TEMPDIR, SAMPLE_NAME, "midsv", control_key, f"{SAMPLE_NAME}_midsv.jsonl")
    )
    classif_sample.sort(key=lambda x: x["ALLELE"])
    error_rates, loss_rates = load_error_rates_of_control(TEMPDIR, SAMPLE_NAME, CONTROL_NAME)
    min_cluster_size = max(5, int(len(classif_sample) * 0.5 // 100))  # 0.5% of the samples

    for allele, group in groupby(classif_sample, key=lambda x: x["ALLELE"]):
        allele_key = to_allele_key(allele)
        # Cache data to temporary files

        # For insertion/inversion allele # TODO: insertion/inversion allele names may have changed
        path_control = Path(TEMPDIR, CONTROL_NAME, "midsv", allele_key, f"{SAMPLE_NAME}_midsv.jsonl")
        if not path_control.exists():
            path_control = Path(TEMPDIR, CONTROL_NAME, "midsv", allele_key, f"{CONTROL_NAME}_midsv.jsonl")

        # Load mutation_loci and knockin_loci
        path_mutation_loci = Path(TEMPDIR, SAMPLE_NAME, "mutation_loci", allele_key, "mutation_loci.pickle")
        path_substitution_errors = path_mutation_loci.with_name("substitution_errors.pickle")
        path_knockin_loci = Path(TEMPDIR, SAMPLE_NAME, "knockin_loci", allele_key, "knockin.pickle")

        mutation_loci: list[set[str]] = fileio.load_pickle(path_mutation_loci)
        substitution_errors: dict[int, set[str]] = fileio.load_pickle(path_substitution_errors)
        knockin_loci: set[int] = fileio.load_pickle(path_knockin_loci) if path_knockin_loci.exists() else set()

        # Skip clustering when the number of reads is too small or there is no mutation
        reads = list(group)
        use_patterns = no_filter and allele_key == control_key and not knockin_loci
        if use_patterns:
            groups = complete_patterns(reads, path_control)
            if groups:
                labels_result.extend(max_label + groups[r["MIDSV"]] for r in reads)
                max_label += len(set(groups.values()))
                continue
            local = local_insertion_labels(reads, path_control, mutation_loci, error_rates)
            if local is None:
                local = stable_single_insertion(reads, path_control, mutation_loci, error_rates)
            if local is not None:
                labels_result.extend(max_label + label for label in local)
                max_label += max(local) + 1
                continue
        read_numbers = len(reads)
        is_no_mutation = all(m == set() for m in mutation_loci)
        if read_numbers < max(5, min_cluster_size) or is_no_mutation:
            labels_result.extend([max_label] * read_numbers)
            max_label += 1
            continue

        path_count_control = Path(
            TEMPDIR,
            CONTROL_NAME,
            "mutation_loci",
            allele_key,
            path_control.name.replace("_midsv.jsonl", "_count.pickle"),
        )

        path_fasta = Path(TEMPDIR, SAMPLE_NAME, "fasta", f"{allele_key}.fasta")
        sequence = next(iter(fileio.read_fasta(path_fasta)))["sequence"]

        # Write the group to a temporary JSONL file
        unique_id = str(uuid.uuid4())
        path_sample = Path(TEMPDIR, SAMPLE_NAME, "clustering", f"tmp_{allele_key}_{unique_id}.jsonl")
        count_control = fileio.load_pickle(path_count_control)
        # Substitutions near other major mutations are corrected together with them, and the others one by one
        regions = extract_regions(reads, count_control)
        loci_reverted = find_reads_without_substitutions(reads, mutation_loci)
        reads = correct_errors_around_major_mutations(reads, regions, sequence, loss_rates, loci_reverted)
        loci_in_regions = {i for start, end in regions for i in range(start, end)}
        isolated_loci = [set() if i in loci_in_regions else m for i, m in enumerate(mutation_loci)]
        reads = realign_around_substitutions(reads, isolated_loci, count_control, sequence, loss_rates)
        errors = extract_errors_at_substitutions(
            reads, isolated_loci, count_control, sequence, error_rates, loss_rates
        )
        reads_corrected = restore_substitutions(reads, errors)
        reads_corrected = restore_reversions(reads_corrected, mutation_loci, error_rates, loci_in_regions)
        fileio.write_jsonl(data=reads_corrected, file_path=path_sample)

        # Calculate scores to temporary files
        mutation_score: list[dict[str, float]] = make_score(
            path_sample,
            path_control,
            mutation_loci,
            knockin_loci,
            substitution_errors,
            extract_loci_different_from_control(path_count_control),
            extract_homopolymer_loci(sequence),
        )

        if use_patterns and all(m <= {"*"} for m in mutation_loci):
            projected = projected_labels(reads, mutation_score, sequence, error_rates, control=path_control)
            if projected:
                labels_result.extend(max_label + label for label in projected)
                max_label += max(projected) + 1
                path_sample.unlink()
                continue

        scores_sample = annotate_score(path_sample, mutation_score, mutation_loci)
        scores_control = annotate_score(path_control, mutation_score, mutation_loci, is_control=True)

        path_score_sample = Path(
            TEMPDIR,
            SAMPLE_NAME,
            "clustering",
            f"tmp_{allele_key}_score_sample_{unique_id}.jsonl",
        )
        path_score_control = Path(
            TEMPDIR,
            SAMPLE_NAME,
            "clustering",
            f"tmp_{allele_key}_score_control_{unique_id}.jsonl",
        )
        fileio.write_jsonl(data=scores_sample, file_path=path_score_sample)
        fileio.write_jsonl(data=scores_control, file_path=path_score_control)

        # Extract labels
        labels = return_labels(path_score_sample, path_score_control, path_sample, strand_sample)
        labels_result += relabel_with_consective_order(labels, start=max_label)

        # Remove temporary files
        path_sample.unlink()
        path_score_sample.unlink()
        path_score_control.unlink()

        max_label = max(labels_result) + 1

    return labels_result
