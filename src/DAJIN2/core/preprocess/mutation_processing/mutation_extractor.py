from __future__ import annotations

from pathlib import Path

from DAJIN2.core.preprocess.error_correction.homopolymer_handler import extract_sequence_errors_in_homopolymer_loci
from DAJIN2.core.preprocess.error_correction.random_error_handler import extract_random_errors
from DAJIN2.core.preprocess.error_correction.sequence_error_handler import (
    extract_sequence_errors_using_insample_control,
)
from DAJIN2.core.preprocess.error_correction.strand_bias_handler import extract_sequence_errors_in_strand_biased_loci
from DAJIN2.core.preprocess.error_correction.substitution_error_handler import (
    extract_loci_without_reliable_substitutions,
    extract_substitution_errors,
)
from DAJIN2.core.preprocess.mutation_processing.anomaly_detector import extract_anomal_loci, extract_evident_loci
from DAJIN2.core.preprocess.mutation_processing.indel_counter import (
    calc_error_ratios,
    count_small_mutations,
    minimize_mutation_counts,
    normalize_indels,
    summarize_indels,
)
from DAJIN2.core.preprocess.mutation_processing.indel_merger import (
    add_knockin_loci,
    discard_errors,
    merge_index_of_consecutive_indel,
    transpose_mutation_loci,
)
from DAJIN2.utils import config, fileio
from DAJIN2.utils.allele_handler import to_allele_key

"""
To suppress the following warnings from `scipy.wilcoxon`:
UserWarning: Exact p-value calculation does not work if there are zeros.
"""
config.set_warnings_ignore()

MIN_EXCESS_OF_MUTATIONS = 3  # %
MIN_EXCESS_OF_MAJOR_INDELS = 20  # %
NUM_BASES_AROUND_MAJOR_INDELS = 10


def extract_loci_around_major_indels(
    indels_sample: dict[str, list[float]], indels_control: dict[str, list[float]]
) -> set[int]:
    """
    Extract loci next to insertions and deletions that many reads have.

    A sequencing error close to such a mutation can shift or split it in the alignment of the read,
    which looks like another mutation. The loci of the major mutations themselves are not included.
    """
    major_loci = {
        i
        for mut in ("+", "-")
        for i in extract_evident_loci(indels_sample[mut], indels_control[mut], MIN_EXCESS_OF_MAJOR_INDELS)
    }
    return {
        i + shift
        for i in major_loci
        for shift in range(-NUM_BASES_AROUND_MAJOR_INDELS, NUM_BASES_AROUND_MAJOR_INDELS + 1)
    } - major_loci


def extract_mutation_loci(
    path_midsv_sample: Path,
    path_midsv_control: Path,
    sequence: str,
    path_indels_normalized_sample: Path,
    path_indels_normalized_control: Path,
    path_knockin: Path,
    path_indels_count_sample: Path,
    path_indels_count_control: Path,
    thresholds: dict[str, float] = None,
    is_consensus: bool = False,
) -> tuple[list[set[str]], dict[int, set[str]]]:
    """
    Extract mutation loci from sample and control data.

    This is the core mutation extraction function for preprocess module.
    The substitutions regarded as errors at each locus are also returned, because true mutations can be at the same locus.
    """
    if thresholds is None:
        thresholds = {"*": 0.1, "-": 0.1, "+": 0.1}
    indels_normalized_sample: dict[str, list[float]] = fileio.load_pickle(path_indels_normalized_sample)

    # Extract candidate mutation loci
    indels_normalized_control: dict[str, list[float]] = minimize_mutation_counts(
        fileio.load_pickle(path_indels_normalized_control), indels_normalized_sample
    )
    anomal_loci: dict[str, set[int]] = extract_anomal_loci(
        indels_normalized_sample, indels_normalized_control, thresholds, is_consensus
    )

    error_ratios = None
    if not is_consensus:
        # Large mutations are not counted, because diverse large deletions increase the deletions in wide regions
        small_mutations_sample = normalize_indels(
            count_small_mutations(fileio.read_jsonl(path_midsv_sample), sequence)
        )
        error_ratios = calc_error_ratios(small_mutations_sample, fileio.load_pickle(path_indels_normalized_control))
        ambiguous_loci = extract_loci_around_major_indels(small_mutations_sample, indels_normalized_control)
        for mut in ("*", "+", "-"):
            evident_loci = extract_evident_loci(
                small_mutations_sample[mut],
                indels_normalized_control[mut] * error_ratios[mut],
                MIN_EXCESS_OF_MUTATIONS,
            )
            anomal_loci[mut] = anomal_loci[mut] | (evident_loci if mut == "*" else evident_loci - ambiguous_loci)

    # Discard loci whose difference from the control can be explained by chance
    indels_count_sample = fileio.load_pickle(path_indels_count_sample)
    indels_count_control = fileio.load_pickle(path_indels_count_control)
    random_errors: dict[str, set[int]] = extract_random_errors(
        indels_count_sample, indels_count_control, anomal_loci, error_ratios
    )
    substitution_errors: dict[int, set[str]] = extract_substitution_errors(
        path_midsv_sample, path_midsv_control, indels_count_sample["="], indels_count_control["="], anomal_loci["*"]
    )
    random_errors["*"] = extract_loci_without_reliable_substitutions(
        path_midsv_sample, anomal_loci["*"], substitution_errors
    )
    anomal_loci = discard_errors(anomal_loci, random_errors)

    # Merge all mutations and knockin loci
    if path_knockin.exists():
        knockin_loci = fileio.load_pickle(path_knockin)
        anomal_loci = add_knockin_loci(anomal_loci, knockin_loci)

    # Extract error loci in homopolymer regions
    errors_in_homopolymer: dict[str, set[int]] = extract_sequence_errors_in_homopolymer_loci(
        sequence, indels_normalized_sample, indels_normalized_control, anomal_loci
    )
    # Extract strand biased loci
    bias_in_strandness: dict[str, set[int]] = extract_sequence_errors_in_strand_biased_loci(
        path_midsv_sample, transpose_mutation_loci(anomal_loci, sequence)
    )

    anomal_loci = discard_errors(anomal_loci, errors_in_homopolymer)
    anomal_loci = discard_errors(anomal_loci, bias_in_strandness)

    if is_consensus:
        # Extract errors using in-sample control
        # In consensus analysis, errors are removed more strictly.
        # Reason not applied to non-consensus analysis:
        # Applying overly strict filtering from the beginning may cause minor variants
        # at around 1% frequency to be mistakenly removed as errors.
        # In contrast, in consensus analysis, if a 1% allele is properly separated,
        # it will be merged as a 100% allele at that stage,
        # and thus should not be treated as an error.
        errors_using_insample_control: dict[str, set[int]] = extract_sequence_errors_using_insample_control(
            indels_normalized_sample, sigma_threshold=2.0
        )
        anomal_loci = discard_errors(anomal_loci, errors_using_insample_control)

    anomal_loci_merged = merge_index_of_consecutive_indel(anomal_loci)
    mutation_loci = transpose_mutation_loci(anomal_loci_merged, sequence)
    return mutation_loci, substitution_errors


def cache_indels_count(ARGS, is_control: bool = False) -> None:
    """Cache indel counts for samples or controls."""
    dirname = ARGS.control_name if is_control else ARGS.sample_name
    for allele, sequence in ARGS.fasta_alleles.items():
        allele_key = to_allele_key(allele)
        path_mutation_loci = Path(ARGS.tempdir, dirname, "mutation_loci", allele_key)
        path_mutation_loci.mkdir(parents=True, exist_ok=True)

        if not is_control:
            prefix = ARGS.sample_name
        else:
            path_insertion = Path(
                ARGS.tempdir,
                ARGS.control_name,
                "midsv",
                allele_key,
                f"{ARGS.sample_name}_midsv.jsonl",
            )
            if path_insertion.exists():
                prefix = ARGS.sample_name
            else:
                prefix = ARGS.control_name

        if Path(path_mutation_loci, f"{prefix}_count.pickle").exists():
            continue

        path_midsv = Path(ARGS.tempdir, dirname, "midsv", allele_key, f"{prefix}_midsv.jsonl")
        # skip if midsv file does not exist or is empty
        if not path_midsv.exists() or path_midsv.stat().st_size == 0:
            continue

        indels_count, indels_normalized = summarize_indels(path_midsv, sequence)
        fileio.save_pickle(indels_count, Path(path_mutation_loci, f"{prefix}_count.pickle"))
        fileio.save_pickle(indels_normalized, Path(path_mutation_loci, f"{prefix}_normalized.pickle"))


def cache_mutation_loci(ARGS, is_control: bool = False) -> None:
    """Cache mutation loci for preprocess stage."""
    cache_indels_count(ARGS, is_control)

    if is_control:
        return None

    for allele, sequence in ARGS.fasta_alleles.items():
        allele_key = to_allele_key(allele)
        path_midsv_sample = Path(
            ARGS.tempdir, ARGS.sample_name, "midsv", allele_key, f"{ARGS.sample_name}_midsv.jsonl"
        )
        # skip if midsv file does not exist or is empty
        if not path_midsv_sample.exists() or path_midsv_sample.stat().st_size == 0:
            continue

        path_mutation_sample = Path(ARGS.tempdir, ARGS.sample_name, "mutation_loci", allele_key)
        path_mutation_control = Path(ARGS.tempdir, ARGS.control_name, "mutation_loci", allele_key)

        path_output_mutation_loci = Path(path_mutation_sample, "mutation_loci.pickle")
        if path_output_mutation_loci.exists():
            continue

        prefix_control = ARGS.sample_name
        if not Path(path_mutation_control, f"{prefix_control}_normalized.pickle").exists():
            prefix_control = ARGS.control_name

        path_indels_normalized_control = Path(path_mutation_control, f"{prefix_control}_normalized.pickle")
        path_indels_normalized_sample = Path(path_mutation_sample, f"{ARGS.sample_name}_normalized.pickle")
        path_knockin = Path(ARGS.tempdir, ARGS.sample_name, "knockin_loci", allele_key, "knockin.pickle")

        mutation_loci, substitution_errors = extract_mutation_loci(
            path_midsv_sample,
            Path(ARGS.tempdir, ARGS.control_name, "midsv", allele_key, f"{prefix_control}_midsv.jsonl"),
            sequence,
            path_indels_normalized_sample,
            path_indels_normalized_control,
            path_knockin,
            Path(path_mutation_sample, f"{ARGS.sample_name}_count.pickle"),
            Path(path_mutation_control, f"{prefix_control}_count.pickle"),
        )

        fileio.save_pickle(substitution_errors, Path(path_mutation_sample, "substitution_errors.pickle"))
        fileio.save_pickle(mutation_loci, path_output_mutation_loci)
