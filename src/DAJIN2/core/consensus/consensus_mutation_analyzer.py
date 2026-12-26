"""
Consensus-specific mutation analysis with dynamic thresholding and similarity-based filtering.

This module provides advanced mutation analysis specifically for consensus sequences:
- Dynamic threshold calculation using the optimal division into two groups
- Similarity-based control sequence selection
- N-base enrichment filtering
- Cluster-specific mutation loci extraction
"""

from __future__ import annotations

from collections import Counter
from itertools import groupby
from pathlib import Path

import numpy as np

from DAJIN2.core.consensus.similarity_searcher import cache_selected_control_by_similarity
from DAJIN2.core.preprocess.error_correction.homopolymer_handler import extract_sequence_errors_in_homopolymer_loci
from DAJIN2.core.preprocess.error_correction.strand_bias_handler import extract_sequence_errors_in_strand_biased_loci
from DAJIN2.core.preprocess.mutation_processing.anomaly_detector import extract_anomal_loci
from DAJIN2.core.preprocess.mutation_processing.indel_counter import minimize_mutation_counts, summarize_indels
from DAJIN2.core.preprocess.mutation_processing.indel_merger import (
    add_knockin_loci,
    discard_errors,
    merge_index_of_consecutive_indel,
    transpose_mutation_loci,
)
from DAJIN2.utils import config, fileio, midsv_handler
from DAJIN2.utils.allele_handler import to_allele_key

"""
To suppress the following warnings from `scipy.wilcoxon`:
UserWarning: Exact p-value calculation does not work if there are zeros.
"""
config.set_warnings_ignore()

"""
Most of the code reuses `preprocess.cache_mutation_loci`.
This code differs from `preprocess.cache_mutation_loci` in that it dynamically extracts control sequences similar to alleles after clustering, and sets thresholds for distinguishing between sequence errors and mutations.
- Extracts reads similar to alleles after clustering to minimize the impact of anomalies in the control sequences.
- Since alleles after clustering essentially assume a single allele, the threshold setting in preprocess is not 10% but is set to a higher value.
"""


def calc_threshold(values: np.ndarray) -> float:
    """
    Return the midpoint between the means of the two groups with the minimum within-group sum of squares.

    The optimal groups of one-dimensional values are consecutive in the sorted values, so all the divisions are examined.
    """
    values = np.sort(values).astype(float)
    sizes = np.arange(1, len(values))
    sums = np.cumsum(values)
    means_lower = sums[:-1] / sizes
    means_upper = (sums[-1] - sums[:-1]) / (len(values) - sizes)
    # Minimizing the within-group sum of squares is equal to maximizing the between-group sum of squares
    best = np.argmax(sizes * (len(values) - sizes) * (means_upper - means_lower) ** 2)
    return float((means_lower[best] + means_upper[best]) / 2)


def get_thresholds(path_indels_normalized_sample, path_indels_normalized_control) -> dict[str, float]:
    """
    For the consensus threshold, the minimum threshold for "sample - control" was set to be at least 10%.
    """
    indels_normalized_sample = fileio.load_pickle(path_indels_normalized_sample)
    indels_normalized_control = fileio.load_pickle(path_indels_normalized_control)
    indels_normalized_minimize_control = minimize_mutation_counts(indels_normalized_control, indels_normalized_sample)
    thresholds = {}
    for mut in {"+", "-", "*"}:
        values_sample = indels_normalized_sample[mut]
        values_control = indels_normalized_minimize_control[mut]
        values_subtract = values_sample - values_control
        thresholds[mut] = max(calc_threshold(values_subtract), 10)
    return thresholds


def extract_loci_with_third_base(
    path_midsv_sample: Path, path_midsv_control: Path, values_sample: np.ndarray, values_control: np.ndarray
) -> set[int]:
    """
    Extract loci at which the allele, most of the sample reads, and most of the control reads have different bases.

    The control reads differ from the allele at the loci of its designed mutations. When the sample has a third base,
    it cannot be found by comparing the percentages of substitutions. Loci at which the sample and the control have
    the same base are not included, because the difference is derived from the sequence given by the user.
    """
    loci = np.flatnonzero((np.asarray(values_sample) > 50) & (np.asarray(values_control) > 50)).tolist()
    if not loci:
        return set()

    def call_major_substitutions(path_midsv: Path) -> list[str]:
        counts = [Counter() for _ in loci]
        for record in fileio.read_jsonl(path_midsv):
            midsv_tags = record["MIDSV"].split(",")
            for count, i in zip(counts, loci):
                if midsv_tags[i].startswith("*"):
                    count[midsv_tags[i]] += 1
        return [max(count, key=lambda tag: (count[tag], tag)) for count in counts]

    substitutions = zip(call_major_substitutions(path_midsv_sample), call_major_substitutions(path_midsv_control))
    return {i for i, (sample, control) in zip(loci, substitutions) if sample != control}


def extract_path_control(tempdir: Path, control_name: str, sample_name: str, allele: str) -> Path:
    """Extract the appropriate control path."""
    allele_key = to_allele_key(allele)
    # Define potential file paths
    paths = [
        Path(tempdir, control_name, "midsv", allele_key, f"{control_name}_midsv.jsonl"),
        Path(tempdir, control_name, "midsv", allele_key, f"{sample_name}_midsv.jsonl"),
    ]
    # Return the first path that exists
    for path in paths:
        if path.exists():
            return path


def extract_path_n_filtered_control(
    tempdir: Path, control_name: str, sample_name: str, path_control: Path, allele: str
) -> Path:
    """
    Filter out control reads enriched with MIDSV tokens whose reference base is '=N'.
    """
    allele_key = to_allele_key(allele)
    path_output = Path(tempdir, control_name, "consensus", allele_key, f"{sample_name}_n_filtered.jsonl")
    if path_output.exists():
        return path_output

    path_output.parent.mkdir(parents=True, exist_ok=True)

    midsv_control = fileio.read_jsonl(path_control)
    n_counts = np.array(
        [sum(1 if midsv_handler.is_n_tag(cs) else 0 for cs in c["MIDSV"].split(",")) for c in midsv_control]
    )

    labels = n_counts <= calc_threshold(n_counts)
    midsv_filtered_control = (m for m, label in zip(fileio.read_jsonl(path_control), labels) if label)
    fileio.write_jsonl(midsv_filtered_control, path_output)

    return path_output


def cache_normalized_indels(ARGS, path_consensus_sample: Path, allele: str, no_filter: bool = False) -> None:
    """Cache normalized indels for consensus processing."""
    sequence = ARGS.fasta_alleles[allele]

    path_control = extract_path_control(ARGS.tempdir, ARGS.control_name, ARGS.sample_name, allele)
    path_control_filtered = extract_path_n_filtered_control(
        ARGS.tempdir, ARGS.control_name, ARGS.sample_name, path_control, allele
    )

    cache_selected_control_by_similarity(ARGS, path_control_filtered, path_consensus_sample, allele, no_filter)

    path_midsv_similar_control = Path(path_consensus_sample.parent, "control.jsonl")

    _, indels_normalized_sample = summarize_indels(path_consensus_sample, sequence)
    _, indels_normalized_control = summarize_indels(path_midsv_similar_control, sequence)

    fileio.save_pickle(indels_normalized_sample, Path(path_consensus_sample.parent, "normalized_sample.pickle"))
    fileio.save_pickle(indels_normalized_control, Path(path_consensus_sample.parent, "normalized_control.pickle"))


def cache_mutation_loci(ARGS, clust_sample: list[dict], no_filter: bool = False) -> None:
    """Cache mutation loci for consensus processing."""
    # Separate clusters by label and cache them
    clust_sample.sort(key=lambda x: [x["ALLELE"], x["LABEL"]])
    for (allele, label), group in groupby(clust_sample, key=lambda x: [x["ALLELE"], x["LABEL"]]):
        allele_key = to_allele_key(allele)
        path_consensus = Path(ARGS.tempdir, ARGS.sample_name, "consensus", allele_key, str(label))
        path_consensus.mkdir(parents=True, exist_ok=True)

        path_consensus_sample = Path(path_consensus, f"{ARGS.sample_name}_sample.jsonl")
        fileio.write_jsonl(group, path_consensus_sample)

        cache_normalized_indels(ARGS, path_consensus_sample, allele, no_filter)

        # Extract and cache mutation loci
        path_indels_normalized_sample = Path(path_consensus, "normalized_sample.pickle")
        path_indels_normalized_control = Path(path_consensus, "normalized_control.pickle")
        sequence = ARGS.fasta_alleles[allele]
        path_knockin = Path(ARGS.tempdir, ARGS.sample_name, "knockin_loci", allele_key, "knockin.pickle")

        thresholds = get_thresholds(path_indels_normalized_sample, path_indels_normalized_control)

        # Extract mutation loci for consensus
        indels_normalized_sample = fileio.load_pickle(path_indels_normalized_sample)

        # Extract candidate mutation loci
        indels_normalized_control = minimize_mutation_counts(
            fileio.load_pickle(path_indels_normalized_control), indels_normalized_sample
        )
        anomal_loci: dict[str, set[int]] = extract_anomal_loci(
            indels_normalized_sample, indels_normalized_control, thresholds, is_consensus=True
        )

        anomal_loci["*"] = anomal_loci["*"] | extract_loci_with_third_base(
            path_consensus_sample,
            Path(path_consensus, "control.jsonl"),
            indels_normalized_sample["*"],
            indels_normalized_control["*"],
        )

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
            path_consensus_sample, transpose_mutation_loci(anomal_loci, sequence)
        )
        anomal_loci = discard_errors(anomal_loci, errors_in_homopolymer)
        anomal_loci = discard_errors(anomal_loci, bias_in_strandness)

        anomal_loci_merged = merge_index_of_consecutive_indel(anomal_loci)
        mutation_loci = transpose_mutation_loci(anomal_loci_merged, sequence)

        fileio.save_pickle(mutation_loci, Path(path_consensus, "mutation_loci.pickle"))
