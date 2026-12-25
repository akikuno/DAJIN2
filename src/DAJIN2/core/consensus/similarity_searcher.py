from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path

import numpy as np
from sklearn.neighbors import LocalOutlierFactor

from DAJIN2.utils import fileio
from DAJIN2.utils.allele_handler import to_allele_key

"""
Sequence errors (such as large deletions) present in the control significantly impair the accuracy of mutation_loci. Therefore, only reads similar to alleles after clustering are desired for analysis.
Additionally, the mutation regions in the alleles after clustering should be identified and masked.
"""


def onehot_by_mutations(midsv_sample: Iterable[dict]) -> dict[str, np.ndarray]:
    mut_onehot = defaultdict(list)
    for c in midsv_sample:
        operators = [cs[0] for cs in c["MIDSV"].split(",")]
        for mut in ("+", "-", "*"):
            # One byte per base is sufficient for flags, whereas the default integer requires eight
            mut_onehot[mut].append(np.array([operator == mut for operator in operators], dtype=np.uint8))
    return {mut: np.array(value) for mut, value in mut_onehot.items()}


def count_matches(midsv_sample: Iterable[dict]) -> np.ndarray:
    """Count the matched reads at each position."""
    return sum(np.array([cs.startswith("=") for cs in c["MIDSV"].split(",")], dtype=np.int64) for c in midsv_sample)


def calculate_percentage(
    mut_onehot_sample: dict[str, np.ndarray], coverage_match: np.ndarray[int]
) -> dict[str, np.ndarray]:
    mut_percentage = {}
    for mut, onehot in mut_onehot_sample.items():
        x = np.sum(onehot, axis=0) / coverage_match
        mut_percentage[mut] = np.where(np.isnan(x), 0, x)
    return mut_percentage


def get_values_to_mask(mut_percentage_sample: dict[str, np.ndarray], threshold=0.5) -> dict[str, np.ndarray[float]]:
    mask = {}
    for mut, percentage in mut_percentage_sample.items():
        mask[mut] = np.where(percentage > threshold, 0, percentage)
    return mask


def sum_masked_mutations(
    mut_onehot: dict[str, np.ndarray], mask_sample: dict[str, np.ndarray[float]], num_reads: int = 256
) -> dict[str, np.ndarray[float]]:
    """Sum the masked values of each read. Reads are processed in chunks to avoid a large floating-point matrix."""
    return {
        mut: np.concatenate(
            [(onehot[i : i + num_reads] * mask_sample[mut]).sum(axis=1) for i in range(0, len(onehot), num_reads)]
        )
        for mut, onehot in mut_onehot.items()
    }


def identify_normal_reads(
    values_sum_by_mutation_sample: dict[str, np.ndarray],
    values_sum_by_mutation_control: dict[str, np.ndarray],
    no_filter: bool = False,
) -> list[bool]:
    mutation_comparisons = {}
    for mut in {"+", "-", "*"}:
        values_sum_sample = values_sum_by_mutation_sample[mut].reshape(-1, 1)
        values_sum_control = values_sum_by_mutation_control[mut].reshape(-1, 1)

        # Skip outlier detection for small samples when using --no-filter
        if no_filter and len(values_sum_sample) <= 1:
            # Accept all control reads when sample size is too small for LOF
            mutation_comparisons[mut] = np.ones(len(values_sum_control), dtype=bool)
        else:
            # Use LocalOutlierFactor for sufficient sample sizes
            n_neighbors = min(len(values_sum_sample), max(1, len(values_sum_sample) - 1))
            clf = LocalOutlierFactor(novelty=True, n_neighbors=n_neighbors).fit(values_sum_sample)
            labels = clf.predict(values_sum_control)
            mutation_comparisons[mut] = np.where(labels == 1, True, False)

    return (mutation_comparisons["+"] * mutation_comparisons["-"] * mutation_comparisons["*"]).tolist()


###########################################################
# main
###########################################################


def filter_control(
    ARGS, path_consensus_control: Path, path_consensus_sample: Path, allele: str, no_filter: bool = False
) -> list[bool]:
    """
    find similar control reads compared to sample reads
    """
    coverage_match = count_matches(fileio.read_jsonl(path_consensus_sample))
    mut_onehot_sample = onehot_by_mutations(fileio.read_jsonl(path_consensus_sample))

    allele_key = to_allele_key(allele)
    path_mut_onehot_control = Path(
        ARGS.tempdir, ARGS.control_name, "consensus", allele_key, f"{ARGS.sample_name}_onehot.pickle"
    )
    if path_mut_onehot_control.exists():
        mut_onehot_control = fileio.load_pickle(path_mut_onehot_control)
    else:
        mut_onehot_control = onehot_by_mutations(fileio.read_jsonl(path_consensus_control))
        fileio.save_pickle(mut_onehot_control, path_mut_onehot_control)

    mut_percentage_sample = calculate_percentage(mut_onehot_sample, coverage_match)
    values_mask = get_values_to_mask(mut_percentage_sample)

    values_sum_sample = sum_masked_mutations(mut_onehot_sample, values_mask)
    values_sum_control = sum_masked_mutations(mut_onehot_control, values_mask)

    return identify_normal_reads(values_sum_sample, values_sum_control, no_filter)


def cache_selected_control_by_similarity(
    ARGS, path_consensus_control: Path, path_consensus_sample: Path, allele: str, no_filter: bool = False
) -> None:
    normal_reads_flags = filter_control(ARGS, path_consensus_control, path_consensus_sample, allele, no_filter)
    midsv_control = fileio.read_jsonl(path_consensus_control)
    midsv_filtered = (m for m, flag in zip(midsv_control, normal_reads_flags) if flag is True)

    fileio.write_jsonl(midsv_filtered, Path(path_consensus_sample.parent, "control.jsonl"))
