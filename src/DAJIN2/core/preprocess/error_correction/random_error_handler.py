from __future__ import annotations

import numpy as np
from scipy.stats import hypergeom


def calc_pvalues(
    mutations_sample: np.ndarray,
    matches_sample: np.ndarray,
    mutations_control: np.ndarray,
    matches_control: np.ndarray,
) -> np.ndarray:
    """One-sided Fisher's exact test at each locus: is the mutation more frequent in the sample than in the control?"""
    num_mutations = mutations_sample + mutations_control
    num_sample = mutations_sample + matches_sample
    num_total = num_sample + mutations_control + matches_control
    return hypergeom.sf(mutations_sample - 1, num_total, num_mutations, num_sample)


def extract_random_errors(
    indels_count_sample: dict[str, list[int]],
    indels_count_control: dict[str, list[int]],
    anomal_loci: dict[str, set[int]],
    error_ratios: dict[str, float] | None = None,
    alpha: float = 0.05,
) -> dict[str, set[int]]:
    """
    Extract loci whose excess of insertions or deletions over the control can be explained by chance.
    Substitutions are evaluated for each base in `substitution_error_handler`.

    Sequencing errors differ between the sample and the control by chance, and thousands of loci are compared.
    Therefore, some loci always show a difference that looks like a minor allele unless the number of loci is considered.
    When the sample has more errors than the control overall (`error_ratios`), the errors of the control are increased.
    """
    random_errors = {"*": set()}
    for mut in ("+", "-"):
        mutations_sample, matches_sample = (np.array(indels_count_sample[key], dtype=int) for key in (mut, "="))
        mutations_control, matches_control = (np.array(indels_count_control[key], dtype=int) for key in (mut, "="))
        coverages_control = mutations_control + matches_control
        error_ratio = error_ratios[mut] if error_ratios else 1
        mutations_control = np.minimum(np.rint(mutations_control * error_ratio).astype(int), coverages_control)
        pvalues = calc_pvalues(
            mutations_sample, matches_sample, mutations_control, coverages_control - mutations_control
        )
        threshold = alpha / len(pvalues)
        random_errors[mut] = {i for i in anomal_loci[mut] if not pvalues[i] <= threshold}  # NaN without reads
    return random_errors
