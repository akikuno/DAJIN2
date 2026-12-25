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
    alpha: float = 0.05,
) -> dict[str, set[int]]:
    """
    Extract loci whose excess of insertions or deletions over the control can be explained by chance.
    Substitutions are evaluated for each base in `substitution_error_handler`.

    Sequencing errors differ between the sample and the control by chance, and thousands of loci are compared.
    Therefore, some loci always show a difference that looks like a minor allele unless the number of loci is considered.
    """
    random_errors = {"*": set()}
    for mut in ("+", "-"):
        counts = [
            indels_count_sample[mut],
            indels_count_sample["="],
            indels_count_control[mut],
            indels_count_control["="],
        ]
        pvalues = calc_pvalues(*(np.array(count, dtype=int) for count in counts))
        threshold = alpha / len(pvalues)
        random_errors[mut] = {i for i in anomal_loci[mut] if not pvalues[i] <= threshold}  # NaN without reads
    return random_errors
