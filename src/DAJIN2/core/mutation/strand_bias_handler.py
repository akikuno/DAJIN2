from __future__ import annotations

from collections import defaultdict
from pathlib import Path

from scipy.stats import fisher_exact

from DAJIN2.utils import fileio


def is_strand_biased(strand_counts: dict[str, int], strand_counts_overall: dict[str, int]) -> bool:
    """
    Determine whether reads (e.g. those with a mutation) are skewed to one strand relative to the overall reads.

    The skew must be evaluated against the overall strand ratio. When the library itself is almost
    single-stranded, every subset of reads is close to 0% or 100% plus strand, and with many reads
    even a negligible difference from the overall ratio becomes statistically significant.
    """
    plus_ratio = strand_counts["+"] / (strand_counts["+"] + strand_counts["-"])
    plus_ratio_overall = strand_counts_overall["+"] / (strand_counts_overall["+"] + strand_counts_overall["-"])

    is_skewed = not 0.2 < plus_ratio < 0.8
    is_different_from_overall = abs(plus_ratio - plus_ratio_overall) > 0.1
    if not (is_skewed and is_different_from_overall):
        return False

    table = [
        [strand_counts["+"], strand_counts["-"]],
        [strand_counts_overall["+"], strand_counts_overall["-"]],
    ]
    return bool(fisher_exact(table, alternative="two-sided").pvalue < 0.01)


def count_strands(path_midsv: Path) -> dict[str, int]:
    strand_counts = {"+": 0, "-": 0}
    for read in fileio.read_jsonl(path_midsv):
        strand_counts[read["STRAND"]] += 1
    return strand_counts


def convert_nested_defaultdict_to_dict(d: dict | defaultdict) -> dict:
    """Convert nested defaultdict to a regular dict."""
    if isinstance(d, (defaultdict, dict)):
        return {k: convert_nested_defaultdict_to_dict(v) for k, v in d.items()}
    return d


def count_strandless_of_indels(
    path_midsv_sample: Path, anomal_loci_transposed: list[set[str]]
) -> dict[int, dict[str, dict[str, int]]]:
    count_strandness = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))

    for samp in fileio.read_jsonl(path_midsv_sample):
        for i, cs in enumerate(samp["MIDSV"].split(",")):
            if anomal_loci_transposed[i] == set():
                continue
            for mut in anomal_loci_transposed[i]:
                if not cs.startswith(mut):
                    continue
                count_strandness[i][mut][samp["STRAND"]] += 1
                count_strandness[i][mut].setdefault("+", 0)
                count_strandness[i][mut].setdefault("-", 0)
    return convert_nested_defaultdict_to_dict(count_strandness)


def extract_sequence_errors_in_strand_biased_loci(
    path_midsv_sample: Path, anomal_loci_transposed: list[set[str]]
) -> dict[str, set[int]]:
    strand_counts_overall = count_strands(path_midsv_sample)

    count_strandness = count_strandless_of_indels(path_midsv_sample, anomal_loci_transposed)

    # A sample is considered "biased" if it exhibits a strong positive or negative strandness bias
    # and the bias is evident when compared to the overall sample set.
    bias_in_strandness = {"+": set(), "-": set(), "*": set()}
    for i, d in count_strandness.items():
        for mut, strandness in d.items():
            if is_strand_biased(strandness, strand_counts_overall):
                bias_in_strandness[mut].add(i)

    return bias_in_strandness
