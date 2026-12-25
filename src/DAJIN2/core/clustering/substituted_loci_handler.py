from __future__ import annotations

from collections import Counter

from DAJIN2.utils.midsv_handler import is_n_tag

"""
Sequencing errors at a substituted base hide the substitution, and the reads would be reported as another allele.

Their frequency cannot be estimated from the control, which does not have the substitution. In particular, a base is
frequently lost when the substitution creates a homopolymer (e.g. GTC -> GGC).
Reads with the same base as the control are not regarded as errors, because they can be derived from the control allele.
"""

MIN_PERCENT_OF_SUBSTITUTION = 20
MAX_RATIO_OF_DELETIONS = 0.15  # Deletions of the same base can also be induced by genome editing
MAX_PERCENT_OF_OTHER_ERRORS = 3
MIN_RATIO_TO_EXPECTED = 2


def get_tag(midsv_tags: list[str], i: int) -> str:
    """Return `-` for the deletion of a single base, which is not a part of a longer deletion."""
    tag = midsv_tags[i]
    if tag.startswith("-") and not any(
        neighbor.startswith("-") for neighbor in midsv_tags[max(0, i - 1) : i] + midsv_tags[i + 1 : i + 2]
    ):
        return "-"
    return tag


def find_errors(count: Counter, num_deletions_control: int, coverage_control: int) -> dict[str, str]:
    """Return {tag: substitution} for the tags regarded as sequencing errors in the reads with the substitution."""
    coverage = sum(count.values())
    substitutions = [tag for tag in count if tag.startswith("*")]
    if not substitutions:
        return {}
    substitution = max(substitutions, key=lambda tag: (count[tag], tag))
    if count[substitution] / coverage * 100 < MIN_PERCENT_OF_SUBSTITUTION:
        return {}

    errors = set()
    # Reads without the substitution are expected to have deletions as frequently as the control
    num_others = coverage - count["-"] - count[substitution]
    num_expected = num_others * num_deletions_control / max(1, coverage_control)
    is_minor = count["-"] < count[substitution] * MAX_RATIO_OF_DELETIONS
    if is_minor and count["-"] > num_expected * MIN_RATIO_TO_EXPECTED:
        errors.add("-")

    # Other bases are derived from the reads with the substitution when most of the reads have it
    others = [tag for tag in substitutions if tag != substitution] if count[substitution] > coverage / 2 else []
    insertions = [tag for tag in count if tag.startswith("+") and tag.endswith(f"|{substitution}")]
    errors |= {tag for tag in others + insertions if count[tag] / coverage * 100 < MAX_PERCENT_OF_OTHER_ERRORS}
    return dict.fromkeys(errors, substitution)


def extract_errors_at_substitutions(
    reads: list[dict], mutation_loci: list[set[str]], count_control: dict[str, list[int]]
) -> dict[int, dict[str, str]]:
    counts = {i: Counter() for i, mutations in enumerate(mutation_loci) if "*" in mutations}
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        for i, count in counts.items():
            if not is_n_tag(midsv_tags[i]):
                count[get_tag(midsv_tags, i)] += 1

    errors = {}
    for i, count in counts.items():
        coverage_control = sum(count_control[mutation][i] for mutation in ("=", "+", "-", "*"))
        errors[i] = find_errors(count, count_control["-"][i], coverage_control)
    return {i: tags for i, tags in errors.items() if tags}


def restore_substitutions(reads: list[dict], errors: dict[int, dict[str, str]]) -> list[dict]:
    """Replace the errors with the substitutions. The input reads are not modified."""
    if not errors:
        return reads
    restored = []
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        replacements = {i: tags[tag] for i, tags in errors.items() if (tag := get_tag(midsv_tags, i)) in tags}
        for i, substitution in replacements.items():
            midsv_tags[i] = substitution
        restored.append(read | {"MIDSV": ",".join(midsv_tags)} if replacements else read)
    return restored
