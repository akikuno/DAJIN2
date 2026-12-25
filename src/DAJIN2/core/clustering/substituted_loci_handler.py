from __future__ import annotations

import re
from collections import Counter
from collections.abc import Iterable

from scipy.stats import binom

from DAJIN2.utils.midsv_handler import convert_midsvs_to_sequence, is_n_tag

"""
Sequencing errors at a substituted base hide the substitution, and the reads would be reported as another allele.

Their frequency cannot be estimated from the control, which does not have the substitution. In particular, a base is
frequently lost when the substitution creates a homopolymer (e.g. GTC -> GGC).
Reads with the same base as the control can be derived from the control allele. They are regarded as errors only when
most of the reads have the substitution and the reads are as rare as the same type of errors in the control.

Mutations supported by more reads than expected from errors are retained, because they can be true minor alleles.
"""

MIN_PERCENT_OF_SUBSTITUTION = 20
# Deletions of the same base can also be induced by genome editing
MAX_RATIO_OF_DELETIONS = 0.05
MAX_RATIO_OF_DELETIONS_IN_HOMOPOLYMER = 0.15  # When the substitution creates a homopolymer
MAX_PERCENT_OF_OTHER_ERRORS = 3
MIN_RATIO_TO_EXPECTED = 2
MIN_PVALUE_OF_ERRORS = 0.01
MIN_PERCENT_OF_VARIANTS_IN_CONTROL = 10
NUM_FLANKING_BASES = 5


def get_tag(midsv_tags: list[str], i: int) -> str:
    """Return `-` for the deletion of a single base, which is not a part of a longer deletion."""
    tag = midsv_tags[i]
    if tag.startswith("-") and not any(
        neighbor.startswith("-") for neighbor in midsv_tags[max(0, i - 1) : i] + midsv_tags[i + 1 : i + 2]
    ):
        return "-"
    return tag


def get_max_ratio_of_deletions(substitution: str, locus: int, sequence: str) -> float:
    neighbors = sequence[max(0, locus - 1) : locus] + sequence[locus + 1 : locus + 2]
    is_homopolymer = substitution[-1] in neighbors.upper()
    return MAX_RATIO_OF_DELETIONS_IN_HOMOPOLYMER if is_homopolymer else MAX_RATIO_OF_DELETIONS


def find_errors(
    count: Counter, num_deletions_control: int, coverage_control: int, locus: int, sequence: str
) -> dict[str, str]:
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
    is_minor = count["-"] < count[substitution] * get_max_ratio_of_deletions(substitution, locus, sequence)
    if is_minor and count["-"] > num_expected * MIN_RATIO_TO_EXPECTED:
        errors.add("-")

    # Other bases are derived from the reads with the substitution when most of the reads have it
    others = [tag for tag in substitutions if tag != substitution] if count[substitution] > coverage / 2 else []
    insertions = [tag for tag in count if tag.startswith("+") and tag.endswith(f"|{substitution}")]
    errors |= {tag for tag in others + insertions if count[tag] / coverage * 100 < MAX_PERCENT_OF_OTHER_ERRORS}
    return dict.fromkeys(errors, substitution)


def extract_errors_at_substitutions(
    reads: list[dict], mutation_loci: list[set[str]], count_control: dict[str, list[int]], sequence: str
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
        errors[i] = find_errors(count, count_control["-"][i], coverage_control, i, sequence)
    return {i: tags for i, tags in errors.items() if tags}


def extract_major_substitutions(reads: list[dict], mutation_loci: list[set[str]]) -> dict[int, tuple[str, float]]:
    """Return {locus: (the most frequent substitution, its ratio in the reads)}."""
    counts = {i: Counter() for i, mutations in enumerate(mutation_loci) if "*" in mutations}
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        for i, count in counts.items():
            if not is_n_tag(midsv_tags[i]):
                count[midsv_tags[i]] += 1
    substitutions = {}
    for i, count in counts.items():
        candidates = [tag for tag in count if tag.startswith("*")]
        if candidates:
            substitution = max(candidates, key=lambda tag: (count[tag], tag))
            ratio = count[substitution] / sum(count.values())
            if ratio * 100 >= MIN_PERCENT_OF_SUBSTITUTION:
                substitutions[i] = (substitution, ratio)
    return substitutions


def create_tags_with_single_error(tags: list[str]) -> dict[str, list[str]]:
    """Return {sequence: tags} for the tags with an additional deletion or insertion of a single base."""
    variants = {}
    for i in range(1, len(tags) - 1):
        for tag in (f"-{tags[i][1]}", *(f"+{base}|{tags[i]}" for base in "ACGT")):
            variant = [*tags[:i], tag, *tags[i + 1 :]]
            # Errors at the first base are used when they lead to the same sequence (e.g. in homopolymers)
            variants.setdefault(convert_midsvs_to_sequence(variant), variant)
    return variants


def is_loss_of_substituted_base(
    num_lost: int,
    num_substituted: int,
    num_others: int,
    substitution: str,
    locus: int,
    sequence: str,
    count_control: dict[str, list[int]],
) -> bool:
    """Reads without the substitution are expected to lose a base of the homopolymer as frequently as the control."""
    start, end = locus, locus + 1
    while start > 0 and sequence[start - 1] == sequence[locus]:
        start -= 1
    while end < len(sequence) and sequence[end] == sequence[locus]:
        end += 1
    coverage_control = sum(count_control[mutation][locus] for mutation in ("=", "+", "-", "*"))
    num_expected = num_others * sum(count_control["-"][start:end]) / max(1, coverage_control)
    max_ratio = get_max_ratio_of_deletions(substitution, locus, sequence)
    return num_expected * MIN_RATIO_TO_EXPECTED < num_lost < num_substituted * max_ratio


def find_realignments(
    counts: Counter, substitution: str, ratio: float, locus: int, count_control: dict[str, list[int]], sequence: str
) -> dict[str, list[str]]:
    """Return {sequence around the substitution: MIDSV tags that contain the substitution}."""
    start, end = locus - NUM_FLANKING_BASES, locus + NUM_FLANKING_BASES + 1
    tags_control = [f"={base}" for base in sequence[start:end]]
    tags_major = [*tags_control]
    tags_major[NUM_FLANKING_BASES] = substitution
    lost = sequence[start:locus] + sequence[locus + 1 : end]
    variants_control = create_tags_with_single_error(tags_control)
    num_reads = sum(counts.values())

    realignments = {}
    for seq, tags in create_tags_with_single_error(tags_major).items():
        # Frequent sequences can be true alleles
        if seq in {lost, sequence[start:end]} or counts[seq] / num_reads * 100 >= MAX_PERCENT_OF_OTHER_ERRORS:
            continue
        # Some sequences can also be derived from the control allele by a single error
        if seq not in variants_control or ratio > 0.5:
            realignments[seq] = tags

    num_substituted = round(num_reads * ratio)
    num_others = num_reads - num_substituted - counts[lost]
    if is_loss_of_substituted_base(
        counts[lost], num_substituted, num_others, substitution, locus, sequence, count_control
    ):
        realignments[lost] = tags_major
    return realignments


def extract_aligned_sequence(midsv_tags: list[str], locus: int, sequence: str) -> str:
    """Return the sequence of the read around the locus. It is empty when its ends are not aligned to the allele."""
    start, end = locus - NUM_FLANKING_BASES, locus + NUM_FLANKING_BASES + 1
    if midsv_tags[start] != f"={sequence[start]}" or midsv_tags[end - 1] != f"={sequence[end - 1]}":
        return ""
    return convert_midsvs_to_sequence(midsv_tags[start:end])


def realign_around_substitutions(
    reads: list[dict], mutation_loci: list[set[str]], count_control: dict[str, list[int]], sequence: str
) -> list[dict]:
    """
    Align the reads that have a major substitution and another error next to it.

    The substitution can disappear from the alignment. For example, when the control is TTA and the allele is TGA, reads
    that lost G are aligned as a deletion of one of the two T. When the control is AGGC and the allele is ATGC, reads that
    lost G are aligned as a deletion of the first G and a substitution of the second G.
    The input reads are not modified.
    """
    sequence = sequence.upper()
    substitutions = {
        locus: value
        for locus, value in extract_major_substitutions(reads, mutation_loci).items()
        if NUM_FLANKING_BASES <= locus < len(sequence) - NUM_FLANKING_BASES
    }
    if not substitutions:
        return reads

    counts = {locus: Counter() for locus in substitutions}
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        for locus, count in counts.items():
            count[extract_aligned_sequence(midsv_tags, locus, sequence)] += 1

    realignments = {}
    for locus, (substitution, ratio) in substitutions.items():
        del counts[locus][""]
        if counts[locus]:
            realignments[locus] = find_realignments(counts[locus], substitution, ratio, locus, count_control, sequence)

    realigned = []
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        is_realigned = False
        for locus, tags_by_sequence in realignments.items():
            tags = tags_by_sequence.get(extract_aligned_sequence(midsv_tags, locus, sequence))
            if tags:
                midsv_tags[locus - NUM_FLANKING_BASES : locus + NUM_FLANKING_BASES + 1] = tags
                is_realigned = True
        realigned.append(read | {"MIDSV": ",".join(midsv_tags)} if is_realigned else read)
    return realigned


def calc_substitution_error_rates(
    midsvs_control: Iterable[str], count_control: dict[str, list[int]], sequence_control: str
) -> dict[str, float]:
    """
    Return how frequently each type of substitutions (e.g. `*GT`) is found in the control.

    The reads must be aligned to the control allele, because the differences in the designs of alleles are not errors.
    Loci where the control sample itself has a variant are not included.
    """
    variants = set()
    coverages = Counter()
    for i, (base, matches, substituted) in enumerate(
        zip(sequence_control.upper(), count_control["="], count_control["*"])
    ):
        if substituted * 100 >= (matches + substituted) * MIN_PERCENT_OF_VARIANTS_IN_CONTROL:
            variants.add(i)
        else:
            coverages[base] += matches + substituted
    counts = Counter()
    for midsv in midsvs_control:
        counts.update(re.findall(r"\*[ACGT]{2}", midsv))
        if variants:
            midsv_tags = midsv.split(",")
            counts.subtract(tag for i in variants for tag in re.findall(r"\*[ACGT]{2}", midsv_tags[i]))
    return {tag: count / coverages[tag[1]] for tag, count in counts.items() if count > 0 and coverages[tag[1]]}


def restore_reversions(reads: list[dict], mutation_loci: list[set[str]], error_rates: dict[str, float]) -> list[dict]:
    """
    Replace the bases misread as those of the control with the substitutions that most of the reads have.

    The rate of the errors varies between loci, so that twice the average rate is allowed.
    Reads that lack two or more of the substitutions are not modified, because errors rarely occur at both of them.
    The input reads are not modified.
    """
    substitutions = {
        locus: substitution
        for locus, (substitution, ratio) in extract_major_substitutions(reads, mutation_loci).items()
        if ratio > 0.5
    }
    if not substitutions:
        return reads

    loci_by_read = []
    num_substituted, num_original = Counter(), Counter()
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        loci = [i for i, substitution in substitutions.items() if midsv_tags[i] == f"={substitution[1]}"]
        num_substituted.update(i for i, substitution in substitutions.items() if midsv_tags[i] == substitution)
        num_original.update(loci)
        loci_by_read.append(loci)

    reversions = set()
    for i, substitution in substitutions.items():
        rate = min(1, error_rates.get(f"*{substitution[2]}{substitution[1]}", 0) * MIN_RATIO_TO_EXPECTED)
        num_reads = num_original[i] + num_substituted[i]
        if num_original[i] and binom.sf(num_original[i] - 1, num_reads, rate) > MIN_PVALUE_OF_ERRORS:
            reversions.add(i)

    restored = []
    for read, loci in zip(reads, loci_by_read):
        if len(loci) == 1 and loci[0] in reversions:
            midsv_tags = read["MIDSV"].split(",")
            midsv_tags[loci[0]] = substitutions[loci[0]]
            read = read | {"MIDSV": ",".join(midsv_tags)}
        restored.append(read)
    return restored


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
