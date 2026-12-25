from __future__ import annotations

from collections import Counter
from collections.abc import Iterable
from itertools import islice

from scipy.stats import binom

from DAJIN2.utils.midsv_handler import convert_midsvs_to_sequence, is_n_tag

"""
Sequencing errors at a substituted base hide the substitution, and the reads would be reported as another allele.

Their frequency cannot be estimated from the control, which does not have the substitution. In particular, a base is
frequently lost when the substitution creates a homopolymer (e.g. GTC -> GGC).
Reads with the same base as the control can be derived from the control allele. They are regarded as errors only when
most of the reads have the substitution and the reads are as rare as the same type of errors in the control.
"""

MIN_PERCENT_OF_SUBSTITUTION = 20
MAX_RATIO_OF_DELETIONS = 0.15  # Deletions of the same base can also be induced by genome editing
MAX_PERCENT_OF_OTHER_ERRORS = 3
MIN_RATIO_TO_EXPECTED = 2
MIN_PVALUE_OF_ERRORS = 0.01
MAX_READS_OF_CONTROL = 1000
NUM_FLANKING_BASES = 5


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
    return num_expected * MIN_RATIO_TO_EXPECTED < num_lost < num_substituted * MAX_RATIO_OF_DELETIONS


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
    for locus, (substitution, ratio) in extract_major_substitutions(reads, mutation_loci).items():
        start, end = locus - NUM_FLANKING_BASES, locus + NUM_FLANKING_BASES + 1
        if start < 0 or end > len(sequence):
            continue
        tags_control = [f"={base}" for base in sequence[start:end].upper()]
        tags_major = [*tags_control]
        tags_major[NUM_FLANKING_BASES] = substitution
        lost = sequence[start:locus].upper() + sequence[locus + 1 : end].upper()
        variants = create_tags_with_single_error(tags_major)
        variants_control = create_tags_with_single_error(tags_control)

        sequences = []
        for read in reads:
            tags = read["MIDSV"].split(",")[start:end]
            is_aligned = tags[0] == tags_control[0] and tags[-1] == tags_control[-1]
            sequences.append(convert_midsvs_to_sequence(tags) if is_aligned else "")
        counts = Counter(sequences)
        num_reads = len(reads) - counts[""]
        num_substituted = round(num_reads * ratio)

        realigned = {seq: tags for seq, tags in variants.items() if seq not in variants_control}
        # These sequences can also be derived from the control allele by a single error
        if ratio > 0.5:
            realigned |= {
                seq: tags
                for seq, tags in variants.items()
                if seq in variants_control
                and seq not in {lost, "".join(tag[1] for tag in tags_control)}
                and counts[seq] / max(1, num_reads) * 100 < MAX_PERCENT_OF_OTHER_ERRORS
            }
        num_others = num_reads - num_substituted - counts[lost]
        if is_loss_of_substituted_base(
            counts[lost], num_substituted, num_others, locus, sequence.upper(), count_control
        ):
            realigned[lost] = tags_major

        reads_realigned = []
        for read, seq in zip(reads, sequences):
            if seq in realigned:
                tags = read["MIDSV"].split(",")
                tags[start:end] = realigned[seq]
                read = read | {"MIDSV": ",".join(tags)}
            reads_realigned.append(read)
        reads = reads_realigned
    return reads


def calc_substitution_error_rates(midsvs_control: Iterable[str]) -> dict[str, float]:
    """Return how frequently each type of substitutions (e.g. `*GT`) is found in the control."""
    counts = Counter()
    for midsv in islice(midsvs_control, MAX_READS_OF_CONTROL):
        counts.update(midsv.split(","))
    coverages = Counter()
    for tag, count in counts.items():
        if tag[0] in "=*":
            coverages[tag[1]] += count
    return {tag: count / coverages[tag[1]] for tag, count in counts.items() if tag[0] == "*"}


def extract_reversions(
    reads: list[dict], mutation_loci: list[set[str]], error_rates: dict[str, float]
) -> dict[int, dict[str, str]]:
    """
    Extract substitutions of most of the reads that are misread as the same base as the control.

    The rate of the errors varies between loci, so that twice the average rate is allowed.
    """
    counts = {i: Counter() for i, mutations in enumerate(mutation_loci) if "*" in mutations}
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        for i, count in counts.items():
            count[midsv_tags[i]] += 1

    reversions = {}
    for i, count in counts.items():
        tag, num_reads = max(count.items(), key=lambda x: (x[1], x[0]))
        if not tag.startswith("*") or num_reads <= sum(count.values()) / 2:
            continue
        original, substituted = tag[1], tag[2]
        num_original = count[f"={original}"]
        rate = min(1, error_rates.get(f"*{substituted}{original}", 0) * MIN_RATIO_TO_EXPECTED)
        if num_original and binom.sf(num_original - 1, num_original + num_reads, rate) > MIN_PVALUE_OF_ERRORS:
            reversions[i] = {f"={original}": tag}
    return reversions


def restore_reversions(reads: list[dict], reversions: dict[int, dict[str, str]]) -> list[dict]:
    """
    Replace the misread bases with the substitutions. The input reads are not modified.

    Reads without any of the substitutions are derived from the control allele when there are two or more substitutions,
    because errors rarely occur at all of them.
    """
    restored = []
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        replacements = {i: tags[midsv_tags[i]] for i, tags in reversions.items() if midsv_tags[i] in tags}
        has_substitution = any(midsv_tags[i] in tags.values() for i, tags in reversions.items())
        if not replacements or (len(reversions) > 1 and not has_substitution):
            restored.append(read)
            continue
        for i, substitution in replacements.items():
            midsv_tags[i] = substitution
        restored.append(read | {"MIDSV": ",".join(midsv_tags)})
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
