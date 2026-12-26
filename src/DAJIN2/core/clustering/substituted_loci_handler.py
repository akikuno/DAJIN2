from __future__ import annotations

import math
import re
from collections import Counter, defaultdict
from collections.abc import Iterable

from DAJIN2.core.clustering.homopolymer_error_handler import estimate_loss_rate, is_explained_by_errors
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
MAX_PERCENT_OF_OTHER_ERRORS = 3
MIN_RATIO_TO_EXPECTED = 2
MIN_ERROR_RATE = 0.005  # Rarer alleles are not reported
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


def is_loss_of_substituted_base(
    num_lost: int,
    num_substituted: int,
    num_expected: float,
    substitution: str,
    locus: int,
    sequence: str,
    loss_rates: dict[tuple[str, int], list[float]],
) -> bool:
    """
    Return True when the deletion of the substituted base is explained by sequencing errors.

    `num_expected` is the number of the deletions in the reads without the substitution, estimated from the control.
    Deletions of the same base can also be induced by genome editing.
    """
    if num_lost <= num_expected * MIN_RATIO_TO_EXPECTED:
        return False
    base = substitution[-1]
    start, end = locus, locus + 1
    while start > 0 and sequence[start - 1].upper() == base:
        start -= 1
    while end < len(sequence) and sequence[end].upper() == base:
        end += 1
    num_errors = round(num_lost - num_expected)
    loss_rate = max(MIN_ERROR_RATE, estimate_loss_rate(loss_rates, base, end - start))
    return is_explained_by_errors(num_errors, num_errors + num_substituted, loss_rate)


def find_errors(
    count: Counter,
    rate_deletions_control: float,
    locus: int,
    sequence: str,
    error_rates: dict[str, float],
    loss_rates: dict[tuple[str, int], list[float]],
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
    num_expected = (coverage - count["-"] - count[substitution]) * rate_deletions_control
    if is_loss_of_substituted_base(
        count["-"], count[substitution], num_expected, substitution, locus, sequence, loss_rates
    ):
        errors.add("-")

    # Other bases are derived from the reads with the substitution when most of the reads have it
    others = [tag for tag in substitutions if tag != substitution] if count[substitution] > coverage / 2 else []
    for tag in others:
        error_rate = max(MIN_ERROR_RATE, error_rates.get(f"*{substitution[-1]}{tag[-1]}", 0) * MIN_RATIO_TO_EXPECTED)
        if is_explained_by_errors(count[tag], count[tag] + count[substitution], error_rate):
            errors.add(tag)
    insertions = [tag for tag in count if tag.startswith("+") and tag.endswith(f"|{substitution}")]
    errors |= {tag for tag in insertions if count[tag] / coverage * 100 < MAX_PERCENT_OF_OTHER_ERRORS}
    return dict.fromkeys(errors, substitution)


def extract_errors_at_substitutions(
    reads: list[dict],
    mutation_loci: list[set[str]],
    count_control: dict[str, list[int]],
    sequence: str,
    error_rates: dict[str, float],
    loss_rates: dict[tuple[str, int], list[float]],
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
        rate_deletions_control = count_control["-"][i] / max(1, coverage_control)
        errors[i] = find_errors(count, rate_deletions_control, i, sequence, error_rates, loss_rates)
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


def calc_loss_rate_of_homopolymer(locus: int, sequence: str, count_control: dict[str, list[int]]) -> float:
    """Return how frequently the control loses a base of the homopolymer that contains the locus."""
    start, end = locus, locus + 1
    while start > 0 and sequence[start - 1] == sequence[locus]:
        start -= 1
    while end < len(sequence) and sequence[end] == sequence[locus]:
        end += 1
    coverage_control = sum(count_control[mutation][locus] for mutation in ("=", "+", "-", "*"))
    return sum(count_control["-"][start:end]) / max(1, coverage_control)


def is_loss_next_to_substitution(
    tags: list[str],
    tags_major: list[str],
    num_errors: int,
    num_substituted: int,
    loss_rates: dict[tuple[str, int], list[float]],
) -> bool:
    """Return True when the additional mutation is a deletion as rare as sequencing errors in homopolymers."""
    position = next(i for i, (tag, tag_major) in enumerate(zip(tags, tags_major)) if tag != tag_major)
    if not tags[position].startswith("-"):
        return False
    base = tags[position][1]
    bases = [tag[-1] for tag in tags_major]
    start = end = position
    while start > 0 and bases[start - 1] == base:
        start -= 1
    while end < len(bases) and bases[end] == base:
        end += 1
    loss_rate = max(MIN_ERROR_RATE, estimate_loss_rate(loss_rates, base, end - start))
    return is_explained_by_errors(num_errors, num_errors + num_substituted, loss_rate)


def find_realignments(
    counts: Counter,
    substitution: str,
    ratio: float,
    locus: int,
    count_control: dict[str, list[int]],
    sequence: str,
    loss_rates: dict[tuple[str, int], list[float]],
) -> dict[str, list[str]]:
    """Return {sequence around the substitution: MIDSV tags that contain the substitution}."""
    start, end = locus - NUM_FLANKING_BASES, locus + NUM_FLANKING_BASES + 1
    tags_control = [f"={base}" for base in sequence[start:end]]
    tags_major = [*tags_control]
    tags_major[NUM_FLANKING_BASES] = substitution
    lost = sequence[start:locus] + sequence[locus + 1 : end]
    variants_control = create_tags_with_single_error(tags_control)
    num_reads = sum(counts.values())
    num_substituted = round(num_reads * ratio)

    realignments = {}
    for seq, tags in create_tags_with_single_error(tags_major).items():
        if seq in {lost, sequence[start:end]}:
            continue
        # Frequent sequences can be true alleles. Their mutations have been detected at the loci before the realignment
        if counts[seq] / num_reads * 100 >= MAX_PERCENT_OF_OTHER_ERRORS and (
            seq in variants_control
            or not is_loss_next_to_substitution(tags, tags_major, counts[seq], num_substituted, loss_rates)
        ):
            continue
        # Some sequences can also be derived from the control allele by a single error
        if seq not in variants_control or ratio > 0.5:
            realignments[seq] = tags

    num_others = num_reads - num_substituted - counts[lost]
    num_expected = num_others * calc_loss_rate_of_homopolymer(locus, sequence, count_control)
    if is_loss_of_substituted_base(
        counts[lost], num_substituted, num_expected, substitution, locus, sequence, loss_rates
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
    reads: list[dict],
    mutation_loci: list[set[str]],
    count_control: dict[str, list[int]],
    sequence: str,
    loss_rates: dict[tuple[str, int], list[float]],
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
            realignments[locus] = find_realignments(
                counts[locus], substitution, ratio, locus, count_control, sequence, loss_rates
            )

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


def find_reads_without_substitutions(reads: list[dict], mutation_loci: list[set[str]]) -> list[set[int]]:
    """
    Return the loci at which each read has the original bases instead of two or more of the major substitutions.

    Errors rarely occur at two substitutions. The original bases next to an insertion or a deletion that other reads do
    not have are not included, because the substituted bases can be aligned to them.
    """
    substitutions = extract_major_substitutions(reads, mutation_loci)
    if len(substitutions) < 2:
        return [set() for _ in reads]

    neighbors = {
        i: range(max(0, i - NUM_FLANKING_BASES), min(len(mutation_loci), i + NUM_FLANKING_BASES + 1))
        for i in substitutions
    }
    counts_indels = Counter()
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        counts_indels.update({i for loci in neighbors.values() for i in loci if midsv_tags[i][0] in "+-"})
    major_indels = {i for i, n in counts_indels.items() if n / len(reads) * 100 >= MIN_PERCENT_OF_SUBSTITUTION}

    loci_by_read = []
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        loci = {
            i
            for i, (substitution, _) in substitutions.items()
            if midsv_tags[i] == f"={substitution[1]}"
            and not any(midsv_tags[j][0] in "+-" and j not in major_indels for j in neighbors[i])
        }
        loci_by_read.append(loci if len(loci) >= 2 else set())
    return loci_by_read


def restore_reversions(
    reads: list[dict], mutation_loci: list[set[str]], error_rates: dict[str, float], loci_corrected: set[int]
) -> list[dict]:
    """
    Replace the bases misread as those of the control with the substitutions that most of the reads have.

    Reads that have the original bases at a set of the substitutions can be derived from the reads that differ from them
    only at one of these loci. The errors expected from all such groups of reads are summed up. Thus, reads that lack two
    linked substitutions are not modified, because reads that lack only one of them are too rare to produce the former by
    a single error. Only reads with the substitution itself are counted, because other bases and unread bases (N) do not
    become the original base by the same error. Loci with such bases are not compared.
    The rate of the errors varies between loci, so that twice the average rate is allowed.
    `loci_corrected` have already been corrected together with other mutations.
    The input reads are not modified.
    """
    substitutions = extract_major_substitutions(reads, mutation_loci)
    loci = sorted(substitutions)
    # The k-th bit from the lowest is 1 when the read has the original base at the k-th locus.
    # The bits of the substitutions follow those of the original bases. Neither is 1 when the read has other bases.
    num_loci = len(loci)
    states_by_read = []
    for read in reads:
        midsv_tags = read["MIDSV"].split(",")
        states = 0
        for k, i in enumerate(loci):
            if midsv_tags[i] == substitutions[i][0]:
                states |= 1 << (num_loci + k)
            elif midsv_tags[i] == f"={substitutions[i][0][1]}":
                states |= 1 << k
        states_by_read.append(states)
    counts = Counter(states_by_read)

    error_rates_by_index = {}
    for k, i in enumerate(loci):
        substitution, ratio = substitutions[i]
        error_rate = error_rates.get(f"*{substitution[2]}{substitution[1]}", 0) * MIN_RATIO_TO_EXPECTED
        if ratio > 0.5 and i not in loci_corrected and error_rate:
            error_rates_by_index[k] = error_rate

    # The reads with the same compared loci are evaluated together, so that only one table of counts is in memory
    states_by_compared_loci = defaultdict(list)
    for states in counts:
        if any(states >> k & 1 for k in error_rates_by_index):
            compared = (states | states >> num_loci) & ((1 << num_loci) - 1)
            states_by_compared_loci[compared | compared << num_loci].append(states)

    reversions = {}
    for compared, group in states_by_compared_loci.items():
        counts_compared = Counter()
        for states, count in counts.items():
            counts_compared[states & compared] += count
        for states in group:
            parents = {}
            for k, error_rate in error_rates_by_index.items():
                if states >> k & 1:
                    num_parents = counts_compared[states ^ (1 << k) ^ (1 << (num_loci + k))]
                    if num_parents:
                        parents[loci[k]] = (num_parents * error_rate, num_parents)
            if not parents:
                continue
            num_original = counts_compared[states]
            num_expected = sum(expected for expected, _ in parents.values())
            num_parents = sum(num for _, num in parents.values())
            max_expected = max(expected for expected, _ in parents.values())
            most_probable = [i for i, (expected, _) in parents.items() if math.isclose(expected, max_expected)]
            # The group from which the reads are derived is unknown when two groups are equally probable
            if (
                len(most_probable) == 1
                and num_original < num_parents
                and is_explained_by_errors(num_original, num_original + num_parents, num_expected / num_parents)
            ):
                reversions[states] = most_probable[0]

    restored = []
    for read, states in zip(reads, states_by_read):
        if states in reversions:
            locus = reversions[states]
            midsv_tags = read["MIDSV"].split(",")
            midsv_tags[locus] = substitutions[locus][0]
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
