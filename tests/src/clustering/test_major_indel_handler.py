from __future__ import annotations

from collections import Counter
from collections.abc import Iterable

import pytest

from DAJIN2.core.clustering.major_indel_handler import (
    correct_errors_around_major_mutations,
    extract_larger_mutations,
    extract_regions,
    find_misread_homopolymer,
    find_replacements,
)

CONTROL = "GATCAGGCTAAGCTTACGTCAGTACCGGATACTGACTGCA"
LENGTH = len(CONTROL)
LOSS_RATES = {(base, length): [0.1] * 10 for base in "ACGT" for length in (3, 4)}
COUNT_CONTROL = {"=": [100] * LENGTH, "+": [0] * LENGTH, "-": [0] * LENGTH, "*": [0] * LENGTH}


def _tags(changes: dict[int, str]) -> str:
    return ",".join(changes.get(i, f"={base}") for i, base in enumerate(CONTROL))


def _deletions(*loci: int) -> dict[int, str]:
    return {i: f"-{CONTROL[i]}" for i in loci}


def _reads(*patterns: tuple[int, dict[int, str]]) -> list[dict]:
    return [
        {"QNAME": f"{n}_{i}", "MIDSV": _tags(changes)} for n, (num, changes) in enumerate(patterns) for i in range(num)
    ]


def correct_errors(reads: list[dict], loci_reverted: Iterable[set[int]] | None = None) -> list[dict]:
    regions = extract_regions(reads, COUNT_CONTROL)
    loci_reverted = loci_reverted or [set() for _ in reads]
    return correct_errors_around_major_mutations(reads, regions, CONTROL, LOSS_RATES, loci_reverted)


def test_regions_are_limited_to_indels_shared_by_many_reads():
    reads = _reads((50, _deletions(20, 21)), (45, {}), (5, _deletions(5)))
    assert extract_regions(reads, COUNT_CONTROL) == [(10, 32)]

    count_control = COUNT_CONTROL | {"=": [50] * LENGTH, "-": [50] * LENGTH}
    assert extract_regions(reads, count_control) == []


def test_rare_errors_around_a_major_deletion_are_corrected():
    major = _deletions(18, 19, 20)
    divided = _deletions(17, 19, 20) | {21: "*GC"}
    reads = _reads((200, major), (2, divided))
    corrected = correct_errors(reads)

    assert {read["MIDSV"] for read in corrected} == {_tags(major)}
    assert [read["QNAME"] for read in corrected] == [read["QNAME"] for read in reads]
    assert reads[-1]["MIDSV"] == _tags(divided)  # The input is not modified


def test_minor_alleles_and_the_control_sequence_are_kept():
    major = _deletions(18, 19, 20)
    minor = _deletions(18, 19, 20, 21)
    reads = _reads((200, major), (10, minor), (2, {}))
    corrected = correct_errors(reads)
    assert Counter(read["MIDSV"] for read in corrected) == {_tags(major): 200, _tags(minor): 10, _tags({}): 2}


def test_unedited_reads_are_kept_when_they_differ_by_one_base():
    reads = _reads((1, {15: "=N"}), (200, _deletions(18)), (2, {}))
    assert correct_errors(reads) == reads


def test_bases_outside_the_region_are_not_modified():
    reads = _reads((200, _deletions(18)), (2, _deletions(18) | {0: "*GA", LENGTH - 1: "-A"}))
    assert correct_errors(reads) == reads


def test_reads_with_unknown_or_inverted_bases_are_not_modified():
    reads = _reads((200, _deletions(18)), (2, {15: "=N"}), (2, {15: "=a"}))
    assert correct_errors(reads) == reads


def test_reads_without_major_indels_are_returned_as_they_are():
    reads = _reads((95, {}), (5, _deletions(18)))
    assert correct_errors(reads) is reads


def test_lengths_of_homopolymers():
    assert find_misread_homopolymer("GATTTC", "GATTTTC") == ("T", 4)
    assert find_misread_homopolymer("GATTTTC", "GATTTC") is None  # Insertions are rare
    assert find_misread_homopolymer("GATTC", "GATC") is None  # TT is not derived from three or more bases
    assert find_misread_homopolymer("GATTC", "GATTTTC") is None
    assert find_misread_homopolymer("GACTTTC", "GATTTTC") is None


def test_frequent_changes_in_homopolymers_are_kept_when_they_are_rare_in_the_control():
    counts = Counter({"GATTTTCA": 500, "GATTTCA": 60})
    assert find_replacements(counts, "GACA", LOSS_RATES) == {"GATTTCA": "GATTTTCA"}
    loss_rates = {("T", 4): [0.03] * 10}
    assert find_replacements(counts, "GACA", loss_rates) == {}


def test_minor_alleles_with_a_longer_homopolymer_are_kept():
    counts = Counter({"GATTTTCA": 500, "GATTTTTCA": 40})
    assert find_replacements(counts, "GACA", LOSS_RATES) == {}
    counts = Counter({"GATTTTCA": 500, "GATTTTTCA": 10})
    assert find_replacements(counts, "GACA", LOSS_RATES) == {"GATTTTTCA": "GATTTTCA"}


def test_replacements_depend_on_the_frequency_and_the_distance():
    counts = Counter({"GATTTTCA": 500, "GATTTCA": 60, "GATTTTGA": 60, "GATTTTTA": 10, "GATGGGGA": 1, "GATTTCC": 1})
    replacements = find_replacements(counts, "GACA", LOSS_RATES)
    # The shorter homopolymer is an error even if it is frequent, and is not used as a destination
    assert replacements == {"GATTTCA": "GATTTTCA", "GATTTTTA": "GATTTTCA", "GATTTCC": "GATTTTCA"}


def test_sequences_equally_similar_to_two_alleles_are_kept():
    counts = Counter({"GACA": 100, "GATA": 100, "GAGA": 1})
    assert find_replacements(counts, "GAAA", LOSS_RATES) == {}


def test_sequences_that_share_a_supported_mutation_are_kept():
    """Reads of a minor allele can have different errors, so that each sequence is infrequent."""
    major, minor = "GACATCAGCTGA", "GACATGAGCTGA"
    errors = [minor[:i] + "T" + minor[i + 1 :] for i in (0, 1, 2, 8, 11)]
    counts = Counter({major: 900} | dict.fromkeys(errors, 18))
    assert find_replacements(counts, "GACA", LOSS_RATES) == {}
    counts = Counter({major: 900} | dict.fromkeys(errors, 2))
    assert find_replacements(counts, "GACA", LOSS_RATES) == dict.fromkeys(errors, major)


def test_minor_alleles_with_diverse_errors_are_kept():
    major, minor = _deletions(18, 19, 20), _deletions(18, 19, 20) | {23: "*AC"}
    errors = [minor | {i: f"-{CONTROL[i]}"} for i in (11, 14, 27, 29, 30)]
    reads = _reads((180, major), *((4, changes) for changes in errors))
    assert correct_errors(reads) == reads


def test_regions_include_substitutions_only_when_they_are_close_to_each_other():
    assert extract_regions(_reads((100, {20: "*TA", 21: "*CG"})), COUNT_CONTROL) == [(10, 32)]
    assert extract_regions(_reads((100, {15: "*AT", 25: "*CG"})), COUNT_CONTROL) == [(5, 36)]
    assert extract_regions(_reads((100, {15: "*AT", 26: "*CG"})), COUNT_CONTROL) == []
    assert extract_regions(_reads((90, {20: "*TA"}), (10, {20: "*TA", 21: "*CG"})), COUNT_CONTROL) == []


def test_errors_at_substitutions_of_a_codon_are_corrected():
    codon = {18: "*TG", 19: "*CA", 20: "*AC"}
    lost = {18: "*TA", 19: "=C", 20: "-A"}  # A base of the substituted codon is lost
    partial = {18: "*TG", 19: "*CA"}
    reads = _reads((180, codon), (4, lost), (2, {}))
    corrected = correct_errors(reads)
    assert Counter(read["MIDSV"] for read in corrected) == {_tags(codon): 184, _tags({}): 2}
    # Frequent alleles with a part of the substitutions are kept
    reads = _reads((180, codon), (20, partial))
    assert correct_errors(reads) == reads


def test_reads_that_lack_two_substitutions_are_not_corrected():
    codon = {18: "*TG", 19: "*CA", 20: "*AC"}
    lacking = {20: "*AC"}
    reads = _reads((200, codon), (4, lacking))
    assert {read["MIDSV"] for read in correct_errors(reads)} == {_tags(codon)}
    loci_reverted = [set()] * 200 + [{18, 19}] * 4
    assert correct_errors(reads, loci_reverted) == reads
    # The other errors in the reads are corrected
    reads = _reads((200, codon), (4, codon | {14: "*TA"}))
    assert {read["MIDSV"] for read in correct_errors(reads, [set()] * 200 + [{0, 1}] * 4)} == {_tags(codon)}


def test_frequent_sequences_are_counted_as_reads_with_the_mutation():
    """The minor allele without other errors is frequent, whereas its reads with other errors are not."""
    major, minor = "GACATCAGCTGA", "GACATGAGCTGA"
    errors = [minor[:i] + "T" + minor[i + 1 :] for i in (0, 1, 2, 8, 11)]
    counts = Counter({major: 900, minor: 28} | dict.fromkeys(errors, 6))
    replacements = find_replacements(counts, "GACA", LOSS_RATES)
    assert major not in replacements.values()


@pytest.mark.parametrize("step", [1, -1])
def test_deletions_in_a_homopolymer_are_the_same_mutation(step):
    """The deleted base is aligned to different positions when the reads have another error next to the homopolymer."""
    major = "CTTTCCCTACTGTGCATACT"
    counts = {major: 180, "CTTTCCTACTGTGCATACT": 12, "CATTCCTACTGTGCATACT": 4, "CGTTCCTACTGTGCATACT": 4}
    counts = Counter({sequence[::step]: count for sequence, count in counts.items()})
    assert find_replacements(counts, "GACA", {("C", 3): [0.01] * 10}) == {}


def test_reads_with_two_other_errors_are_counted_as_reads_with_the_mutation():
    major, minor = "GACATCAGCTGATTCGCATGA", "GACATCAGCTTATTCGCATGA"
    errors = [minor[:i] + "T" + minor[i + 1 :] for i in (0, 1, 2, 5, 6)]
    errors_two = [error[:-1] + base for error in errors for base in "CG"]
    counts = Counter({major: 900} | dict.fromkeys(errors, 4) | dict.fromkeys(errors_two, 4))
    assert find_replacements(counts, "GACA", LOSS_RATES) == {}


def test_reads_with_and_without_the_mutation_are_counted_with_other_errors():
    """The ratio is overestimated when only the reads without the mutation must have no other errors."""
    major, error = "GACATCAGCTGATTCGCATGA", "GACATCAGCTTATTCGCATGA"
    positions = (0, 1, 2, 5, 6)
    counts = Counter({major: 500, error: 14} | {error[:i] + "T" + error[i + 1 :]: 4 for i in positions})
    counts |= Counter({major[:i] + "T" + major[i + 1 :]: 14 for i in (0, 2, 5, 6)})
    counts |= Counter({major[:i] + "G" + major[i + 1 :]: 14 for i in range(1, 21) if major[i] != "G"})
    assert find_replacements(counts, "GACA", LOSS_RATES) == dict.fromkeys(set(counts) - {major}, major)


@pytest.mark.parametrize("num_control", [0, 600])
def test_reads_of_the_control_allele_are_not_counted_as_reads_without_the_mutation(num_control):
    """The control allele differs from the major allele by a 1-base deletion, and the minor allele has one more mutation."""
    control = "TGCATCGACTACGTCAGTGACTAGC"
    major = control[:12] + control[13:]
    minor = major[:16] + "A" + major[17:]
    positions = (1, 2, 3, 5, 7, 20, 21)
    errors = [minor[:i] + ("T" if minor[i] != "T" else "G") + minor[i + 1 :] for i in positions]
    counts = Counter({major: 370} | dict.fromkeys(errors, 4))
    counts += Counter({control: num_control})
    counts += Counter({control[:16] + "C" + control[17:]: 4 * bool(num_control)})  # An error in the control allele
    assert not set(find_replacements(counts, control, LOSS_RATES)) & set(errors)


@pytest.mark.parametrize("num_errors", [0, 2])
def test_reads_of_another_major_allele_without_errors_are_not_counted(num_errors):
    """Whether the reads of another major allele have errors must not affect the minor allele."""
    major = "TGCATCGACTACTCAGTGACTAGC"
    other = major[:8] + "T" + major[9:]
    minor = major[:16] + "A" + major[17:]
    errors = [minor[:i] + ("T" if minor[i] != "T" else "G") + minor[i + 1 :] for i in (1, 2, 3, 5, 20, 21)]
    counts = Counter({major: 320, other: 330 - num_errors} | dict.fromkeys(errors, 5))
    counts += Counter({other[:4] + "G" + other[5:]: num_errors})
    assert not set(find_replacements(counts, "GACA", LOSS_RATES)) & set(errors)


def _add_errors(sequence: str, positions: tuple[int, ...]) -> str:
    return "".join(
        {"A": "C", "C": "A", "G": "T", "T": "G"}[b] if i in positions else b for i, b in enumerate(sequence)
    )


def _create_single_errors(sequence: str, count: int) -> Counter:
    """Each of the substitutions other than those near the homopolymer is found in the same number of reads."""
    positions = [i for i in range(2, len(sequence) - 2) if not 13 <= i <= 24]
    return Counter(
        {sequence[:i] + base + sequence[i + 1 :]: count for i in positions for base in "ACGT" if base != sequence[i]}
    )


LONG_REGION = "CTAGTCCGGCCGTCCTGGGGAGGGCCTTGTTAAGTTTACGC"  # 41 bases


def test_lost_bases_are_evaluated_with_the_reads_that_have_other_errors():
    """The exact sequences are few in a long region, so that their ratio (30 / 117) is higher than the rate by chance."""
    lost = LONG_REGION[:16] + LONG_REGION[17:]
    loss_rates = {("G", 4): [0.12] * 10}
    counts = Counter({LONG_REGION: 117, lost: 30}) + _create_single_errors(LONG_REGION, 3)
    assert find_replacements(counts, "GACA", loss_rates)[lost] == LONG_REGION
    # A true minor allele is also frequent among the reads with other errors
    counts += _create_single_errors(lost, 1)
    assert lost not in find_replacements(counts, "GACA", loss_rates)


def test_reads_with_three_or_more_scattered_errors_are_corrected():
    scattered, block = _add_errors(LONG_REGION, (4, 18, 33)), _add_errors(LONG_REGION, (17, 18, 19))
    counts = Counter({LONG_REGION: 200, scattered: 2, block: 2})
    assert find_replacements(counts, "GACA", LOSS_RATES) == {scattered: LONG_REGION}
    # The reads can be derived from a minor allele that is as similar to them
    counts += Counter({_add_errors(LONG_REGION, (4, 10, 18, 26, 33)): 12})
    assert scattered not in find_replacements(counts, "GACA", LOSS_RATES)


@pytest.mark.parametrize("step", [1, -1])
def test_mutations_scattered_only_in_one_alignment_are_not_corrected(step):
    """The mutated bases are consecutive or scattered depending on the direction of the alignment."""
    major = "GGGTAGCGCTCCCGTTGTTTTCCACTCGTGGCTGGCACCGACAGTTTACTG"
    minor = major.replace("TTCCACT", "ACAGACTA")
    counts = Counter({major[::step]: 486, minor[::step]: 14})
    assert find_replacements(counts, "GACA", LOSS_RATES) == {}


def test_lost_bases_more_frequent_than_the_errors_of_the_control_are_not_corrected():
    """35 reads per 465 are 5% or more, and too frequent when no bases are lost in the control."""
    major = "CTAGTCCGGCAGTCGTTTACGACTGATCAGCTAGCATGCA"
    lost = major[:15] + major[16:]
    errors = [_add_errors(lost, (i,)) for i in (2, 4, 7, 9, 11, 22, 25, 28, 31, 35)]
    counts = Counter({major: 465} | dict.fromkeys(errors, 3) | dict.fromkeys(errors[:5], 4))
    assert counts.total() == 500
    loss_rates = {(base, length): [0.0] * 10 for base in "ACGT" for length in (2, 3)}
    assert find_replacements(counts, "GACA", loss_rates) == {}
    loss_rates[("T", 3)] = [0.07] * 10
    assert find_replacements(counts, "GACA", loss_rates) == dict.fromkeys(errors, major)


def test_reads_of_an_allele_with_a_larger_deletion_are_not_counted_as_lost_bases():
    """The reads with a 3-base deletion are closer to the sequence without one of the bases than to the major sequence."""
    lost, minor = LONG_REGION[:20] + LONG_REGION[21:], LONG_REGION[:20] + LONG_REGION[23:]
    counts = Counter({LONG_REGION: 150, lost: 6, minor: 14}) + _create_single_errors(LONG_REGION, 3)
    counts += _create_single_errors(minor, 1)
    replacements = find_replacements(counts, "GACA", LOSS_RATES)
    assert replacements[lost] == LONG_REGION
    assert minor not in replacements


def test_order_of_sequences_with_the_same_number_of_reads_does_not_affect_the_results():
    """The alphabetical order is reversed when the alleles are reverse complemented."""
    major = "CTAGTCCGGCAGTCGTTACGACTGATCAGCTAGCATGCA"
    minor = _add_errors(major, (15,))
    other = _add_errors(minor, (26,))
    positions = [i for i in range(len(major)) if not 12 <= i <= 28][:15]
    counts = Counter({major: 400, minor: 12, other: 12} | {_add_errors(major, (i,)): 12 for i in positions})
    complement = str.maketrans("ACGT", "TGCA")
    counts_reversed = Counter({s.translate(complement)[::-1]: count for s, count in counts.items()})
    replacements = find_replacements(counts, "GACA", LOSS_RATES)
    replacements_reversed = find_replacements(counts_reversed, "TGTC", LOSS_RATES)
    assert {s.translate(complement)[::-1] for s in replacements} == set(replacements_reversed)


@pytest.mark.parametrize("num_minor", [0, 14, 24, 25])
def test_lost_bases_are_corrected_regardless_of_the_number_of_reads_with_a_larger_deletion(num_minor):
    major = "CTAGTCCGGCAGATTCAGGTACGACTGATCAG"
    lost, minor = major[:14] + major[15:], major[:14] + major[17:]
    counts = Counter({major: 500, lost: 12}) + Counter({minor: num_minor})
    assert find_replacements(counts, "GACA", LOSS_RATES) == {lost: major}


def test_reads_with_a_2base_deletion_are_not_counted_as_lost_bases():
    """The sequence with a 2-base deletion is frequent relative to the one that lost a base, but not independent of it."""
    major = "CTAGTCCGGCAGCTTTTGACGACTGATCAGCTAGCATGCA"
    lost, minor = major[:13] + major[14:], major[:13] + major[15:]
    counts = Counter({major: 139, lost: 13, minor: 6})
    for sequence, num_reads in ((major, 658), (lost, 78), (minor, 59)):
        errors = _create_single_errors(sequence, 1)
        for i, error in enumerate(sorted(errors)):
            counts[error] += num_reads // len(errors) + (i < num_reads % len(errors))
    loss_rates = {("T", 4): [0.115] * 10}
    replacements = find_replacements(counts, "GACA", loss_rates)
    assert replacements[lost] == major
    assert minor not in replacements


@pytest.mark.parametrize("num_larger", [50, 51, 100])
def test_lost_bases_are_corrected_when_there_are_alleles_with_two_larger_deletions(num_larger):
    """The number of reads with the 3-base deletion does not change the evaluation of those that lost a base."""
    major = "CTAGTCCGGCAGATTCAGGTACGACTGATCAG"
    lost, minor, larger = major[:14] + major[15:], major[:13] + major[15:], major[:13] + major[16:]
    counts = Counter({major: 500, lost: 15, minor: 25, larger: num_larger})
    assert find_replacements(counts, "GACA", {("T", 2): [0.03] * 10}) == {lost: major}


@pytest.mark.parametrize("num_larger", [130, 236, 237, 238, 239, 400])
def test_lost_bases_are_corrected_when_a_2base_deletion_can_be_derived_from_a_3base_deletion(num_larger):
    """The reads with the 2-base deletion are not those of the 1-base deletion, whichever allele they are derived from."""
    major = "GATCAGCCTTTTGACGATCAG"
    lost, minor, larger = (major[:8] + major[8 + n :] for n in (1, 2, 3))
    counts = Counter({major: 300, lost: 34, minor: 15, larger: num_larger})
    replacements = find_replacements(counts, "GACA", {("T", 4): [0.0909] * 11})
    assert replacements.get(lost) == major


@pytest.mark.parametrize("num_minor", [5, 6, 7, 8, 9, 15])
@pytest.mark.parametrize("num_errors", [1, 3])
def test_lost_bases_are_corrected_when_a_2base_deletion_is_infrequent_or_has_other_errors(num_minor, num_errors):
    """A 2-base deletion that is a candidate for the correction is not counted as the 1-base deletion either."""
    major = "GATCAGCCTTTTGACGATCAG"
    lost, minor, larger = (major[:8] + major[8 + n :] for n in (1, 2, 3))
    counts = Counter({major: 300, lost: 40 if num_errors == 1 else 34, larger: 238})
    for i in range(num_errors):
        counts[minor if num_errors == 1 else minor[: i + 1] + "T" + minor[i + 2 :]] += num_minor // num_errors
    replacements = find_replacements(counts, "GACA", {("T", 4): [0.0909] * 11})
    assert replacements.get(lost) == major


@pytest.mark.parametrize("minor", ["GATCAGCCTTTACGATCAG", "GATCAGCCTTTAACGATCAG", "GATCAGCTTTGACGATCAG"])
@pytest.mark.parametrize("num_errors", [1, 3])
def test_lost_bases_are_corrected_when_a_larger_mutation_includes_the_adjacent_base(minor, num_errors):
    """The other mutations are deletions of TG and CT, and a deletion of T with a substitution of G."""
    major = "GATCAGCCTTTTGACGATCAG"
    lost, larger = major[:8] + major[9:], major[:8] + major[11:]
    counts = Counter({major: 300, lost: 40 if num_errors == 1 else 34, larger: 238})
    for i in range(num_errors):
        counts[minor if num_errors == 1 else minor[: i + 1] + "T" + minor[i + 2 :]] += (
            8 if num_errors == 1 else 15
        ) // num_errors
    complement = str.maketrans("ACGT", "TGCA")
    counts_reversed = Counter({s.translate(complement)[::-1]: count for s, count in counts.items()})
    replacements = find_replacements(counts, "GACA", {("T", 4): [0.0909] * 11})
    replacements_reversed = find_replacements(counts_reversed, "TGTC", {("A", 4): [0.0909] * 11})
    assert replacements.get(lost) == major
    assert replacements_reversed.get(lost.translate(complement)[::-1]) == major.translate(complement)[::-1]


@pytest.mark.parametrize("other, sequence", [("ACTTTTGA", "ACTTTGA"), ("CTTG", "CTG"), ("TTG", "TG"), ("CTT", "CT")])
def test_extract_larger_mutations(other, sequence):
    complement = str.maketrans("ACGT", "TGCA")
    results = extract_larger_mutations(sequence, other)
    results_reversed = extract_larger_mutations(
        sequence.translate(complement)[::-1], other.translate(complement)[::-1]
    )
    assert set(results) == {s.translate(complement)[::-1] for s in results_reversed}
    assert sequence.replace("T", "", 1) in results
    assert not {sequence, other} & set(results)


def test_replacements_do_not_depend_on_the_order_of_sequences_with_the_same_number_of_reads():
    major = "TACAATCGGCTGAAGATTCCGGTCTTTTATGCTGCTTGTC"
    lost = major.replace("GATTCC", "GATCC")
    minor = lost.replace("CTGAAG", "CTGCAG")
    minor_insertion = minor.replace("CTTTTA", "CTTTTTA")
    counts = {major: 90, lost: 4, minor: 3, minor_insertion: 3}
    loss_rates = {("T", 5): [0.15] * 10, ("T", 2): [0.03] * 10}
    results = [
        find_replacements(Counter(dict(items)), "GACA", loss_rates)
        for items in (counts.items(), reversed(counts.items()))
    ]
    assert results[0] == results[1]
