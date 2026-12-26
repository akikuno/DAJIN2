from __future__ import annotations

import random
from collections import Counter

import pytest

from DAJIN2.core.report import reliability_evaluator


@pytest.mark.parametrize(
    "num_start, num_end, expected",
    [(0, 0, True), (50, 50, True), (51, 0, False), (0, 51, False), (200, 0, False)],
)
def test_is_full_length(num_start, num_end, expected):
    tags = ["=N"] * num_start + ["=A"] * (200 - num_start - num_end) + ["=N"] * num_end
    assert reliability_evaluator.is_full_length(",".join(tags)) is expected


def _reads(label: int, num_reads: int, midsv: str = "=A,=C") -> list[dict]:
    return [{"LABEL": label, "ALLELE": "control", "READNUM": num_reads, "MIDSV": midsv}] * num_reads


def test_evaluate_reliability():
    control = "ACGT" * 10
    substitution = control[:20] + "T" + control[21:]
    cons_sequences = {
        "allele01|control|intact|50%": control,
        "allele02|control|indels|45%": substitution,
        "allele03|control|indels|3%": control[:20] + control[21:],  # A deletion of the substituted base
        "allele04|control|indels|2%": control[:5] + "T" + control[6:],  # Similar only to the control allele
    }
    fragment = ",".join(["=N"] * 60 + ["=A"] * 100)
    result_sample = _reads(1, 100) + _reads(2, 90) + _reads(3, 6) + _reads(4, 3) + _reads(4, 1, fragment)
    result = reliability_evaluator.evaluate_reliability(result_sample, cons_sequences, {"control": control}, [])

    key_error, key_length = "Possible sequencing errors of", "Percent of full-length reads"
    assert {label: r[key_error] for label, r in result.items()} == {
        "Allele01": "",
        "Allele02": "",
        "Allele03": "Allele02",
        "Allele04": "",
    }
    assert {label: r[key_length] for label, r in result.items()} == {
        "Allele01": 100.0,
        "Allele02": 100.0,
        "Allele03": 100.0,
        "Allele04": 75.0,
    }


def _tags(deletion: tuple[int, int] = (0, 0), insertion: tuple[int, int] = (0, 0)) -> list[str]:
    tags = ["=A"] * 400
    start, size = deletion
    tags[start : start + size] = ["-A"] * size
    position, size = insertion
    tags[position] = "+C|" * size + "=A"
    return tags


@pytest.mark.parametrize(
    "read, major_reads, expected",
    [
        (_tags(), _tags(), 0.0),
        (_tags(deletion=(100, 49)), _tags(), 0.0),
        (_tags(deletion=(100, 50)), _tags(), 25.0),
        (_tags(deletion=(100, 100)), _tags(deletion=(110, 100)), 0.0),  # The same deletion
        (_tags(deletion=(100, 100)), _tags(deletion=(250, 100)), 25.0),
        (_tags(insertion=(100, 50)), _tags(), 25.0),
        (_tags(insertion=(100, 60)), _tags(insertion=(105, 60)), 0.0),
        (_tags(insertion=(100, 60)), _tags(insertion=(100, 200)), 25.0),  # Different lengths
        (_tags(), _tags(deletion=(100, 100)), 0.0),
        (["=A"] * 100 + ["=a"] * 60 + ["=A"] * 240, _tags(), 25.0),
    ],
)
def test_calc_percent_of_reads_with_other_large_svs(read, major_reads, expected):
    result_sample = [{"LABEL": 1, "MIDSV": ",".join(tags)} for tags in (read, major_reads, major_reads, major_reads)]
    assert reliability_evaluator.calc_percent_of_reads_with_other_large_svs(result_sample) == {1: expected}


def test_calc_percent_of_reads_with_other_large_svs_does_not_depend_on_the_order_of_reads():
    intact, deletion = ",".join(["=A"] * 200), ",".join(["=A"] * 50 + ["+C|-A"] + ["-A"] * 49 + ["=A"] * 100)
    reads = [{"LABEL": 1, "MIDSV": midsv} for midsv in [intact] * 50 + [deletion] * 51]
    for result_sample in (reads, reads[::-1]):
        assert reliability_evaluator.calc_percent_of_reads_with_other_large_svs(result_sample) == {1: 0}


def test_calc_percent_of_reads_with_other_large_svs_when_all_mutations_are_diverse():
    result_sample = [{"LABEL": 1, "MIDSV": ",".join(_tags(deletion=(i * 60, 60)))} for i in range(5)]
    assert reliability_evaluator.calc_percent_of_reads_with_other_large_svs(result_sample) == {1: 100.0}


@pytest.mark.parametrize(
    "midsv, expected",
    [("=A,*CG,-T,+A|+C|=G", "AGACG"), ("=A,+C|-G,=N", "ACN"), ("=A,=a,=c,=T", "AGTT")],
)
def test_convert_midsv_to_sequence(midsv, expected):
    assert reliability_evaluator.convert_midsv_to_sequence(midsv) == expected


CONTROL = "".join(random.Random(0).choices("ACGT", k=400))


def _to_midsv(sequence: str, reference: str = CONTROL) -> str:
    """Align the sequence to the reference."""
    tags, position = [], 0
    for start, end, start_read, end_read in reliability_evaluator.extract_mutated_regions(reference, sequence):
        tags += [f"={base}" for base in reference[position:start]]
        bases, bases_read = reference[start:end], sequence[start_read:end_read]
        num_inserted = max(0, len(bases_read) - len(bases))
        inserted = "".join(f"+{base}|" for base in bases_read[:num_inserted])
        tags_region = [f"*{base}{other}" for base, other in zip(bases, bases_read[num_inserted:])]
        tags_region += [f"-{base}" for base in bases[len(tags_region) :]]
        position = end
        if not tags_region:
            tags_region, position = [f"={reference[end]}"], end + 1
        tags += [inserted + tags_region[0], *tags_region[1:]]
    return ",".join(tags + [f"={base}" for base in reference[position:]])


def _calc_percents(sequences, control, read_numbers, sample: list[str], reads_control: list[str]) -> dict:
    """The reads are aligned to the control allele."""
    return reliability_evaluator.calc_percents_of_reads_with_mutation(
        sequences,
        {"control": control},
        read_numbers,
        [(_to_midsv(read, control), "control") for read in sample],
        [_to_midsv(read, control) for read in reads_control],
    )


def test_calc_percents_of_reads_with_mutation():
    control = CONTROL[:200] + "AAAAAAAA" + CONTROL[200:]
    homopolymer = control[:200] + control[201:]
    insertion = control[:100] + "".join(random.Random(1).choices("ACGT", k=60)) + control[100:]
    both = insertion[:260] + insertion[261:]
    sequences = {1: control, 2: homopolymer, 3: insertion, 4: both}
    sample = [control] * 5 + [homopolymer] * 2 + [insertion] * 2 + [both]
    reads_control = [control] * 9 + [homopolymer]
    percents = _calc_percents(sequences, control, dict.fromkeys(sequences, 1), sample, reads_control)
    assert percents == {2: (30.0, 10.0), 3: (30.0, 0.0), 4: (30.0, 10.0)}


def test_calc_percents_of_reads_with_mutation_when_no_read_has_the_consensus():
    deletion, mixture = CONTROL[:200] + CONTROL[205:], CONTROL[:200] + "GG" + CONTROL[205:]
    percents = _calc_percents({1: mixture}, CONTROL, {1: 5}, [deletion] * 5, [CONTROL] * 5)
    assert percents == {1: (0.0, 0.0)}


def test_find_parents_of_chimeras():
    left, right = CONTROL[:100] + "GATTACA" + CONTROL[100:], CONTROL[:300] + "CCTTGGA" + CONTROL[300:]
    both = left[:307] + "CCTTGGA" + left[307:]
    sequences = {1: CONTROL, 2: both, 3: left, 4: right, 5: CONTROL[:200] + "T" * 9 + CONTROL[200:]}
    read_numbers = {1: 100, 2: 80, 3: 5, 4: 4, 5: 3}
    parents = reliability_evaluator.find_parents_of_chimeras(sequences, read_numbers)
    assert parents == {3: (2, 1), 4: (1, 2)}
    # An allele is not derived from less abundant alleles
    read_numbers = {1: 5, 2: 80, 3: 100, 4: 4, 5: 3}
    assert 3 not in reliability_evaluator.find_parents_of_chimeras(sequences, read_numbers)


def test_reads_with_the_original_sequence_are_not_counted_as_mutated():
    """The mutated sequence can be found at another locus."""
    original, mutated = "GATTACAGATCCGT", "GATTACTGATCCGT"
    allele, control = CONTROL[:200] + mutated + CONTROL[200:], CONTROL[:200] + original + CONTROL[200:]
    decoy = mutated + CONTROL[200:214]
    reads = [control[:-20] + CONTROL[180:200] + decoy + control[-20:]] * 9 + [allele]
    percents = _calc_percents({1: allele}, control, {1: 1}, reads, reads[:9])
    assert percents == {1: (10.0, 0.0)}


def test_unknown_bases_are_not_evidence_of_chimeras():
    unknown = "N" * 40
    left = CONTROL[:100] + "GATTACA" + CONTROL[100:180] + unknown + CONTROL[220:]
    right = CONTROL[:180] + unknown + CONTROL[220:300] + "CCTTGGA" + CONTROL[300:]
    chimera = CONTROL[:100] + "GATTACA" + CONTROL[100:180] + unknown + CONTROL[220:300] + "CCTTGGA" + CONTROL[300:]
    read_numbers = {1: 100, 2: 80, 3: 5}
    sequences = {1: left, 2: right, 3: chimera}
    assert reliability_evaluator.find_parents_of_chimeras(sequences, read_numbers) == {3: (1, 2)}
    # The overlap consists only of unknown bases
    assert chimera[187:227] == unknown
    first, second = (chimera[:i] + ("A" if chimera[i] == "T" else "T") + chimera[i + 1 :] for i in (227, 186))
    sequences = {1: first, 2: second, 3: chimera}
    assert reliability_evaluator.find_parents_of_chimeras(sequences, read_numbers) == {}


def test_reads_of_other_mutant_alleles_are_included_in_the_denominators():
    """In a homozygous sample, no read has the original sequence."""
    major = CONTROL[:200] + "GATTAC" + CONTROL[200:]
    error = CONTROL[:200] + "GATAC" + CONTROL[200:]
    sample = [major] * 95 + [error] * 5
    percents = _calc_percents({1: major, 2: error}, CONTROL, {1: 95, 2: 5}, sample, [CONTROL] * 10)
    assert percents == {1: (95.0, 0.0), 2: (5.0, 0.0)}


def test_mutations_shared_with_a_more_abundant_allele_are_not_used():
    major = CONTROL[:100] + "GATTAC" + CONTROL[100:]
    minor = major[:300] + major[301:]
    control_with_error = CONTROL[:294] + CONTROL[295:]
    sample = [major] * 95 + [minor] * 5
    reads_control = [CONTROL] * 96 + [control_with_error] * 4
    percents = _calc_percents({1: major, 2: minor}, CONTROL, {1: 95, 2: 5}, sample, reads_control)
    assert percents == {1: (100.0, 0.0), 2: (5.0, 4.0)}


@pytest.mark.parametrize("num_parent, expected", [(10, {3: (1, 2)}), (9, {})])
def test_parents_of_chimeras_are_twice_as_abundant(num_parent, expected):
    left, right = CONTROL[:100] + "GATTACA" + CONTROL[100:], CONTROL[:300] + "CCTTGGA" + CONTROL[300:]
    sequences = {1: left, 2: right, 3: left[:307] + "CCTTGGA" + left[307:]}
    parents = reliability_evaluator.find_parents_of_chimeras(sequences, {1: 20, 2: num_parent, 3: 5})
    assert parents == expected


def test_fragments_without_the_locus_are_not_included_in_the_denominators():
    allele = CONTROL[:200] + "GATTAC" + CONTROL[200:]
    fragment = ",".join(["=N"] * 300 + [f"={base}" for base in CONTROL[300:]])
    percents = reliability_evaluator.calc_percents_of_reads_with_mutation(
        {1: allele},
        {"control": CONTROL},
        {1: 5},
        [(midsv, "control") for midsv in [_to_midsv(allele)] * 5 + [_to_midsv(CONTROL)] * 5 + [fragment] * 10],
        [_to_midsv(CONTROL)] * 5 + [fragment] * 10,
    )
    assert percents == {1: (50.0, 0.0)}


def test_similar_sequences_at_other_loci_are_not_counted():
    """The reads of the third allele have the mutated sequence at another locus, and lack the original sequence."""
    allele = CONTROL[:200] + "GATTACAG" + CONTROL[200:]
    third = CONTROL[:190] + "CCATTGCA" + CONTROL[210:320] + CONTROL[180:200] + "GATTACAG" + CONTROL[200:220]
    third += CONTROL[320:]
    sample = [CONTROL] * 60 + [allele] * 10 + [third] * 30
    percents = _calc_percents({1: CONTROL, 2: third, 3: allele}, CONTROL, {1: 60, 2: 30, 3: 10}, sample, [CONTROL] * 9)
    assert percents[3] == (10.0, 0.0)


INSERTED = "".join(random.Random(2).choices("ACGT", k=120))


@pytest.mark.parametrize(
    "large_mutation",
    [
        CONTROL[:150] + INSERTED + CONTROL[150:],
        CONTROL[:150] + CONTROL[230:],
        CONTROL[:150] + CONTROL[150:230][::-1].translate(str.maketrans("ACGT", "TGCA")) + CONTROL[230:],
    ],
    ids=["insertion", "deletion", "inversion"],
)
@pytest.mark.parametrize("is_aligned_to_mutant", [False, True])
def test_large_mutations_shared_with_a_more_abundant_allele_are_not_used(large_mutation, is_aligned_to_mutant):
    minor = large_mutation[:50] + "GATTACAG" + large_mutation[50:]
    fasta_alleles = {"control": CONTROL, "mutant": large_mutation}
    allele = "mutant" if is_aligned_to_mutant else "control"
    reads = [large_mutation] * 80 + [minor] * 20
    percents = reliability_evaluator.calc_percents_of_reads_with_mutation(
        {1: large_mutation, 2: minor},
        fasta_alleles,
        {1: 80, 2: 20},
        [(_to_midsv(read, fasta_alleles[allele]), allele) for read in reads],
        [_to_midsv(CONTROL)] * 10,
    )
    assert percents == {1: (100.0, 0.0), 2: (20.0, 0.0)}


def test_reads_with_another_large_insertion_are_included_in_the_denominators():
    other = CONTROL[:200] + INSERTED[::-1] + CONTROL[200:]
    allele = CONTROL[:200] + INSERTED + CONTROL[200:]
    percents = _calc_percents({1: other, 2: allele}, CONTROL, {1: 75, 2: 25}, [other] * 75 + [allele] * 25, [CONTROL])
    assert percents == {1: (75.0, 0.0), 2: (25.0, 0.0)}


def test_mutated_regions_of_a_large_insertion_are_not_divided():
    minor = CONTROL[:200] + INSERTED + CONTROL[200:260] + CONTROL[261:]
    regions = reliability_evaluator.extract_mutated_regions(CONTROL, minor)
    assert regions[0] == (200, 200, 200, 320)
    assert [end - start for start, end, _, _ in regions] == [0, 1]


def test_errors_next_to_a_shared_substitution_are_found_in_the_control():
    """No control reads have the substitution, but they lose a base of the homopolymer next to it."""
    control = CONTROL[:200] + "GCAAAAGT" + CONTROL[200:]
    major = control[:201] + "T" + control[202:]
    error, error_control = major[:203] + major[204:], control[:203] + control[204:]
    percents = _calc_percents(
        {1: major, 2: error},
        control,
        {1: 90, 2: 10},
        [major] * 90 + [error] * 10,
        [control] * 92 + [error_control] * 8,
    )
    assert percents == {1: (90.0, 0.0), 2: (10.0, 8.0)}


def test_errors_in_a_shared_insertion_do_not_lower_the_percentage():
    """Reads with an error at one of the junctions are not counted as those of the other allele with the insertion."""
    insertion = CONTROL[:200] + INSERTED + CONTROL[200:]
    minor = insertion[:50] + "GATTACAG" + insertion[50:]
    error = insertion[:202] + ("A" if insertion[202] != "A" else "C") + insertion[203:]
    sample = [insertion] * 60 + [error] * 30 + [minor] * 10
    percents = _calc_percents({1: insertion, 2: minor}, CONTROL, {1: 90, 2: 10}, sample, [CONTROL] * 9)
    assert percents[1] == (100.0, 0.0)


@pytest.mark.parametrize("step", [1, -1])
def test_bases_inserted_at_the_ends_are_included(step):
    control = ("AGATACTT" + CONTROL)[::step]
    allele = ("CAGCTACTT" + CONTROL)[::step]
    fasta_alleles = {"control": control, "designed": allele}
    reads = [(_to_midsv(control, control), "control")] * 80 + [(_to_midsv(allele, allele), "designed")] * 20
    percents = reliability_evaluator.calc_percents_of_reads_with_mutation(
        {1: control, 2: allele}, fasta_alleles, {1: 80, 2: 20}, reads, [_to_midsv(control, control)] * 20
    )
    assert percents == {2: (20.0, 0.0)}


@pytest.mark.parametrize("step", [1, -1])
def test_substitutions_next_to_a_shared_large_deletion(step):
    base = "A" if CONTROL[189] != "A" else "C"
    control = CONTROL[::step]
    major = (CONTROL[:190] + CONTROL[270:])[::step]
    minor = (CONTROL[:189] + base + CONTROL[270:])[::step]
    substituted = (CONTROL[:189] + base + CONTROL[190:])[::step]
    fasta_alleles = {"control": control, "major": major, "minor": minor}
    reads = [(_to_midsv(major, major), "major")] * 80 + [(_to_midsv(minor, minor), "minor")] * 20
    reads_control = [_to_midsv(control, control)] * 92 + [_to_midsv(substituted, control)] * 8
    percents = reliability_evaluator.calc_percents_of_reads_with_mutation(
        {1: major, 2: minor}, fasta_alleles, {1: 80, 2: 20}, reads, reads_control
    )
    assert percents == {1: (80.0, 0.0), 2: (20.0, 8.0)}


@pytest.mark.parametrize("step", [1, -1])
def test_substitutions_next_to_a_shared_deletion_in_a_homopolymer(step):
    control, major, minor, substituted = (
        (CONTROL[:200] + bases + CONTROL[200:])[::step] for bases in ("CTAAAGCG", "CTAAGCG", "CTACGCG", "CTAACGCG")
    )
    percents = _calc_percents(
        {1: major, 2: minor},
        control,
        {1: 80, 2: 20},
        [major] * 80 + [minor] * 20,
        [control] * 92 + [substituted] * 8,
    )
    assert percents[2] == (20.0, 8.0)


@pytest.mark.parametrize("labels", [(1, 2), (2, 1)])
def test_all_of_the_most_similar_alleles_are_used(labels):
    control = CONTROL[:190] + "TGCCAG" + CONTROL[190:]
    first, second, both = (CONTROL[:190] + bases + CONTROL[190:] for bases in ("GGCCAG", "TGCAAG", "GGCAAG"))
    percents = _calc_percents(
        {labels[0]: first, labels[1]: second, 3: both},
        control,
        {1: 90, 2: 90, 3: 20},
        [first] * 90 + [second] * 90 + [both] * 20,
        [control] * 92 + [second] * 8,
    )
    assert percents[3] == (10.0, 8.0)


@pytest.mark.parametrize("position", [5, 60, 110])
@pytest.mark.parametrize("num_control", [0, 100])
def test_mutations_inside_a_shared_large_insertion(position, num_control):
    """The control does not have the insertion, so that the percentage of the control is unknown."""
    base = "A" if INSERTED[position] != "A" else "C"
    mutated = INSERTED[:position] + base + INSERTED[position + 1 :]
    major, minor = (CONTROL[:200] + bases + CONTROL[200:] for bases in (INSERTED, mutated))
    sequences, read_numbers = {1: major, 2: minor}, {1: 80, 2: 20}
    if num_control:
        sequences[3], read_numbers[3] = CONTROL, num_control
    sample = [major] * 80 + [minor] * 20 + [CONTROL] * num_control
    percents = _calc_percents(sequences, CONTROL, read_numbers, sample, [CONTROL] * 9)
    assert percents[2] == (20 / (100 + num_control) * 100, None)


def _evaluate_with_control_allele(mutant: str, num_control: int, sample: list[str], error: str, num_errors: int):
    """The major allele has 960 reads, and `num_errors` reads of the control have the error at each of the sites."""
    sequences = {"allele01|control|indels|96%": mutant, "allele02|control|intact|4%": CONTROL}
    result_sample = [
        {"LABEL": label, "ALLELE": "control", "READNUM": n, "MIDSV": _to_midsv(read)}
        for label, n, reads in ((1, 960, sample[num_control:]), (2, num_control, sample[:num_control]))
        for read in reads
    ]
    reads_control = [_to_midsv(CONTROL)] * (200 - num_errors) + [_to_midsv(error)] * num_errors
    result = reliability_evaluator.evaluate_reliability(result_sample, sequences, {"control": CONTROL}, reads_control)
    return [
        result["Allele02"][key]
        for key in (
            "Percent of sample reads with the same mutation",
            "Percent of control reads with the same mutation",
            "Possible sequencing errors of",
        )
    ]


@pytest.mark.parametrize(
    "num_control, num_errors, expected",
    [
        (40, 1, [4.0, None, ""]),  # The reads are too many to be explained by errors
        (40, 200, [4.0, None, "Allele01"]),
        (10, 0, [1.0, None, ""]),
    ],
)
def test_errors_that_restore_the_original_sequence(num_control, num_errors, expected):
    position = CONTROL.index("G", 200)
    mutant = CONTROL[:position] + "T" + CONTROL[position + 1 :]
    # Two of about 100 T are misread as G in the control
    first, second = CONTROL.index("T", 100), CONTROL.index("T", 300)
    error = CONTROL[:first] + "G" + CONTROL[first + 1 : second] + "G" + CONTROL[second + 1 :]
    sample = [CONTROL] * num_control + [mutant] * 960
    assert _evaluate_with_control_allele(mutant, num_control, sample, error, num_errors) == expected


def test_original_sequence_that_no_reads_have():
    """The consensus of reads with different errors can be the same as the control allele."""
    mutant = CONTROL[:200] + "GAC" + CONTROL[200:]
    errors = [CONTROL[:200] + "GA" + CONTROL[200:]] * 20
    assert _evaluate_with_control_allele(mutant, 20, errors + [mutant] * 960, CONTROL, 0) == [0.0, None, "Allele01"]


@pytest.mark.parametrize(
    "sequence, sequence_control, expected",
    [
        ("AATCA", "AAGCA", 0.02),  # *TG
        ("AACA", "AAGCA", 0.001),  # +G
        ("AAGCA", "AACA", 0.03),  # -G
        ("AATTA", "AAGCA", 0.0),
        ("AACA", "AACA", 0.0),
    ],
)
def test_calc_rate_of_reversions(sequence, sequence_control, expected):
    counts = dict.fromkeys("ACGT", 1000) | {"*TG": 20, "+G": 4, "-G": 30}
    rate = reliability_evaluator.calc_rate_of_reversions(sequence, sequence_control, Counter(counts))
    assert rate == pytest.approx(expected)


def test_count_errors():
    counts = Counter()
    midsvs = ["=A,*TG,-C,=T,+G|=A,+A|+C|=T,-A,-A,=G"]
    assert list(reliability_evaluator.count_errors(midsvs, counts)) == midsvs
    # Insertions and deletions of two or more bases are not included
    assert counts == {"A": 2, "C": 0, "G": 1, "T": 2, "*TG": 1, "-C": 1, "+G": 1}


@pytest.mark.parametrize("labels", [(1, 2, 3), (2, 3, 1), (3, 1, 2)])
def test_different_mutations_inside_a_shared_large_insertion(labels):
    alleles = [CONTROL[:200] + INSERTED[:60] + base + INSERTED[61:] + CONTROL[200:] for base in "ACG"]
    read_numbers = dict(zip(labels, (120, 60, 20)))
    sample = [allele for allele, n in zip(alleles, (120, 60, 20)) for _ in range(n)]
    percents = _calc_percents(dict(zip(labels, alleles)), CONTROL, read_numbers, sample, [CONTROL] * 9)
    assert percents[labels[1]] == (30.0, None)
    assert percents[labels[2]] == (10.0, None)


def test_equally_abundant_alleles_that_share_a_large_insertion():
    first, second = (CONTROL[:200] + INSERTED[:60] + base + INSERTED[61:] + CONTROL[200:] for base in "AC")
    percents = _calc_percents(
        {1: first, 2: second}, CONTROL, {1: 50, 2: 50}, [first] * 50 + [second] * 50, [CONTROL] * 9
    )
    assert percents == {1: (50.0, None), 2: (50.0, None)}


def _evaluate_control_allele(mutants: dict[str, int], num_control: int, rate: float) -> tuple[float, list[int]]:
    """Return the percentage of the control allele and the alleles from which it can be derived."""
    sequences = dict(enumerate([*mutants, CONTROL], start=1))
    read_numbers = dict(enumerate([*mutants.values(), num_control], start=1))
    reads = [(_to_midsv(sequences[label]), "control", label) for label, n in read_numbers.items() for _ in range(n)]
    counts = Counter(
        dict.fromkeys("ACGT", 10000) | {f"*{x}{y}": rate * 10000 for x in "ACGT" for y in "ACGT" if x != y}
    )
    percents, original_alleles = reliability_evaluator.evaluate_alleles_identical_to_control(
        sequences, {"control": CONTROL}, read_numbers, reads, counts
    )
    label = len(sequences)
    return percents[label], original_alleles.get(label, [])


@pytest.mark.parametrize("distance", [0, 3, 80])
def test_alleles_with_different_mutations_at_the_same_locus_are_counted(distance):
    bases = [base for base in "ACGT" if base not in CONTROL[200] + CONTROL[200 + distance]]
    first = CONTROL[:200] + bases[0] + CONTROL[201:]
    second = CONTROL[: 200 + distance] + bases[1] + CONTROL[201 + distance :]
    assert _evaluate_control_allele({first: 90, second: 90}, 20, 0)[0] == 10.0


@pytest.mark.parametrize("num_unrelated", [0, 500])
def test_alleles_that_cannot_produce_the_control_allele_are_not_counted(num_unrelated):
    base = "A" if CONTROL[200] != "A" else "C"
    mutants = {CONTROL[:200] + base + CONTROL[201:]: 100}
    if num_unrelated:
        mutants[CONTROL[:100] + "GACGAC" + CONTROL[100:]] = num_unrelated
    assert _evaluate_control_allele(mutants, 10, 0.005)[1] == []
    assert _evaluate_control_allele(mutants, 10, 0.05)[1] == [1]


@pytest.mark.parametrize("step", [1, -1])
@pytest.mark.parametrize("large_mutation", ["", INSERTED, "reversed"])
@pytest.mark.parametrize("distance", [2, 10, 20, 27])
def test_mutations_outside_a_shared_large_mutation_are_found_in_the_control(large_mutation, distance, step):
    """The mutations are aligned as a part of the large mutation in some alignments."""
    end = 200 if large_mutation == INSERTED else 280
    if large_mutation == "reversed":
        large_mutation = CONTROL[200:280][::-1].translate(str.maketrans("ACGT", "TGCA"))
    position = 200 - distance
    base = {"A": "C", "C": "A", "G": "T", "T": "G"}[CONTROL[position]]
    left = CONTROL[:position] + base + CONTROL[position + 1 : 200]
    major, minor = CONTROL[:200] + large_mutation + CONTROL[end:], left + large_mutation + CONTROL[end:]
    reads_control = [CONTROL] * 92 + [left + CONTROL[200:]] * 8
    control, major, minor, *reads_control = (s[::step] for s in (CONTROL, major, minor, *reads_control))
    percents = _calc_percents(
        {1: major, 2: minor}, control, {1: 80, 2: 20}, [major] * 80 + [minor] * 20, reads_control
    )
    assert percents[2] == (20.0, 8.0)


@pytest.mark.parametrize("num_unread", [0, 350])
def test_unread_bases_of_unrelated_alleles_do_not_affect_the_origins(num_unread):
    base = {"A": "C", "C": "A", "G": "T", "T": "G"}
    parent = CONTROL[:80] + base[CONTROL[80]] + CONTROL[81:]
    unrelated = parent[:300] + base[parent[300]] + parent[301:]
    sequences = {1: unrelated, 2: parent, 3: CONTROL}
    unread = ",".join(["=N"] * 100 + _to_midsv(unrelated).split(",")[100:])
    reads = [(unread, "control", 1)] * num_unread + [(_to_midsv(unrelated), "control", 1)] * (400 - num_unread)
    reads += [(_to_midsv(parent), "control", 2)] * 100 + [(_to_midsv(CONTROL), "control", 3)] * 8
    counts = Counter(dict.fromkeys("ACGT", 10000) | {f"*{x}{y}": 250 for x in "ACGT" for y in "ACGT" if x != y})
    _, original_alleles = reliability_evaluator.evaluate_alleles_identical_to_control(
        sequences, {"control": CONTROL}, {1: 400, 2: 100, 3: 8}, reads, counts
    )
    assert original_alleles == {3: [2]}


@pytest.mark.parametrize("step", [1, -1])
def test_mutations_inside_a_copy_of_the_control_in_an_insertion_are_not_found_in_the_control(step):
    """The insertion contains the bases around its own position."""
    copy = CONTROL[194:205]
    base = {"A": "C", "C": "A", "G": "T", "T": "G"}[copy[-1]]
    left, right = INSERTED[:40], INSERTED[-40:]
    major, minor = (CONTROL[:200] + left + x + right + CONTROL[200:] for x in (copy, copy[:-1] + base))
    control, major, minor = (s[::step] for s in (CONTROL, major, minor))
    percents = _calc_percents(
        {1: major, 2: minor}, control, {1: 80, 2: 20}, [major] * 80 + [minor] * 20, [control] * 100
    )
    assert percents[2] == (20.0, None)


@pytest.mark.parametrize("step", [1, -1])
def test_mutations_inside_a_copy_of_the_control_in_a_replaced_region_are_not_found_in_the_control(step):
    """60 bases are replaced with a longer sequence that contains some of the bases."""
    copy = CONTROL[184:195]
    base = {"A": "C", "C": "A", "G": "T", "T": "G"}[copy[-1]]
    left, right = INSERTED[:40], INSERTED[-40:]
    major, minor = (CONTROL[:190] + left + x + right + CONTROL[250:] for x in (copy, copy[:-1] + base))
    control, major, minor = (s[::step] for s in (CONTROL, major, minor))
    percents = _calc_percents(
        {1: major, 2: minor}, control, {1: 80, 2: 20}, [major] * 80 + [minor] * 20, [control] * 100
    )
    assert percents[2] == (20.0, None)
