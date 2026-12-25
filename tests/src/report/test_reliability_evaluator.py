from __future__ import annotations

import random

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
    return [{"LABEL": label, "READNUM": num_reads, "MIDSV": midsv}] * num_reads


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
    result = reliability_evaluator.evaluate_reliability(result_sample, cons_sequences, control, [])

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


def _to_midsv(sequence: str) -> str:
    return ",".join("=" + base for base in sequence)


def test_calc_percents_of_reads_with_mutation():
    control = CONTROL[:200] + "AAAAAAAA" + CONTROL[200:]
    homopolymer = control[:200] + control[201:]
    insertion = control[:100] + "".join(random.Random(1).choices("ACGT", k=60)) + control[100:]
    both = insertion[:260] + insertion[261:]
    sequences = {1: control, 2: homopolymer, 3: insertion, 4: both}
    sample = [_to_midsv(s) for s in [control] * 5 + [homopolymer] * 2 + [insertion] * 2 + [both]]
    reads_control = [_to_midsv(s) for s in [control] * 9 + [homopolymer]]
    # Fragments without the loci are not included in the denominators
    reads_control += [_to_midsv(control[300:])] * 10
    percents = reliability_evaluator.calc_percents_of_reads_with_mutation(
        sequences, control, dict.fromkeys(sequences, 1), sample, reads_control
    )
    assert percents == {2: (30.0, 10.0), 3: (30.0, 0.0), 4: (30.0, 10.0)}


def test_calc_percents_of_reads_with_mutation_when_no_read_has_the_consensus():
    deletion, mixture = CONTROL[:200] + CONTROL[205:], CONTROL[:200] + "GG" + CONTROL[205:]
    percents = reliability_evaluator.calc_percents_of_reads_with_mutation(
        {1: mixture}, CONTROL, {1: 5}, [_to_midsv(deletion)] * 5, [_to_midsv(CONTROL)] * 5
    )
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
    reads = [_to_midsv(control + CONTROL[180:200] + decoy)] * 9 + [_to_midsv(allele)]
    percents = reliability_evaluator.calc_percents_of_reads_with_mutation(
        {1: allele}, control, {1: 1}, reads, reads[:9]
    )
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
    sample = [_to_midsv(major)] * 95 + [_to_midsv(error)] * 5
    percents = reliability_evaluator.calc_percents_of_reads_with_mutation(
        {1: major, 2: error}, CONTROL, {1: 95, 2: 5}, sample, [_to_midsv(CONTROL)] * 10
    )
    assert percents == {1: (95.0, 0.0), 2: (5.0, 0.0)}


def test_mutations_shared_with_a_more_abundant_allele_are_not_used():
    major = CONTROL[:100] + "GATTAC" + CONTROL[100:]
    minor = major[:300] + major[301:]
    control_with_error = CONTROL[:294] + CONTROL[295:]
    sample = [_to_midsv(major)] * 95 + [_to_midsv(minor)] * 5
    reads_control = [_to_midsv(CONTROL)] * 96 + [_to_midsv(control_with_error)] * 4
    percents = reliability_evaluator.calc_percents_of_reads_with_mutation(
        {1: major, 2: minor}, CONTROL, {1: 95, 2: 5}, sample, reads_control
    )
    assert percents == {1: (100.0, 0.0), 2: (5.0, 4.0)}


@pytest.mark.parametrize("num_parent, expected", [(10, {3: (1, 2)}), (9, {})])
def test_parents_of_chimeras_are_twice_as_abundant(num_parent, expected):
    left, right = CONTROL[:100] + "GATTACA" + CONTROL[100:], CONTROL[:300] + "CCTTGGA" + CONTROL[300:]
    sequences = {1: left, 2: right, 3: left[:307] + "CCTTGGA" + left[307:]}
    parents = reliability_evaluator.find_parents_of_chimeras(sequences, {1: 20, 2: num_parent, 3: 5})
    assert parents == expected
