import numpy as np

from DAJIN2.core.preprocess.mutation_processing.mutation_extractor import extract_loci_around_major_indels


def create_indels(num_loci: int = 50, **percents: dict[int, float]) -> dict[str, np.ndarray]:
    names = {"insertions": "+", "deletions": "-", "substitutions": "*"}
    indels = {mut: np.ones(num_loci) for mut in names.values()}
    for name, percent_by_locus in percents.items():
        for i, percent in percent_by_locus.items():
            indels[names[name]][i] = percent
    return indels


def test_loci_around_major_indels_do_not_include_the_major_indels():
    sample = create_indels(insertions={20: 95}, deletions={22: 30})

    loci = extract_loci_around_major_indels(sample, create_indels())

    assert loci == set(range(10, 33)) - {20, 22}


def test_minor_indels_and_substitutions_do_not_affect_surrounding_loci():
    sample = create_indels(insertions={20: 10}, substitutions={30: 95})

    assert extract_loci_around_major_indels(sample, create_indels()) == set()


def test_indels_shared_with_the_control_are_not_major_indels():
    indels = create_indels(deletions={20: 95})

    assert extract_loci_around_major_indels(indels, indels) == set()
