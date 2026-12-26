from __future__ import annotations

import numpy as np
from scipy.sparse import csr_matrix

from DAJIN2.core.clustering.clustering import determine_labels, extract_common_rows, optimize_labels


def _create_reads(*patterns: tuple[int, dict[int, float]], num_loci: int = 20) -> np.ndarray:
    rows = []
    for num_reads, scores in patterns:
        row = np.zeros(num_loci)
        for i, score in scores.items():
            row[i] = score
        rows += [row] * num_reads
    return np.array(rows)


MAJOR = dict.fromkeys(range(2, 7), 40.0)
MINOR = {10: 5.0}
EXCEPTIONS = [(1, {i: 40.0 for i in range(2, 7) if i != missing}) for missing in range(2, 7)]


def test_common_rows_are_shared_by_the_minimum_number_of_reads():
    X = csr_matrix(_create_reads((100, MAJOR), (5, MINOR), (4, {11: 5.0}), (50, {})))
    is_common = extract_common_rows(X, coverage_sample=109)
    assert is_common.tolist() == [True] * 105 + [False] * 4 + [True] * 50


def test_all_rows_are_used_when_mutations_are_diverse():
    diverse = [(1, {i: 5.0}) for i in range(10, 20)]
    X = csr_matrix(_create_reads((50, MAJOR), *diverse, (50, {})))
    assert extract_common_rows(X, coverage_sample=60).all()


def test_exceptional_reads_do_not_hide_a_minor_allele():
    sample = _create_reads((100, {}), (90, MAJOR), (10, MINOR), *EXCEPTIONS)
    control = _create_reads((200, {}))
    labels = determine_labels(csr_matrix(np.vstack([sample, control])), len(sample))

    assert len(labels) == len(sample)
    wild_type, major, minor, exceptions = labels[:100], labels[100:190], labels[190:200], labels[200:]
    assert [len(set(group)) for group in (wild_type, major, minor)] == [1, 1, 1]
    assert len({wild_type[0], major[0], minor[0]}) == 3
    assert set(exceptions) == {major[0]}  # Exceptional reads are assigned to the nearest allele


def test_reads_without_mutations_are_not_divided():
    X = csr_matrix(_create_reads((100, {}), (1, {3: 5.0}), (100, {})))
    assert len(set(determine_labels(X, coverage_sample=101))) == 1


def test_reads_that_share_a_score_among_exceptional_reads_are_used():
    """Every read of a minor allele has a different error, so that no row is common."""
    minor = [(1, MINOR | {i: 5.0}) for i in range(11, 20)] + [(1, MINOR | {0: 5.0})]
    sample = _create_reads((90, MAJOR), *minor)
    X = csr_matrix(np.vstack([sample, _create_reads((100, {}))]))
    assert extract_common_rows(X, len(sample)).all()
    labels = determine_labels(X, len(sample))
    assert len(set(labels[:90])) == 1
    assert not set(labels[:90]) & set(labels[90:])


def test_labels_do_not_depend_on_the_order_of_reads():
    """The exceptional read is equally near to two alleles."""
    sample = _create_reads((60, {2: 5.0}), (40, {3: 5.0}), (1, {2: 5.0, 3: 5.0}))
    control = _create_reads((100, {}))
    groups = []
    for order in (np.arange(101), np.arange(101)[::-1]):
        labels = determine_labels(csr_matrix(np.vstack([sample[order], control])), 101)
        by_read = dict(zip(order.tolist(), labels))
        groups.append((by_read[100] == by_read[0], by_read[100] == by_read[60]))
    assert groups == [(True, False)] * 2


def test_minor_alleles_are_found_when_the_silhouette_score_is_close_to_the_maximum():
    """A few exceptional reads are divided first, and the improvement by the minor allele is less than 0.01."""
    major = [98.0] * 5 + [0.0]
    minor = [98.0] * 5 + [11.0]
    exceptional = [[98.0, 0.0, 0.0, 98.0, 98.0, 0.0], [98.0, 98.0, 98.0, 0.0, 0.0, 0.0]]
    rows = [major] * 820 + [minor] * 100 + exceptional + [[0.0] * 6] * 1000
    labels = optimize_labels(csr_matrix(rows), 922, 1000)
    assert len(set(labels[:820])) == len(set(labels[820:920])) == 1
    assert labels[0] != labels[820]
