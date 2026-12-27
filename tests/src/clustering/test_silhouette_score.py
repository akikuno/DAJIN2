import numpy as np
import pytest
from scipy.sparse import csr_matrix
from sklearn.metrics import silhouette_score

from DAJIN2.core.clustering import clustering
from DAJIN2.core.clustering.clustering import (
    calc_silhouette_score,
    group_identical_rows,
    optimize_labels,
)


@pytest.mark.parametrize("seed", range(20))
@pytest.mark.parametrize("num_values", [2, 50])
def test_calc_silhouette_score_is_the_same_as_scikit_learn(seed, num_values):
    rng = np.random.default_rng(seed)
    # A small number of values and columns generates many identical rows
    X = rng.integers(0, num_values, size=(80, 4)).astype(float)
    labels = rng.integers(0, 4, size=80).tolist()
    labels[0] = 9  # A cluster with a single read
    X_unique, row_indices = group_identical_rows(csr_matrix(X))
    assert calc_silhouette_score(X_unique, row_indices, labels) == pytest.approx(
        silhouette_score(X, labels), abs=1e-12
    )


def test_silhouette_across_distance_chunks(monkeypatch):
    block_sizes = []
    pairwise_distances_chunked = clustering.pairwise_distances_chunked

    def measure_blocks(*args, **kwargs):
        for block in pairwise_distances_chunked(*args, **kwargs):
            block_sizes.append(block.nbytes)
            yield block

    monkeypatch.setattr(clustering, "pairwise_distances_chunked", measure_blocks)
    # 513 distinct rows require three chunks at 1 MiB, with a short final chunk.
    # Duplicate rows can belong to different clusters, including a singleton.
    rng = np.random.default_rng(26)
    unique = rng.integers(0, 50, size=(513, 8)).astype(float)
    X = np.vstack([unique, unique[::3]])
    labels = rng.integers(0, 4, len(X)).tolist()
    labels[-1] = 9
    X_unique, row_indices = group_identical_rows(csr_matrix(X))
    assert X_unique.shape[0] == 513
    assert calc_silhouette_score(X_unique, row_indices, labels) == pytest.approx(
        silhouette_score(X, labels), rel=0, abs=1e-12
    )
    assert max(block_sizes) <= 1024**2


def test_calc_silhouette_score_when_clusters_are_identical():
    X_unique, row_indices = group_identical_rows(np.ones((6, 2)))
    assert X_unique.shape == (1, 2)
    assert calc_silhouette_score(X_unique, row_indices, [0, 0, 0, 1, 1, 1]) == 0


def test_group_identical_rows_ignores_explicit_zeros_and_order():
    explicit_zero = csr_matrix((np.array([0.0, 2.0, 2.0]), np.array([0, 1, 1]), np.array([0, 2, 3])), shape=(2, 3))
    X_unique, row_indices = group_identical_rows(explicit_zero)
    assert X_unique.toarray().tolist() == [[0, 2, 0]]
    assert row_indices.tolist() == [0, 0]


def test_optimize_labels_when_all_unique_reads_are_separated():
    """BisectingKMeans stops with a ValueError when a cluster with a single read is divided."""
    unique_rows = np.array(
        [
            [0.0, 0.9, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.9, 1.2, 0.0],
            [0.9, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.2, 0.0],
            [0.0, 0.9, 0.0, 0.0, 1.1],
            [0.0, 0.0, 0.9, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.1],
            [0.0, 0.0, 0.0, 1.2, 1.1],
        ]
    )
    sample = np.repeat(unique_rows, [6, 43, 1, 5, 7, 1, 5, 6, 1], axis=0)
    control = np.zeros((95, 5))
    labels = optimize_labels(csr_matrix(np.vstack([sample, control])), len(sample), len(control))
    assert len(labels) == len(sample)
    assert len(set(labels)) == len(unique_rows)


def test_optimize_labels_divides_reads_with_a_common_mutation():
    X = csr_matrix([[100, 0]] * 120 + [[100, 40]] * 80 + [[0, 0]] * 200)
    labels = optimize_labels(X, 200, 200)
    assert len(set(labels[:120])) == len(set(labels[120:])) == 1
    assert labels[0] != labels[-1]


def test_optimize_labels_continues_after_temporary_decrease_of_silhouette():
    """Reads with an insertion (18) must be separated from reads without mutations (49)."""
    unique_rows = np.array(
        [
            [0.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 17.0, 0.0, 0.0],  # Insertion
            [1.2, 0.0, 0.0, 0.0, 0.0],
            [28.3, 27.1, 26.9, 27.1, 27.8],  # Deletion
            [28.3, 1.2, 0.0, 0.0, 0.0],
            [1.2, 0.0, 0.0, 27.1, 27.8],
            [0.0, 0.0, 0.0, 0.7, 27.8],
            [28.3, 27.1, 0.0, 0.0, 0.0],
            [1.2, 0.0, 0.0, 0.7, 27.8],
            [28.3, 1.2, 0.0, 0.7, 27.8],
            [0.0, 0.0, 26.9, 27.1, 27.8],
        ]
    )
    sample = np.repeat(unique_rows, [49, 18, 1, 26, 1, 1, 1, 1, 1, 1, 1], axis=0)
    control = np.zeros((100, 5))
    labels = optimize_labels(csr_matrix(np.vstack([sample, control])), len(sample), len(control))
    labels_without_mutation, labels_insertion, labels_deletion = labels[:49], labels[49:67], labels[68:94]
    assert len(set(labels_without_mutation)) == len(set(labels_insertion)) == len(set(labels_deletion)) == 1
    assert len({labels_without_mutation[0], labels_insertion[0], labels_deletion[0]}) == 3
