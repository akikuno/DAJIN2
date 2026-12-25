import numpy as np
import pytest
from scipy.sparse import csr_matrix
from sklearn.metrics import silhouette_score

from DAJIN2.core.clustering.clustering import calc_silhouette_score, group_identical_rows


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


def test_calc_silhouette_score_when_clusters_are_identical():
    X_unique, row_indices = group_identical_rows(np.ones((6, 2)))
    assert X_unique.shape == (1, 2)
    assert calc_silhouette_score(X_unique, row_indices, [0, 0, 0, 1, 1, 1]) == 0


def test_group_identical_rows_ignores_explicit_zeros_and_order():
    explicit_zero = csr_matrix((np.array([0.0, 2.0, 2.0]), np.array([0, 1, 1]), np.array([0, 2, 3])), shape=(2, 3))
    X_unique, row_indices = group_identical_rows(explicit_zero)
    assert X_unique.toarray().tolist() == [[0, 2, 0]]
    assert row_indices.tolist() == [0, 0]
