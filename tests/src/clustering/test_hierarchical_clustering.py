import numpy as np
import pytest
from scipy.cluster.hierarchy import cut_tree, linkage
from scipy.sparse import csr_matrix
from sklearn.metrics.pairwise import euclidean_distances

from DAJIN2.core.clustering.clustering import create_divider
from DAJIN2.core.clustering.hierarchical_clustering import calc_initial_costs


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_block_costs_match_full_matrix(dtype):
    rng = np.random.default_rng(5)
    rows = csr_matrix(rng.standard_normal((263, 7)).astype(dtype))
    weights = rng.integers(1, 50, rows.shape[0]).astype(float)
    expected = euclidean_distances(rows, squared=True)
    expected *= weights[:, None] * weights[None, :] / (weights[:, None] + weights[None, :])
    np.fill_diagonal(expected, np.inf)
    np.testing.assert_array_equal(calc_initial_costs(rows, weights), expected)


def test_weighted_ward_matches_clustering_all_copies():
    rng = np.random.default_rng(17)
    for _ in range(10):
        rows = rng.normal(size=(10, 6))
        expanded = np.repeat(rows, rng.integers(1, 7, len(rows)), axis=0)
        tree = linkage(expanded, method="ward")
        divide = create_divider(csr_matrix(expanded))
        for count in range(2, len(rows) + 1):
            labels = divide(count)
            expected = cut_tree(tree, n_clusters=count).ravel()
            np.testing.assert_array_equal(labels[:, None] == labels, expected[:, None] == expected)


def test_permutation_of_tied_distances_keeps_partitions():
    rows = csr_matrix(np.repeat(np.eye(8), 3, axis=0))
    original = create_divider(rows)
    for seed in range(5):
        order = np.random.default_rng(seed).permutation(rows.shape[0])
        permuted = create_divider(rows[order])
        for count in range(2, 8):
            np.testing.assert_array_equal(permuted(count), original(count)[order])
