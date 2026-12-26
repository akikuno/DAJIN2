"""
Ward's hierarchical clustering of rows with weights.

The reads with identical scores are represented by a single row with the number of the reads as its weight,
so that the result does not depend on random numbers, and the memory usage depends only on the number of different rows.
"""

from __future__ import annotations

import numpy as np
from scipy.sparse import csr_matrix
from sklearn.metrics.pairwise import euclidean_distances


def calc_initial_costs(X_unique: csr_matrix, weights: np.ndarray) -> np.ndarray:
    """Return the increase of the within-cluster sum of squares when two rows are merged."""
    costs = euclidean_distances(X_unique, squared=True)
    # Limit temporary arrays to a block of rows instead of several full distance matrices.
    block_size = 128
    for start in range(0, len(weights), block_size):
        block = slice(start, start + block_size)
        w = weights[block, None]
        costs[block] *= w * weights / (w + weights)
    np.fill_diagonal(costs, np.inf)
    return costs


def calc_merges(X_unique: csr_matrix, weights: np.ndarray) -> list[tuple[int, int]]:
    """
    Return the pairs of rows in the order of the merges, using the nearest-neighbor chain algorithm.

    A cluster is represented by one of its rows. The smallest index is selected among the equally near clusters.
    """
    weights = np.array(weights, dtype=float)
    costs = calc_initial_costs(X_unique, weights)
    is_active = np.full(len(weights), True)
    merges = []
    chain = []
    while len(merges) < len(weights) - 1:
        if not chain:
            chain.append(int(np.flatnonzero(is_active)[0]))
        current = chain[-1]
        nearest = int(costs[current].argmin())
        if len(chain) > 1 and costs[current, chain[-2]] <= costs[current, nearest]:
            nearest = chain[-2]
        if len(chain) == 1 or nearest != chain[-2]:
            chain.append(nearest)
            continue

        del chain[-2:]
        i, j = sorted((current, nearest))
        cost = costs[i, j]
        merges.append((cost, i, j))
        others = is_active.copy()
        others[[i, j]] = False
        w = weights[others]
        merged = (weights[i] + w) * costs[i, others] + (weights[j] + w) * costs[j, others] - w * cost
        merged /= weights[i] + weights[j] + w
        costs[i, others] = costs[others, i] = merged
        costs[j, :] = costs[:, j] = np.inf
        weights[i] += weights[j]
        is_active[j] = False
    return [(i, j) for _, i, j in sorted(merges, key=lambda merge: merge[0])]


def cut_merges(merges: list[tuple[int, int]], n_clusters: int) -> np.ndarray:
    """Return the labels of the rows when they are divided into the number of clusters."""
    num_rows = len(merges) + 1
    parents = list(range(num_rows))

    def find_root(i: int) -> int:
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i

    for i, j in merges[: num_rows - n_clusters]:
        parents[find_root(j)] = find_root(i)
    return np.unique([find_root(i) for i in range(num_rows)], return_inverse=True)[1]
