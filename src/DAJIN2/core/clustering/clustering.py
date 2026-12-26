from __future__ import annotations

from collections import Counter
from collections.abc import Callable
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, spmatrix, vstack
from sklearn.cluster import BisectingKMeans
from sklearn.metrics import pairwise_distances_argmin, pairwise_distances_chunked

from DAJIN2.core.clustering.hierarchical_clustering import calc_merges, cut_merges
from DAJIN2.core.clustering.strand_bias_handler import remove_biased_clusters
from DAJIN2.utils import config, fileio

config.set_warnings_ignore()

MAX_FAILURES = 3  # The number of cluster numbers examined after the silhouette score decreased
MIN_IMPROVEMENT_AFTER_FAILURE = 0.01
MIN_PERCENT_OF_COMMON_READS = 90
MAX_ROWS_OF_HIERARCHICAL_CLUSTERING = 3000  # The distances between the rows require 72 MB


###############################################################################
# Clustering
###############################################################################


def count_number_of_clusters(labels_control: list[int], coverage_control: int) -> int:
    # If there is less than 1% lead within a cluster, they are considered clustering errors and are not counted
    return sum(1 for control_reads in Counter(labels_control).values() if control_reads / coverage_control > 0.01)


def group_identical_rows(X: spmatrix) -> tuple[csr_matrix, np.ndarray]:
    """Return the unique rows of X, and the index of the unique row for each row."""
    X = csr_matrix(X, copy=True)
    X.sum_duplicates()
    X.eliminate_zeros()
    index_by_row = {}
    first_rows = []
    row_indices = np.empty(X.shape[0], dtype=np.int64)
    for i, (start, end) in enumerate(zip(X.indptr[:-1], X.indptr[1:])):
        key = (X.indices[start:end].tobytes(), X.data[start:end].tobytes())
        if key not in index_by_row:
            index_by_row[key] = len(first_rows)
            first_rows.append(i)
        row_indices[i] = index_by_row[key]
    return X[first_rows], row_indices


def calc_silhouette_score(X_unique: csr_matrix, row_indices: np.ndarray, labels: list[int]) -> float:
    """
    Calculate the same value as `sklearn.metrics.silhouette_score` from the unique rows.

    Most reads have identical scores after sequence errors are removed,
    so the distances between all reads, which require most of the computation time, do not have to be calculated.
    """
    _, labels = np.unique(labels, return_inverse=True)
    counts = np.zeros((X_unique.shape[0], labels.max() + 1))
    np.add.at(counts, (row_indices, labels), 1)
    cluster_sizes = counts.sum(axis=0)

    total = 0.0
    start = 0
    # The distances are calculated within this memory size (MiB)
    for distances in pairwise_distances_chunked(X_unique, working_memory=128):
        counts_chunk = counts[start : start + len(distances)]
        start += len(distances)
        distances_to_clusters = distances @ counts
        for label, cluster_size in enumerate(cluster_sizes):
            rows = np.flatnonzero(counts_chunk[:, label])
            if cluster_size == 1 or len(rows) == 0:  # The silhouette of a cluster with a single read is 0
                continue
            intra = distances_to_clusters[rows, label] / (cluster_size - 1)
            inter = np.delete(distances_to_clusters[rows] / cluster_sizes, label, axis=1).min(axis=1)
            maximum = np.maximum(intra, inter)
            silhouettes = np.divide(inter - intra, maximum, out=np.zeros_like(maximum), where=maximum > 0)
            total += float(counts_chunk[rows, label] @ silhouettes)
    return total / len(row_indices)


def create_divider(X: csr_matrix) -> Callable[[int], np.ndarray]:
    """Return the function to divide the rows of X into the number of clusters."""
    rows = sort_rows_by_frequency(X)
    if len(rows) > MAX_ROWS_OF_HIERARCHICAL_CLUSTERING:
        return lambda n_clusters: BisectingKMeans(n_clusters=n_clusters, random_state=1).fit_predict(X)

    _, row_indices = group_identical_rows(X)
    order = row_indices[rows]
    merges = calc_merges(csr_matrix(X)[rows], np.bincount(row_indices)[order])
    ranks = np.empty(len(order), dtype=np.int64)
    ranks[order] = np.arange(len(order))
    return lambda n_clusters: cut_merges(merges, n_clusters)[ranks[row_indices]]


def optimize_labels(X: spmatrix, coverage_sample: int, coverage_control: int) -> list[int]:
    """
    Increase the number of clusters while the silhouette score improves.

    The score can decrease temporarily when BisectingKMeans divides a large cluster before a small but distinct one,
    so a few more numbers are examined. They are accepted only when the score evidently improves.
    The maximum of the score is 1, so that a smaller improvement is required when the score is already close to it.
    """
    labels_best = [1 for _ in range(coverage_sample)]
    best_silhouette_score = -1
    num_failures = 0
    X_unique, row_indices = group_identical_rows(X)

    # BisectingKMeans can stop with an error when there are no more different reads to divide
    max_clusters = min(coverage_sample - 1, X_unique.shape[0])
    divide = create_divider(X)
    for n_clusters in range(2, max_clusters + 1):
        np.random.seed(seed=1)
        labels_all = divide(n_clusters).tolist()

        labels_sample = labels_all[:coverage_sample]
        labels_control = labels_all[coverage_sample:]

        if count_number_of_clusters(labels_control, coverage_control) > 1:
            break

        current_silhouette_score = calc_silhouette_score(X_unique, row_indices, labels_all)
        min_improvement = min(MIN_IMPROVEMENT_AFTER_FAILURE, (1 - best_silhouette_score) / 2) if num_failures else 0
        if current_silhouette_score > best_silhouette_score + min_improvement:
            labels_best = labels_sample
            best_silhouette_score = current_silhouette_score
            num_failures = 0
            continue

        num_failures += 1
        if num_failures > MAX_FAILURES:
            break
    return labels_best


def has_unrepresented_score(X: spmatrix, is_common: np.ndarray, coverage_sample: int, min_reads: int) -> np.ndarray:
    """Return True for the reads of the sample with a score shared only by several exceptional reads."""

    def extract_scores(index: int) -> list[tuple[int, float]]:
        start, end = X.indptr[index : index + 2]
        return [(i, value) for i, value in zip(X.indices[start:end], X.data[start:end]) if value]

    is_unrepresented = np.full(X.shape[0], False)
    exceptional = {i: extract_scores(i) for i in np.flatnonzero(~is_common[:coverage_sample])}
    counts = Counter(score for scores in exceptional.values() for score in scores)
    shared = {score for score, count in counts.items() if count >= min_reads}
    if not shared:
        return is_unrepresented
    first_common_rows = np.flatnonzero(is_common)[
        np.unique(group_identical_rows(X[is_common])[1], return_index=True)[1]
    ]
    for i in first_common_rows:
        shared.difference_update(extract_scores(i))
    for i, scores in exceptional.items():
        is_unrepresented[i] = not shared.isdisjoint(scores)
    return is_unrepresented


def sort_rows_by_frequency(X: spmatrix) -> np.ndarray:
    """Return the indices of the unique rows, so that the result does not depend on the order of the reads."""
    X_unique, row_indices = group_identical_rows(X)
    counts = np.bincount(row_indices)
    first_rows = np.unique(row_indices, return_index=True)[1]

    def get_key(i: int) -> tuple:
        start, end = X_unique.indptr[i : i + 2]
        return -counts[i], X_unique.indices[start:end].tolist(), X_unique.data[start:end].tolist()

    return first_rows[sorted(range(len(counts)), key=get_key)]


def extract_common_rows(X: spmatrix, coverage_sample: int) -> np.ndarray:
    """
    Return True for the reads whose scores are shared by as many reads as the minimum size of an allele.

    BisectingKMeans tends to divide a few exceptional reads first, which hides minor alleles.
    All the reads are used when mutations are too diverse to be represented by the common ones.
    Reads with a score that several exceptional reads share but the common reads do not have are also regarded as common,
    because they can be a minor allele whose reads have different errors.
    """
    _, row_indices = group_identical_rows(X)
    min_reads = max(5, int(coverage_sample * 0.5 // 100))
    is_common = np.bincount(row_indices)[row_indices] >= min_reads
    if is_common[:coverage_sample].mean() * 100 < MIN_PERCENT_OF_COMMON_READS:
        return np.full(len(is_common), True)
    return is_common | has_unrepresented_score(X, is_common, coverage_sample, min_reads)


def determine_labels(X: spmatrix, coverage_sample: int) -> list[int]:
    """Determine clusters from the common reads, and assign the others to the cluster of the nearest common read."""
    X = csr_matrix(X)
    is_common = extract_common_rows(X, coverage_sample)
    X_common = X[is_common]
    num_sample = int(is_common[:coverage_sample].sum())
    labels_common = np.array(optimize_labels(X_common, num_sample, X_common.shape[0] - num_sample))

    labels = np.empty(coverage_sample, dtype=np.int64)
    is_common = is_common[:coverage_sample]
    labels[is_common] = labels_common
    if not is_common.all():
        # The most frequent row is selected when several rows are equally near
        rows = sort_rows_by_frequency(X_common[:num_sample])
        nearest = pairwise_distances_argmin(X[:coverage_sample][~is_common], X_common[rows])
        labels[~is_common] = labels_common[rows[nearest]]
    return labels.tolist()


def get_label_most_common(labels: list[int]) -> int:
    return Counter(labels).most_common()[0][0]


def load_scores(path_score: Path) -> csr_matrix:
    """Load scores as a sparse matrix without creating a dense matrix, because most scores are zero."""
    values, indices, indptr = [], [], [0]
    num_columns = 0
    for score in fileio.read_jsonl(path_score):
        num_columns = len(score)
        nonzero = [i for i, value in enumerate(score) if value]
        indices.append(np.array(nonzero, dtype=np.int32))
        values.append(np.array([score[i] for i in nonzero], dtype=np.float64))
        indptr.append(indptr[-1] + len(nonzero))
    if len(indptr) == 1:
        return csr_matrix((0, 0))
    return csr_matrix((np.concatenate(values), np.concatenate(indices), indptr), shape=(len(indptr) - 1, num_columns))


def return_labels(
    path_score_sample: Path, path_score_control: Path, path_sample: Path, strand_control: dict[str, int]
) -> list[int]:
    np.random.seed(seed=1)

    X_control = load_scores(path_score_control)

    # Subset to 1000 reads of controls in the most common cluster to remove outliers and reduce computation time
    # TODO: This KMeans for X_control may become unnecessary because we removed sequence error reads in the previous step
    labels_control = create_divider(X_control)(min(2, group_identical_rows(X_control)[0].shape[0]))
    label_most_common = get_label_most_common(labels_control)
    index_subset = np.flatnonzero(labels_control == label_most_common)[:1000]
    X_sample = load_scores(path_score_sample)
    X = vstack([X_sample, X_control[index_subset]], format="csr")

    labels = determine_labels(X, X_sample.shape[0])

    # Re-allocate clusters with strand bias to clusters without strand bias
    labels = remove_biased_clusters(path_sample, X_sample, labels, strand_control)

    return labels
