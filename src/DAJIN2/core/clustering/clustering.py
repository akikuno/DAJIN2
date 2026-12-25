from __future__ import annotations

from collections import Counter
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, spmatrix, vstack
from sklearn import config_context
from sklearn.cluster import BisectingKMeans
from sklearn.metrics import silhouette_score

from DAJIN2.core.clustering.strand_bias_handler import remove_biased_clusters
from DAJIN2.utils import config, fileio

config.set_warnings_ignore()


###############################################################################
# Clustering
###############################################################################


def count_number_of_clusters(labels_control: list[int], coverage_control: int) -> int:
    # If there is less than 1% lead within a cluster, they are considered clustering errors and are not counted
    return sum(1 for control_reads in Counter(labels_control).values() if control_reads / coverage_control > 0.01)


def optimize_labels(X: spmatrix, coverage_sample: int, coverage_control: int) -> list[int]:
    labels_best = [1 for _ in range(coverage_sample)]
    prev_silhouette_score = -1

    for n_clusters in range(2, coverage_sample):
        np.random.seed(seed=1)
        labels_all = BisectingKMeans(n_clusters=n_clusters, random_state=1).fit_predict(X).tolist()

        labels_sample = labels_all[:coverage_sample]
        labels_control = labels_all[coverage_sample:]

        num_labels_control = count_number_of_clusters(labels_control, coverage_control)
        if len(Counter(labels_sample)) > 1:
            # The distances between all reads are calculated within this memory size (MiB). The default is 1024.
            with config_context(working_memory=128):
                current_silhouette_score = silhouette_score(X, labels_all)
        else:
            current_silhouette_score = -1

        if prev_silhouette_score >= current_silhouette_score or num_labels_control > 1:
            break

        labels_best = labels_sample
        prev_silhouette_score = current_silhouette_score
    return labels_best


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
    labels_control = BisectingKMeans(n_clusters=2, random_state=1).fit_predict(X_control)
    label_most_common = get_label_most_common(labels_control)
    index_subset = np.flatnonzero(labels_control == label_most_common)[:1000]
    X_sample = load_scores(path_score_sample)
    X = vstack([X_sample, X_control[index_subset]], format="csr")

    coverage_sample = X_sample.shape[0]
    coverage_control = len(index_subset)
    labels = optimize_labels(X, coverage_sample, coverage_control)

    # Re-allocate clusters with strand bias to clusters without strand bias
    labels = remove_biased_clusters(path_sample, path_score_sample, labels, strand_control)

    return labels
