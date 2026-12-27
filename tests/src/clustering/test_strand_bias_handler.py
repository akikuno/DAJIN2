from __future__ import annotations

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from DAJIN2.core.clustering.strand_bias_handler import (
    count_strand_by_label,
    determine_strand_biases,
    remove_biased_clusters,
)
from DAJIN2.utils import fileio


@pytest.mark.parametrize(
    "samples, labels, expected",
    [
        # Case 1: Basic case
        (
            [{"STRAND": "+"}, {"STRAND": "-"}, {"STRAND": "+"}, {"STRAND": "+"}],
            [1, 2, 1, 3],
            {1: {"+": 2, "-": 0}, 2: {"+": 0, "-": 1}, 3: {"+": 1, "-": 0}},
        ),
        # Case 2: All plus strand
        ([{"STRAND": "+"}, {"STRAND": "+"}], [0, 0], {0: {"+": 2, "-": 0}}),
        # Case 3: All minus strand
        ([{"STRAND": "-"}, {"STRAND": "-"}], [1, 1], {1: {"+": 0, "-": 2}}),
        # Case 4: Each label is different
        ([{"STRAND": "+"}, {"STRAND": "-"}], [10, 20], {10: {"+": 1, "-": 0}, 20: {"+": 0, "-": 1}}),
        # Case 5: Empty input
        ([], [], {}),
    ],
)
def test_count_strand_by_label(samples, labels, expected):
    assert count_strand_by_label(samples, labels) == expected


@pytest.mark.parametrize(
    "strand_counts_by_labels, strand_sample, expected",
    [
        # No bias: ratio 0.5, p-value = 1.0
        ({1: {"+": 100, "-": 100}}, {"+": 100, "-": 100}, {1: False}),
        # Bias: ratio = 0.99 (skewed) and p-value is significant
        ({1: {"+": 100, "-": 1}}, {"+": 100, "-": 100}, {1: True}),
        # No bias: statistically significant, but ratio 0.25 is treated as not skewed
        ({1: {"+": 50, "-": 150}}, {"+": 150, "-": 50}, {1: False}),
        # No bias: the library itself is almost single-stranded, although the p-value is significant
        ({1: {"+": 2370, "-": 0}, 2: {"+": 2363, "-": 25}}, {"+": 4733, "-": 25}, {1: False, 2: False}),
        # Bias: a cluster on the opposite strand of an almost single-stranded library
        ({1: {"+": 5, "-": 20}}, {"+": 4733, "-": 25}, {1: True}),
        # Bias: a plus-strand-only cluster in a moderately skewed library
        ({1: {"+": 200, "-": 0}}, {"+": 700, "-": 300}, {1: True}),
    ],
)
def test_determine_strand_biases(strand_counts_by_labels, strand_sample, expected):
    assert determine_strand_biases(strand_counts_by_labels, strand_sample) == expected


def test_remove_biased_clusters_moves_reads_to_the_similar_unbiased_cluster(tmp_path):
    # Label 3 consists of plus strand only, and its scores are similar to those of label 2
    reads = [("+-"[i % 2], 1, [0, 0, 0]) for i in range(100)]
    reads += [("+-"[i % 2], 2, [0, 5, 0]) for i in range(100)]
    reads += [("+", 3, [0, 5, 1]) for _ in range(50)]
    path_sample = tmp_path / "sample.jsonl"
    fileio.write_jsonl([{"STRAND": strand} for strand, _, _ in reads], path_sample)
    scores = csr_matrix(np.array([score for _, _, score in reads], dtype=np.float64))
    labels = [label for _, label, _ in reads]

    labels = remove_biased_clusters(path_sample, scores, labels, {"+": 125, "-": 125})

    assert labels == [1] * 100 + [2] * 150


def test_remove_biased_clusters_keeps_labels_without_strand_bias(tmp_path):
    path_sample = tmp_path / "sample.jsonl"
    fileio.write_jsonl([{"STRAND": "+-"[i % 2]} for i in range(100)], path_sample)
    labels = [1] * 50 + [2] * 50
    scores = csr_matrix(np.array([[label] for label in labels], dtype=np.float64))

    assert remove_biased_clusters(path_sample, scores, labels, {"+": 50, "-": 50}) == labels
