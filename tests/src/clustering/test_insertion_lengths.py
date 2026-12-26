"""Check the scoring and clustering of different insertion lengths at one reference position."""

import json

import pytest
from scipy.sparse import csr_matrix

from DAJIN2.core.clustering.clustering import determine_labels
from DAJIN2.core.clustering.insertion_lengths import add_length_scores, insertion_features
from DAJIN2.core.clustering.score_handler import annotate_score, make_score


def reads(bases, n):
    tag = "".join(f"+{base}|" for base in bases) + "=C"
    return [(tag, "+-"[i % 2]) for i in range(n)]


def write(path, records):
    with path.open("w") as f:
        for tag, strand in records:
            print(json.dumps({"MIDSV": f"=T,{tag},=A", "STRAND": strand}), file=f)
    return path


def features(tmp_path, sample, control=None, excluded=frozenset()):
    s = write(tmp_path / "sample.jsonl", sample)
    c = write(tmp_path / "control.jsonl", reads("", 100) if control is None else control)
    return insertion_features(s, c, [{}, {"@,+I=C,@": 100}, {}], [set(), {"+"}, set()], excluded, 5)


@pytest.mark.parametrize("n", [20, 40, 50])
def test_distinct_lengths_reach_clustering_even_when_scores_are_equal(tmp_path, n):
    sample = write(tmp_path / "sample.jsonl", reads("G", 100 - n) + reads("GA", n))
    control = write(tmp_path / "control.jsonl", reads("", 100))
    loci = [set(), {"+"}, set()]
    scores = make_score(sample, control, loci, set(), {})
    selected = insertion_features(sample, control, scores, loci, set(), 5)
    assert selected == [(1, 1), (1, 2)]
    rows = list(add_length_scores(annotate_score(sample, scores, loci), selected, sample))
    baseline = list(add_length_scores(annotate_score(control, scores, loci, is_control=True), selected))
    assert rows[0] == [0, 100, 0, 100, 0]
    assert rows[-1] == [0, 100, 0, 0, 100]
    assert baseline == [[0] * 5] * 100
    labels = determine_labels(csr_matrix(rows + baseline), len(rows))
    assert len(set(labels)) == 2
    assert set(labels[: 100 - n]).isdisjoint(labels[100 - n :])


def test_do_not_split_on_lengths_as_common_in_control(tmp_path):
    sample = reads("G", 60) + reads("GA", 40)
    assert not features(tmp_path, sample, reads("", 60) + reads("GA", 40))
    assert not features(tmp_path, sample, [("=N", "+")] * 100)
    assert not features(tmp_path, sample, excluded={1})


def test_length_support_must_cover_most_insertions(tmp_path):
    # Two common lengths account for 80% vs 79%. The remaining lengths are individually rare.
    other = reads("GAT", 10) + reads("GATC", 10)
    assert features(tmp_path, reads("G", 50) + reads("GA", 30) + other) == [(1, 1), (1, 2)]
    assert not features(tmp_path, reads("G", 49) + reads("GA", 30) + other + reads("GATC", 1))


@pytest.mark.parametrize(
    "minor",
    [
        reads("GA", 19),
        reads("GN", 40),
        reads("T", 40),
        [("+G|+A|=C", "+")] * 40,
        [("+G|+A|=C", "+")] * 39 + [("+G|+A|=C", "-")],
    ],
)
def test_ignore_rare_uncertain_same_length_or_skewed_insertions(tmp_path, minor):
    assert not features(tmp_path, reads("G", 100 - len(minor)) + minor)


def test_minimum_count_and_frequency_are_relative_to_different_denominators(tmp_path):
    assert features(tmp_path, reads("", 80) + reads("G", 15) + reads("GA", 5), reads("", 1000))
    assert not features(tmp_path, reads("", 80) + reads("G", 16) + reads("GA", 4), reads("", 1000))


def test_preserve_original_rows_when_no_features_or_no_score(tmp_path):
    sample = write(tmp_path / "sample.jsonl", reads("GA", 1))
    assert list(add_length_scores(iter([[0, 0, 0]]), [(1, 2)], sample)) == [[0, 0, 0, 0]]
    assert list(add_length_scores(iter([[1, 2, 3]]), [])) == [[1, 2, 3]]
