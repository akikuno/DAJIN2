from collections import Counter

import pytest

from DAJIN2.core.clustering.linked_substitutions import linked_substitutions
from DAJIN2.core.clustering.projected_patterns import projected_labels
from DAJIN2.utils import fileio


def make_reads(tags, n):
    return [{"STRAND": "+-"[i % 2], "MIDSV": tags} for i in range(n)]


SCORES = [{"@,*AC,@": 99}, {}, {"@,*GT,@": 99}]
RATES = {"*AC": 0.003, "*GT": 0.003, "*CA": 0.003, "*TG": 0.003, "*TA": 0.003}
MAJOR = "*AC,=T,*GT"
RARE = "=A,*TA,*GT"
BACKGROUND = "=A,=T,=G"


@pytest.fixture
def control(tmp_path):
    path = tmp_path / "control.jsonl"
    fileio.write_jsonl(make_reads(BACKGROUND, 1000), path)
    return path


def test_extract_repeated_substitutions_in_linked_reads(control):
    reads = make_reads(MAJOR, 10000) + make_reads("=A,=T,*GT", 32) + make_reads(RARE, 9)
    assert linked_substitutions(reads, SCORES, "ATG", control) == {(1, "*TA"): 0.0}
    labels = projected_labels(reads, SCORES, "ATG", RATES, control=control)
    assert Counter(labels) == {0: 10032, 1: 9}
    assert projected_labels(reads[::-1], SCORES, "ATG", RATES, control=control)[::-1] == labels


def test_reject_repeated_substitution_also_in_control(control):
    fileio.write_jsonl(make_reads(BACKGROUND, 800) + make_reads("=A,*TA,=G", 200), control)
    reads = make_reads(MAJOR, 10000) + make_reads("=A,=T,*GT", 32) + make_reads(RARE, 9)
    assert not linked_substitutions(reads, SCORES, "ATG", control)


def test_reject_unlinked_substitution(control):
    reads = make_reads(MAJOR, 500) + make_reads("*AC,*TA,*GT", 500)
    reads += make_reads("=A,=T,*GT", 10) + make_reads(RARE, 10)
    assert not linked_substitutions(reads, SCORES, "ATG", control)


@pytest.mark.parametrize("rare", [make_reads(RARE, 5), make_reads(RARE, 30)[::2], make_reads("=A,N,*GT", 80)])
def test_insufficient_support(control, rare):
    assert not linked_substitutions(make_reads(MAJOR, 2000) + rare, SCORES, "ATG", control)


def test_small_excess_over_frequent_errors_is_not_a_seed(control):
    reads = make_reads(MAJOR, 10000) + make_reads("=A,=T,*GT", 51)
    assert projected_labels(reads, SCORES, "ATG", RATES, control=control) is None


def test_no_evidence(control):
    assert projected_labels([], SCORES, "ATG", RATES, control=control) is None
    assert not linked_substitutions(make_reads(MAJOR, 10), [{}, {}, {}], "ATG", control)
