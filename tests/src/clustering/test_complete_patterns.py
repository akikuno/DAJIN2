from pathlib import Path

import pytest

from DAJIN2.core.clustering.complete_patterns import complete_patterns
from DAJIN2.utils import fileio


def records(tags, n=10):
    return [{"STRAND": "+-"[i % 2], "MIDSV": tags} for i in range(n)]


@pytest.fixture
def control(tmp_path) -> Path:
    path = tmp_path / "control.jsonl"
    fileio.write_jsonl(records("=A,=C,=G"), path)
    return path


def test_order_and_unequal_depth(control):
    rare = "=A,*CT,=G"
    common = "*AT,=C,=G"
    reads = records(rare) + records(common, 19990)
    labels = complete_patterns(reads, control)
    assert len(set(labels.values())) == 2
    assert labels == complete_patterns(reads[::-1], control)


@pytest.mark.parametrize("tags", ["=A,N,=G", "=A,-N,=G", "=A,+N|=C,=G", "=A,=c,=G", "=A,*CT", "=A,=C,=G"])
def test_incomplete_or_identical_patterns_fall_back(control, tags):
    assert complete_patterns(records(tags) + records("=A,=C,=G"), control) is None


def test_uncertain_support_falls_back(control):
    major = records("=A,=C,=G", 150)
    minor = records("=A,*CT,=G")
    assert complete_patterns(major + minor[:-1], control) is None
    assert complete_patterns(major + minor + records("*AT,=C,=G", 1), control) is None
    assert complete_patterns(major + minor[::2] * 2, control) is None
    assert complete_patterns(major + minor[::2] * 10 + minor[1::2][:2], control) is None


def test_control_signal_or_low_depth_falls_back(control):
    reads = records("=A,=C,=G") + records("=A,*CT,=G")
    for ctl in (records("=A,=C,=G", 8), records("=A,=C,=G")[::2] * 2, reads):
        fileio.write_jsonl(ctl, control)
        assert complete_patterns(reads, control) is None


@pytest.mark.parametrize("tags", ["=A,-C,=G", "=A,+T|=C,=G"])
def test_unambiguous_indels(control, tags):
    ref = "=A,=C,=G"
    labels = complete_patterns(records(tags) + records(ref), control)
    assert labels[tags] != labels[ref]


@pytest.mark.parametrize(
    "left,right",
    [
        ("-A,=A,=A,=C", "=A,=A,-A,=C"),
        ("+A|=A,=A,=A,=C", "=A,=A,=A,+A|=C"),
    ],
)
def test_shifted_indel_in_run(control, left, right):
    ref = "=A,=A,=A,=C"
    fileio.write_jsonl(records(ref), control)
    reads = records(left, 6) + records(right, 6) + records(ref, 28)
    labels = complete_patterns(reads, control)
    assert labels[left] == labels[right] != labels[ref]
    assert labels == complete_patterns(reads[::-1], control)
    assert complete_patterns(records(left) + records(right), control) is None
    fileio.write_jsonl(records(ref) + records("=A,=A,-A,=C", 1), control)
    assert complete_patterns(records(left) + records(ref), control) is None


def test_different_reference_falls_back(control):
    assert complete_patterns(records("=A,=C,=G") + records("=A,-G,=G"), control) is None
