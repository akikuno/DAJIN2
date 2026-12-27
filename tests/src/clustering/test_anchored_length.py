"""No-filter checks for isolated gains and false intact groups."""

from copy import deepcopy

import pytest

from DAJIN2.core.clustering.anchored_length import anchored_word, unresolved_reference_labels
from DAJIN2.core.clustering.local_insertions import stable_single_insertion
from DAJIN2.utils import fileio

REF = "ACGT" * 12
RATES = {"*" + a + b: 0.02 / 3 for a in "ACGT" for b in "ACGT" if a != b}


def records(n, bases="", pos=24, label=1, **fields):
    tags = ["=" + b for b in REF]
    tags[pos] = "".join(f"+{b}|" for b in bases) + tags[pos]
    return [
        {
            "STRAND": "+-"[i % 2],
            "MIDSV": ",".join(tags),
            "ALLELE": "control",
            "LABEL": label,
            "NAME": f"allele{label}_control_intact_0.5%",
            **fields,
        }
        for i in range(n)
    ]


def loci():
    return [{"+"} if i == 24 else set() for i in range(len(REF))]


@pytest.fixture
def control(tmp_path):
    p = tmp_path / "control.jsonl"
    sample = records(20)
    for row in sample:
        row["MIDSV"] = row["MIDSV"].replace("=A", "*AT", 1)
    fileio.write_jsonl(sample, p)
    return p


def test_alignment_boundary():
    row = records(1, "T")[0]["MIDSV"].split(",")
    expected = REF[21:24] + "T" + REF[24:27]
    assert anchored_word(row) == expected
    row[35] = "+G|=T"
    row[37] = "-C"
    assert anchored_word(row) == expected
    row[37] = "=C"
    assert len(anchored_word(row)) == 8
    row[24] = "+N|=A"
    assert anchored_word(row) is None
    assert anchored_word(row[:-1]) is None


def test_matching_bounds():
    row = records(1, "T")[0]["MIDSV"].split(",")
    for i in range(0, 14, 3):
        row[i] = "*" + REF[i] + ("T" if REF[i] != "T" else "C")
    assert len(anchored_word(row)) == 7
    row[1] = "-C"
    assert anchored_word(row) is None


def test_rare_wild_type(control):
    reads = records(90, "T") + records(10)
    before = deepcopy(reads)
    labels = stable_single_insertion(reads, control, loci(), RATES)
    assert labels == [0] * 90 + [1] * 10
    assert stable_single_insertion(reads[::-1], control, loci(), RATES) == labels[::-1]
    assert reads == before
    assert stable_single_insertion(reads[:90], control, loci(), RATES) == [0] * 90


@pytest.mark.parametrize(
    "other",
    [records(10, "G"), records(10, "TC"), records(9), records(20)[::2], records(10, "N"), records(10, "C", 22)],
)
def test_do_not_force_resolution(control, other):
    assert stable_single_insertion(records(100, "T") + other, control, loci(), RATES) is None


def test_wrong_or_incomplete_control(control):
    sample = records(90, "T") + records(10)
    assert stable_single_insertion(sample, control, loci(), {}) is None
    extra = loci()
    extra[20] = {"*"}
    assert stable_single_insertion(sample, control, extra, RATES) is None
    for reads in [records(9), records(20)[::2], records(20) + records(1, "G")]:
        fileio.write_jsonl(reads, control)
        assert stable_single_insertion(sample, control, loci(), RATES) is None


def test_warn_only_on_strong_net_insertion_in_final_reference_group():
    mixed = records(3, "T", 22) + records(3, "C", 23) + records(2, "T") + records(2)
    other = records(7, "T", label=2) + records(3, label=2)
    unknown = records(8, "T", label=3, ALLELE="another")
    edited = records(8, "T", label=4, NAME="allele04_control_indels_0.5%")
    unresolved = records(7, "T", label=5) + records(3, "N", label=5)
    tiny = records(4, "T", label=6)
    all_reads = mixed + other + unknown + edited + unresolved + tiny
    # Near the edge there is not enough context on both sides.
    assert unresolved_reference_labels(mixed) == set()
    for r in all_reads:
        r["MIDSV"] = "=A,=C,=T," + r["MIDSV"] + ",=C,=T,=G"
    assert unresolved_reference_labels(all_reads) == {1}
    assert unresolved_reference_labels(all_reads[::-1]) == {1}


def test_balanced_insertion_and_deletion_no_net_gain():
    reads = records(12, "T")
    for r in reads:
        tags = r["MIDSV"].split(",")
        tags[26] = "-G"
        r["MIDSV"] = ",".join(tags)
    assert unresolved_reference_labels(reads) == set()


def test_control_coverage_and_local_error_scaling(control):
    sample = records(1000, "T") + records(9, "C")
    low = dict.fromkeys(RATES, 0.0001)
    # The observed mismatch rate in the local control is ~2%, well above
    # the pooled 0.03%. Nine alternative reads need not imply two alleles.
    assert stable_single_insertion(sample, control, loci(), low) == [0] * 1009
    fileio.write_jsonl(records(20), control)
    assert stable_single_insertion(sample, control, loci(), low) is None
    excessive = records(20)
    for row in excessive:
        row["MIDSV"] = row["MIDSV"].replace("=A", "*AT")
    fileio.write_jsonl(excessive, control)
    assert stable_single_insertion(sample, control, loci(), low) is None
