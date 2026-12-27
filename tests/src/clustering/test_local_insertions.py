import pytest

from DAJIN2.core.clustering.local_insertions import local_insertion_labels as classify
from DAJIN2.utils import fileio

RATES = {"*" + a + b: 0.01 / 3 for a in "ACGT" for b in "ACGT" if a != b}


def local_insertion_labels(reads, control, loci):
    return classify(reads, control, loci, RATES)


def records(bases, n, at=4):
    tags = ["=" + b for b in "TTCAAGCTG"]
    tags[at] = "".join("+" + b + "|" for b in bases) + tags[at]
    return [{"STRAND": "+-"[i % 2], "MIDSV": ",".join(tags)} for i in range(n)]


@pytest.fixture
def control(tmp_path):
    p = tmp_path / "control.jsonl"
    fileio.write_jsonl(records("", 20), p)
    return p


def site():
    return [{"+"} if i == 4 else set() for i in range(9)]


def test_remote_errors_and_shifted_anchors(control):
    reads = records("A", 8, 3) + records("A", 4) + records("AT", 10)
    reads[0]["MIDSV"] = reads[0]["MIDSV"].replace("=T,", "*TC,", 1)
    labels = local_insertion_labels(reads, control, site())
    assert labels == [0] * 12 + [1] * 10
    assert labels == local_insertion_labels(reads[::-1], control, site())[::-1]


def test_different_bases_and_weak_errors(control):
    reads = records("A", 70) + records("C", 25) + records("G", 5)
    assert local_insertion_labels(reads, control, site()) == [0] * 70 + [1] * 25 + [0] * 5


@pytest.mark.parametrize("bases", ["", "N", "T" * 21])
def test_missing_ambiguous_or_long(control, bases):
    assert local_insertion_labels(records("A", 12) + records(bases, 10), control, site()) is None


def test_fallback_with_competing_evidence(control):
    reads = records("A", 60) + records("AT", 40)
    loci = site()
    loci[7] = {"*"}
    assert local_insertion_labels(reads, control, loci) is None
    assert local_insertion_labels(records("A", 90) + records("T", 20)[::2], control, site()) is None
    assert local_insertion_labels(records("A", 100) + records("T", 9), control, site()) is None
    assert local_insertion_labels(records("A", 1800) + records("T", 10), control, site()) is None
    for rows in (records("", 8), records("A", 20), records("", 20)[::2]):
        fileio.write_jsonl(rows, control)
        assert local_insertion_labels(reads, control, site()) is None


def test_expand_when_equivalent_gap_is_outside_initial_window(tmp_path):
    ref = "T" + "A" * 13 + "CG"

    def rows(pos, ins, n):
        tags = ["=" + b for b in ref]
        tags[pos] = ins + tags[pos]
        return [{"STRAND": "+-"[i % 2], "MIDSV": ",".join(tags)} for i in range(n)]

    p = tmp_path / "control.jsonl"
    fileio.write_jsonl(rows(7, "", 20), p)
    loci = [{"+"} if i == 7 else set() for i in range(len(ref))]
    reads = rows(7, "+A|", 8) + rows(1, "+A|", 4) + rows(7, "+G|", 10)
    assert local_insertion_labels(reads, p, loci) == [0] * 12 + [1] * 10
    assert local_insertion_labels(reads + rows(7, "", 1), p, loci) is None


def test_substitution_background_and_distinct_lengths(control):
    major = records("A", 19900)
    assert local_insertion_labels(major + records("G", 100), control, site()) is None
    assert local_insertion_labels(major + records("AT", 100), control, site()) == [0] * 19900 + [1] * 100


def test_measured_error_rates(control):
    reads = records("A", 1900) + records("C", 30)
    assert classify(reads, control, site(), {}) is None
    assert classify(reads, control, site(), dict.fromkeys(RATES, 0.02)) is None
    assert classify(reads, control, site(), dict.fromkeys(RATES, 0.001)) == [0] * 1900 + [1] * 30


def test_flank_signal_falls_back(control):
    other = records("G", 20)
    for read in other:
        read["MIDSV"] = read["MIDSV"].replace("=C,", "*CA,")
    assert classify(records("A", 100) + other, control, site(), RATES) is None


def test_multiple_supported_coordinates_require_a_common_anchor(tmp_path):
    ref = "AGTACTGCGTAGCAT"

    def rows(pos, ins, n):
        tags = ["=" + b for b in ref]
        tags[pos] = ins + tags[pos]
        return [{"STRAND": "+-"[i % 2], "MIDSV": ",".join(tags)} for i in range(n)]

    p = tmp_path / "control.jsonl"
    fileio.write_jsonl(rows(7, "", 20), p)
    loci = [{"+"} if i in {5, 6, 7} else set() for i in range(len(ref))]
    common = rows(7, "+A|", 14) + rows(7, "+T|", 10)
    assert local_insertion_labels(common, p, loci) == [0] * 14 + [1] * 10
    assert local_insertion_labels(common[::-1], p, loci) == [1] * 10 + [0] * 14
    distinct = rows(5, "+A|", 14) + rows(7, "+T|", 10)
    assert local_insertion_labels(distinct, p, loci) is None
    loci[12] = {"+"}
    assert local_insertion_labels(common, p, loci) is None


@pytest.mark.parametrize("offset", [-14, -9, 10, 16])
def test_only_expand_toward_a_displaced_insertion(tmp_path, offset):
    ref = "T" + "A" * 45 + "G"
    site = 23
    loci = [{"+"} if i == site else set() for i in range(len(ref))]

    def rows(i, ins, n):
        tags = ["=" + b for b in ref]
        tags[i] = ins + tags[i]
        return [{"STRAND": "+-"[j % 2], "MIDSV": ",".join(tags)} for j in range(n)]

    p = tmp_path / "control.jsonl"
    fileio.write_jsonl(rows(site, "", 20), p)
    common = rows(site, "+A|", 64) + rows(site, "+C|", 36)
    shifted = rows(site + offset, "+A|", 1)
    reads = common + shifted
    expected = [0] * 64 + [1] * 36 + [0]
    assert local_insertion_labels(reads, p, loci) == expected
    assert local_insertion_labels(reads[::-1], p, loci) == expected[::-1]
    for bad in (rows(site, "", 1), rows(1, "+A|", 1), rows(site + offset, "+N|", 1)):
        assert local_insertion_labels(common + bad, p, loci) is None
    ambiguous = shifted[0].copy()
    tags = ambiguous["MIDSV"].split(",")
    tags[site - offset] = "+G|=A"
    ambiguous["MIDSV"] = ",".join(tags)
    assert local_insertion_labels(common + [ambiguous], p, loci) is None
    fileio.write_jsonl(rows(site + offset, "+A|", 20), p)
    assert local_insertion_labels(reads, p, loci) is None
