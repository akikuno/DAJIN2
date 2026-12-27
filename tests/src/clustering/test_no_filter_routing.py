"""Verify that unfiltered recovery is opt-in and does not affect designed allele calls."""

import random

import pytest

from DAJIN2.core.clustering import label_extractor as target
from DAJIN2.utils import fileio
from DAJIN2.utils.allele_handler import to_allele_key


def rows(name, rep, ins, pos=4):
    tags = ["=" + x for x in "TGATCGTAC"]
    tags[pos] = "".join("+" + x + "|" for x in ins) + tags[pos]
    return [
        {
            "ALLELE": name,
            "MIDSV": ",".join(tags),
            "STRAND": "+-"[i % 2],
            "QNAME": f"{name}_{ins}_{i}",
        }
        for i in range(rep)
    ]


def setup_files(tmp, name, knockin):
    key = to_allele_key(name)
    loci = tmp / "sample" / "mutation_loci" / key
    loci.mkdir(parents=True)
    fileio.save_pickle([set() for _ in range(9)], loci / "mutation_loci.pickle")
    fileio.save_pickle({}, loci / "substitution_errors.pickle")
    if knockin:
        p = tmp / "sample" / "knockin_loci" / key
        p.mkdir(parents=True)
        fileio.save_pickle({4}, p / "knockin.pickle")
    p = tmp / "control" / "midsv" / key
    p.mkdir(parents=True)
    fileio.write_jsonl(rows("control", 20, ""), p / "control_midsv.jsonl")


@pytest.fixture
def context(tmp_path, monkeypatch):
    monkeypatch.setattr(
        target, "count_strand_distribution", lambda _: {"+": 50, "-": 50}
    )
    monkeypatch.setattr(target, "load_error_rates_of_control", lambda *_: ({}, {}))
    return tmp_path


@pytest.mark.parametrize(
    "name,knockin,options",
    [
        ("control", False, {}),
        ("control", False, {"no_filter": False}),
        ("control", True, {"no_filter": True}),
        ("designed", False, {"no_filter": True}),
    ],
)
def test_disabled_outside_unfiltered_control(
    context, monkeypatch, name, knockin, options
):
    setup_files(context, name, knockin)
    for func in (
        "complete_patterns",
        "local_insertion_labels",
        "stable_single_insertion",
        "projected_labels",
    ):
        monkeypatch.setattr(
            target, func, lambda *args, **kwargs: pytest.fail("Wrong route")
        )
    reads = rows(name, 60, "G") + rows(name, 40, "GA")
    assert (
        target.extract_labels(reads, context, "sample", "control", **options)
        == [1] * 100
    )


@pytest.mark.parametrize("seed", [31, 43])
def test_unfiltered_preserves_both_lengths_and_group_identity(context, seed):
    for name in ("alpha", "control", "omega"):
        setup_files(context, name, False)
    reads = (
        rows("control", 60, "G")
        + rows("control", 40, "GA")
        + rows("alpha", 20, "")
        + rows("omega", 20, "")
    )
    random.Random(seed).shuffle(reads)
    labels = target.extract_labels(reads, context, "sample", "control", no_filter=True)
    assert len(labels) == len(reads)
    actual = {}
    for label, row in zip(labels, reads, strict=True):
        actual.setdefault(label, set()).add((row["ALLELE"], row["MIDSV"].count("+")))
    assert sorted(actual) == [1, 2, 3, 4]
    assert all(len(group) == 1 for group in actual.values())
    assert set.union(*actual.values()) == {
        ("alpha", 0),
        ("control", 1),
        ("control", 2),
        ("omega", 0),
    }
