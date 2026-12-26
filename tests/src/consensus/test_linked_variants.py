from collections import Counter

import pytest

from DAJIN2.core.consensus.consensus import call_percentage
from DAJIN2.core.consensus.linked_variants import (
    restore_shared_insertions,
    select_linked_calls,
    split_linked_variants,
)


def reads_for(patterns):
    return [{"LABEL": 1, "MIDSV": tags, "STRAND": "+-"[j % 2]} for tags, n in patterns.items() for j in range(n)]


@pytest.mark.parametrize(
    "patterns",
    [
        {"+T|=C,=G": 10, "+T|*CA,=G": 10},
        {"+T|*GA,=T": 10, "=G,+A|=T": 10},
        {"*GA,*GA,*GA": 8, "*GA,*GC,*GC": 6, "*GC,*GA,*GC": 6},
    ],
)
def test_split_repeated_sequences_before_counting(patterns):
    reads = reads_for(patterns)
    split_linked_variants(reads)
    assert sorted(Counter(r["LABEL"] for r in reads).values()) == sorted(patterns.values())
    assert len({(r["LABEL"], r["MIDSV"]) for r in reads}) == len(patterns)
    reversed_reads = reads_for(dict(reversed(patterns.items())))
    split_linked_variants(reversed_reads)
    assert {(r["LABEL"], r["MIDSV"]) for r in reversed_reads} == {(r["LABEL"], r["MIDSV"]) for r in reads}


def test_keep_weak_or_one_strand_patterns_together():
    for n in [4, 10]:
        reads = reads_for({"+T|*GA,=T": 10, "=G,+A|=T": n})
        if n == 10:
            for read in reads:
                read["STRAND"] = "+"
        split_linked_variants(reads)
        assert {r["LABEL"] for r in reads} == {1}


def test_shared_insertion_excludes_co_occurring_insertions():
    rows = [["+T|*GA", "=T"], ["=G", "+A|=T"]] * 3
    loci = [set(), set()]
    restore_shared_insertions(rows, loci)
    assert loci == [{"+"}, {"+"}]
    rows[:2] = [["=G", "=T"], ["+T|*GA", "+A|=T"]]
    loci = [set(), set()]
    restore_shared_insertions(rows, loci)
    assert loci == [set(), set()]


@pytest.mark.parametrize("patterns", [{"ACA": 8, "CAC": 8, "TAA": 4}, {"AAA": 8, "ACC": 6, "CAC": 6}])
def test_unsupported_local_majority_in_two_separate_regions(patterns):
    rows = []
    for s, n in patterns.items():
        tags = ["*G" + x for x in s]
        rows.extend([tags + ["=G"] * 31 + tags] * n)
    ref = "G" * len(rows[0])
    percentages = call_percentage(rows, [{"*"}] * len(ref), ref)
    calls = [max(p, key=p.get) for p in percentages]
    assert calls not in rows
    assert select_linked_calls(calls, percentages, iter(rows), ref)
    assert calls in rows


def test_keep_supported_majority():
    rows = [["*GA", "*GC"]] * 4 + [["*GC", "*GA"]] * 3
    percentages = call_percentage(rows, [{"*"}] * 2, "GG")
    calls = ["*GA", "*GC"]
    assert not select_linked_calls(calls, percentages, iter(rows), "GG")
    assert calls == rows[0]


@pytest.mark.parametrize("unknown", ["+N|=C", "+T|*CN", "+n|=C"])
def test_unknown_does_not_found_an_allele(unknown):
    reads = reads_for({"+T|=C,=G": 15, unknown + ",=G": 5})
    split_linked_variants(reads)
    assert {read["LABEL"] for read in reads} == {1}


def test_unread_insertion_still_supports_length():
    rows = [["+T|*GA", "=T"]] * 10 + [["=G", "+A|=T"]] * 9 + [["=G", "+N|=T"]]
    loci = [set(), set()]
    restore_shared_insertions(rows, loci)
    assert loci == [{"+"}, {"+"}]
    reads = reads_for({"+T|*GA,=T": 10, "=G,+A|=T": 9, "=G,+N|=T": 1})
    split_linked_variants(reads)
    assert sorted(Counter(r["LABEL"] for r in reads).values()) == [10, 10]


def test_distant_errors_do_not_change_insertion_groups():
    reads = reads_for({"+T|=C,=G": 10, "+T|*CA,=G": 10})
    for i, read in enumerate(reads):
        read["MIDSV"] += ",=A" * 40 + (",*AG" if i == 1 else ",=A")
    split_linked_variants(reads)
    assert sorted(Counter(r["LABEL"] for r in reads).values()) == [10, 10]


@pytest.mark.parametrize("last", ["C", "N"])
def test_rare_alternative_below_twenty_percent_still_checks_support(last):
    patterns = ["AAC"] * 3 + ["AA" + last] + ["ACA"] * 8 + ["CAA"] * 9
    rows = [["*G" + base for base in s] for s in patterns]
    percentages = call_percentage(rows, [{"*"}] * 3, "GGG")
    calls = [max(p, key=p.get) for p in percentages]
    assert calls == ["*GA"] * 3
    assert select_linked_calls(calls, percentages, rows, "GGG")
    assert calls == ["*GC", "*GA", "*GA"]


@pytest.mark.parametrize("last", [["*GN", "+A|=T"], ["=G", "=T"]])
def test_adjacent_anchors_keep_length_with_one_incomplete_read(last):
    rows = [["+T|*GA", "=T"]] * 10 + [["=G", "+A|=T"]] * 9 + [last]
    for order in (rows, rows[::-1]):
        loci = [{"+"}, set()]
        pairs = restore_shared_insertions(order, loci)
        assert pairs == {0}
        percentages = call_percentage(order, loci, "GT")
        calls = ["=G", "=T"]
        assert select_linked_calls(calls, percentages, order, "GT", pairs)
        assert calls == rows[0]


@pytest.mark.parametrize("tag", ["+N|=C", "+T|*CN"])
def test_upstream_split_only_due_to_one_unknown(tag):
    reads = reads_for({"+T|=C,=G": 15, tag + ",=G": 5})
    for read in reads[-5:]:
        read["LABEL"] = 2
    split_linked_variants(reads)
    assert {r["LABEL"] for r in reads} == {1}


@pytest.mark.parametrize("other", ["+C|=C", "+T|=C"])
def test_keep_ambiguous_or_cross_allele_clusters(other):
    reads = []
    for label, tag in enumerate(["+T|=C", other, "+N|=C"], 1):
        for read in reads_for({tag + ",=G": 5 if label == 3 else 15}):
            read["LABEL"] = label
            read["ALLELE"] = "different" if label == 3 and other == "+T|=C" else "control"
            reads.append(read)
    split_linked_variants(reads)
    assert {r["LABEL"] for r in reads} == {1, 2, 3}


def test_warn_when_ambiguous_read_prevents_split_but_representative_is_supported():
    rows = [["+T|*GA", "=T"]] * 10 + [["=G", "+A|=T"]] * 9 + [["*GN", "+A|=T"]]
    calls = rows[0].copy()
    percentages = call_percentage(rows, [{"*", "+"}, {"+"}], "GT")
    assert select_linked_calls(calls, percentages, rows, "GT", {0})
    assert calls == rows[0]


def test_upstream_merge_does_not_use_imputed_support():
    patterns = {"+T|=C,=G": 10, "+N|=C,=G": 5, "+T|*CN,=G": 11}
    for order in (patterns, dict(reversed(patterns.items()))):
        reads = reads_for(order)
        for read in reads:
            read["LABEL"] = list(patterns).index(read["MIDSV"]) + 1
        split_linked_variants(reads)
        assert Counter(r["LABEL"] for r in reads) == {1: 15, 3: 11}


@pytest.mark.parametrize("n,expected", [(1, {0}), (4, {0}), (5, {0}), (9, {0})])
def test_one_insertion_length_dominates(n, expected):
    rows = [["+T|*GA", "=T"]] * 10 + [["=G", "+A|=T"]] * (10 - n) + [["=G", "+A|+A|=T"]] * n
    for order in (rows, rows[::-1]):
        loci = [set(), set()]
        pairs = restore_shared_insertions(order, loci)
        assert pairs == expected
        if pairs:
            percentages = call_percentage(order, loci, "GT")
            calls = ["=G", "=T"]
            assert select_linked_calls(calls, percentages, order, "GT", pairs)
            assert calls == rows[0]


def test_one_remote_error_does_not_remove_an_alternative_for_an_unknown():
    reads = []
    for label, (base, count) in enumerate([("T", 15), ("C", 11), ("N", 5)], 1):
        for read in reads_for({"+" + base + "|=A" + ",=C" * 59: count}):
            read["LABEL"] = label
            reads.append(read)
    reads[15]["MIDSV"] = reads[15]["MIDSV"][:-2] + "*CA"
    split_linked_variants(reads)
    assert Counter(r["LABEL"] for r in reads) == {1: 15, 2: 11, 3: 5}


def test_warning_for_pooled_insertions_at_one_anchor():
    rows = [["+T|=C"]] * 10 + [["+T|*CA"]] * 9 + [["+G|=C"]]
    calls = rows[0].copy()
    assert select_linked_calls(calls, call_percentage(rows, [{"+"}], "C"), rows, "C")
    assert calls == rows[0]


@pytest.mark.parametrize("split", [True, False])
def test_length_support_precedes_matching_one_frequent_pattern(split):
    rows = []
    for base in "ACGT":
        rows.extend([[f"+{base}|=G", "=T"]] * 2)
        rows.extend(([["=G", f"+{base}|=T"]] if split else [[f"+{base}|*GA", "=T"]]) * 2)
    rare = ["+A|+A|=G", "=T"]
    rows += [rare] * 4
    for order in (rows, rows[::-1]):
        loci = [{"+"}, {"+"}]
        pairs = restore_shared_insertions(order, loci)
        percentages = call_percentage(order, loci, "GT")
        calls = rare.copy()
        assert select_linked_calls(calls, percentages, order, "GT", pairs)
        assert calls in rows
        assert sum(tag.count("|") for tag in calls) == 1


def test_warn_when_no_length_has_a_majority():
    rows = [["+T|*GA", "=T"]] * 10 + [["=G", "+A|+A|=T"]] * 10
    loci = [set(), set()]
    pairs = restore_shared_insertions(rows, loci)
    calls = ["=G", "=T"]
    percentages = call_percentage(rows, loci, "GT")
    assert select_linked_calls(calls, percentages, rows, "GT", pairs)
    assert calls in rows


@pytest.mark.parametrize("count", [15, 16])
def test_insertion_presence_threshold_is_independent_of_length(count):
    rows = [["+T|*GA", "=T"]] * 8 + [["=G", "+A|+A|=T"]] * (count - 8) + [["=G", "=T"]] * (20 - count)
    loci = [set(), set()]
    assert restore_shared_insertions(rows, loci) == ({0} if count == 16 else set())
