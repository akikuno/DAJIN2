from itertools import permutations

import pytest

from src.DAJIN2.core.consensus.consensus import (
    adjust_to_100_percent,
    call_percentage,
    convert_to_strandless_mutation,
    prioritize_common_tags,
)
from src.DAJIN2.core.consensus.linked_variants import ClusterTags, restore_shared_insertions
from src.DAJIN2.utils.midsv_handler import call_sequence

###########################################################
# adjust_to_100_percent
###########################################################


def test_adjust_to_100_percent():
    test = [{"=A": 25, "=C": 25}, {"=N": 100}]
    expected = [{"=A": 50, "=C": 50}, {"=N": 100}]
    assert adjust_to_100_percent(test) == expected


def test_adjust_to_100_percent_float():
    test = [{"A": 20.1, "C": 19.9}]
    expected = [{"A": 50.25, "C": 49.75}]
    assert adjust_to_100_percent(test) == expected


###########################################################
# call_percentage
###########################################################


def test_call_percentage():
    midsv_tags = [["+A|=C", "-T", "=C", "=A", "=T"], ["-C", "=T", "=C", "*AT", "*TA"]]
    mutation_loci = [{"+", "-"}, {"-"}, {}, {}, {"*"}]
    sequence = "CTCAT"
    expected_output = [
        {"+A|=C": 50.0, "-C": 50.0},
        {"-T": 50.0, "=T": 50.0},
        {"=C": 100.0},
        {"=A": 100.0},
        {"=T": 50.0, "*TA": 50.0},
    ]
    assert call_percentage(midsv_tags, mutation_loci, sequence) == expected_output


def test_call_percentage_retains_inversion_at_sequence_errors():
    midsv_tags = [["=A", "+G|=c", "*ag", "-t"], ["=A", "=c", "=a", "=t"]]
    assert call_percentage(midsv_tags, [set()] * 4, "ACAT") == [
        {"=A": 100.0},
        {"=c": 100.0},
        {"=a": 100.0},
        {"=t": 100.0},
    ]


@pytest.mark.parametrize(
    "tags, expected",
    [
        (["*GA", "*GC", "=G"], "G"),
        (["-G", "=G"], "G"),
        (["*GC", "*GA"], "A"),
        (["-G", "*GA", "*GA"], "A"),
    ],
)
def test_consensus_does_not_depend_on_the_order_of_reads(tags, expected):
    for reads in permutations(tags):
        cons_percentage = call_percentage([[tag] for tag in reads], [{"-", "*"}], "G")
        assert call_sequence(cons_percentage) == expected


@pytest.mark.parametrize("major, expected", [("-G", ""), ("=G", "G"), ("*GC", "G")])
def test_tied_tags_are_selected_by_all_the_clusters_of_the_allele(major, expected):
    """The reads with the same number of two tags are more likely to have the tag of the major allele."""
    minor = [{"MIDSV": tag} for tag in ("=G", "-G", "-G", "=G")]
    others = [{"MIDSV": major}] * 10
    cons_percentages = [
        call_percentage([[read["MIDSV"]] for read in reads], [{"-", "*"}], "G") for reads in (minor, others)
    ]
    prioritize_common_tags(cons_percentages, [minor, others], [[{"-", "*"}]] * 2, "G")
    assert call_sequence(cons_percentages[0]) == expected
    assert cons_percentages[0][0] == {"-G": 50, "=G": 50}


def test_untied_tags_are_not_changed_by_the_other_clusters():
    clusters = [[{"MIDSV": tag} for tag in tags] for tags in (["=G", "=G", "-G"], ["-G"] * 10)]
    cons_percentages = [call_percentage([[read["MIDSV"]] for read in reads], [{"-"}], "G") for reads in clusters]
    prioritize_common_tags(cons_percentages, clusters, [[{"-"}]] * 2, "G")
    assert call_sequence(cons_percentages[0]) == "G"


@pytest.mark.parametrize(
    "others, expected",
    [
        ([], {"AAGT"}),
        (["=A,=C,=G,=T"], {"AAGT"}),
        (["=A,*CA,=G,=T"], {"AAGT"}),
        (["=A,=C,*GA,=T"], {"ACAT"}),
        (["=A,*CA,*GA,=T"], {"AAGT"}),
    ],
)
def test_tied_tags_at_two_loci_are_selected_from_the_same_reads(others, expected):
    """A half of the reads have a mutation, and the others have another mutation. No read has both or neither of them."""
    mutation_loci = [{"*"}] * 4
    results = set()
    for reads in set(permutations(["=A,*CA,=G,=T"] * 3 + ["=A,=C,*GA,=T"] * 3)):
        clusters = [[{"MIDSV": midsv} for midsv in midsvs] for midsvs in (reads, others * 10) if midsvs]
        cons_percentages = [
            call_percentage([read["MIDSV"].split(",") for read in cluster], mutation_loci, "ACGT")
            for cluster in clusters
        ]
        prioritize_common_tags(cons_percentages, clusters, [mutation_loci] * len(clusters), "ACGT")
        results.add(call_sequence(cons_percentages[0]))
    assert results == expected


def test_tied_tags_are_selected_by_the_other_clusters_when_the_reads_have_various_errors():
    """Four reads share two deletions. The others have the original bases, but some of them have different errors."""
    mutation_loci = [{"-", "*"}] * 2
    reads = ["-A,-C"] * 4 + ["=A,=C"] * 2 + ["=A,*CG", "=A,*CT", "*AC,=C", "*AT,=C"]
    clusters = [[{"MIDSV": midsv} for midsv in midsvs] for midsvs in (reads, ["=A,=C"] * 50)]
    cons_percentages = [
        call_percentage([read["MIDSV"].split(",") for read in cluster], mutation_loci, "AC") for cluster in clusters
    ]
    prioritize_common_tags(cons_percentages, clusters, [mutation_loci] * 2, "AC")
    assert call_sequence(cons_percentages[0]) == "AC"


def test_tied_tags_are_selected_when_no_read_has_all_of_them():
    """Unknown bases and the tags that are not tied are complemented by the other reads."""
    reads = ["*CA,=N", "*CA,=N", "=C,=N", "=C,=N", "=N,*GA", "=N,*GA", "=N,=G", "=N,=G"]
    cluster = [{"MIDSV": midsv} for midsv in reads]
    cons_percentages = [call_percentage([midsv.split(",") for midsv in reads], [{"*"}] * 2, "CG")]
    prioritize_common_tags(cons_percentages, [cluster], [[{"*"}] * 2], "CG")
    assert call_sequence(cons_percentages[0]) == "CG"


@pytest.mark.parametrize("tag, other", [("*CT", "*GA"), ("-C", "-G"), ("+A|+C|=G", "+G|+T|=A"), ("*ct", "*GA")])
def test_convert_to_strandless_mutation(tag, other):
    assert convert_to_strandless_mutation(tag) == convert_to_strandless_mutation(other)


def test_tied_tags_do_not_depend_on_the_strand():
    """The complement of the reverse sequence of AAGT is ACTT, and that of ACAT is ATGT."""
    results = []
    for reads in (["=A,*CA,=G,=T"] * 3 + ["=A,=C,*GA,=T"] * 3, ["=A,=C,*GT,=T"] * 3 + ["=A,*CT,=G,=T"] * 3):
        cluster = [{"MIDSV": midsv} for midsv in reads]
        cons_percentages = [call_percentage([midsv.split(",") for midsv in reads], [{"*"}] * 4, "ACGT")]
        prioritize_common_tags(cons_percentages, [cluster], [[{"*"}] * 4], "ACGT")
        results.append(call_sequence(cons_percentages[0]))
    assert results == ["AAGT", "ACTT"]


def _call_consensus_of_tied_tags(reads, mutation_loci, sequence):
    cluster = [{"MIDSV": midsv} for midsv in reads]
    cons_percentages = [call_percentage([midsv.split(",") for midsv in reads], mutation_loci, sequence)]
    prioritize_common_tags(cons_percentages, [cluster], [mutation_loci], sequence)
    return call_sequence(cons_percentages[0])


def test_tied_tags_are_consistent_with_the_untied_tags():
    """The reads with C at the tied loci have C at the last locus, at which A is more frequent."""
    reads = ["*GA,*GA,*GA"] * 4 + ["*GC,*GC,*GC"] * 4 + ["*GA,*GC,*GA", "*GC,*GA,*GA"]
    for sequence in (reads, reads[::-1]):
        assert _call_consensus_of_tied_tags(sequence, [{"*"}] * 3, "GGG") == "AAA"


def test_mutations_that_differ_only_in_strand_do_not_depend_on_the_strand():
    """AC and GT are the reverse complement of each other, so that only the surrounding sequence distinguishes them."""
    forward = ["=A,*CA,*GC,=A"] * 4 + ["=A,*CG,*GT,=A"] * 4
    reverse = ["=T,*CG,*GT,=T"] * 4 + ["=T,*CA,*GC,=T"] * 4
    result = _call_consensus_of_tied_tags(forward, [{"*"}] * 4, "ACGA")
    result_reversed = _call_consensus_of_tied_tags(reverse, [{"*"}] * 4, "TCGT")
    assert result_reversed.translate(str.maketrans("ACGT", "TGCA"))[::-1] == result


def test_tied_tags_prefer_a_read_supporting_all_majorities():
    # Reads with T and G at the tied ends disagree at different internal loci.
    reads = ["-T,*CA,*AG,*AC,*GT"] * 2 + ["=T,*CG,-A,*AC,=G", "=T,*CA,*AG,*AG,=G"]
    for order in (reads, reads[::-1]):
        assert _call_consensus_of_tied_tags(order, [{"*", "-"}] * 5, "TCAAG") == "AGCT"


def test_unknown_base_does_not_count_as_support_for_a_majority():
    reads = ["=A,=N", "=A,*CT", "*AG,=C", "*AG,=C"]
    assert _call_consensus_of_tied_tags(reads, [{"*"}] * 2, "AC") == "GC"


def test_mixed_unknown_bases_remain_unknown():
    assert call_percentage([["=n"], ["=N"]], [set()], "A") == [{"=N": 100.0}]


def test_cluster_tags_can_be_scanned_for_insertions_then_counted():
    rows = [["=A", "+T|=C", "=G"], ["=A", "=C", "+T|=G"]] * 5
    tags = ClusterTags([{"MIDSV": ",".join(row)} for row in rows])
    loci = [set() for _ in range(3)]
    assert restore_shared_insertions(tags, loci) == {1}
    assert call_percentage(tags, loci, "ACG") == [
        {"=A": 100.0},
        {"=C": 50.0, "+T|=C": 50.0},
        {"=G": 50.0, "+T|=G": 50.0},
    ]


def test_percentage_stops_at_shortest_read():
    rows = [["=A", "=C"], ["=A"], ["=N", "=C"]]
    assert call_percentage(rows, [set(), set()], "AC") == [{"=A": 100.0}]
