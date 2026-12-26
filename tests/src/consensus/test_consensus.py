from itertools import permutations

import pytest

from src.DAJIN2.core.consensus.consensus import (
    adjust_to_100_percent,
    call_percentage,
    convert_to_strandless_mutation,
    prioritize_common_tags,
)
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
    """Three reads share the deletions, whereas those without them have different errors at the other locus."""
    mutation_loci = [{"-", "*"}] * 3
    reads = ["-A,-C,=G"] * 3 + ["=A,=C,-G", "=A,=C,*GT", "=A,=C,=G", "-A,*CG,=G", "*AT,-C,=G"]
    reads += ["=A,*CT,=G", "*AC,=C,=G"]
    clusters = [[{"MIDSV": midsv} for midsv in midsvs] for midsvs in (reads, ["=A,=C,=G"] * 50)]
    cons_percentages = [
        call_percentage([read["MIDSV"].split(",") for read in cluster], mutation_loci, "ACG") for cluster in clusters
    ]
    prioritize_common_tags(cons_percentages, clusters, [mutation_loci] * 2, "ACG")
    assert call_sequence(cons_percentages[0]) == "ACG"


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
