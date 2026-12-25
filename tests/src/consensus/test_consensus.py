from src.DAJIN2.core.consensus.consensus import (
    adjust_to_100_percent,
    adopt_most_common_combination,
    call_percentage,
)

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


def _adopt(
    reads: list[str],
    mutation_loci: list[set[str]],
    mutation_loci_cluster: list[set[str]],
    control_percentages: tuple[float, ...] = (0, 0, 0, 0, 0),
) -> list[str]:
    midsv_tags = [read.split(",") for read in reads]
    cons_percentage = call_percentage(midsv_tags, mutation_loci_cluster, "ATCAG")
    adopted = adopt_most_common_combination(cons_percentage, midsv_tags, mutation_loci, control_percentages)
    return [max(percentages, key=percentages.get) for percentages in adopted]


def test_errors_at_substitutions_are_not_reported_as_the_control_sequence():
    """No reads have TCA, which is regarded as the most frequent base at each locus."""
    combinations = {"-T,*CG,=A": 3, "*TG,=C,-A": 2, "=T,-C,-A": 2, "*TG,*CG,=A": 2, "*TA,=C,*AG": 2, "=T,=C,*AC": 1}
    reads = [f"=A,{tags},=G" for tags, count in combinations.items() for _ in range(count)]
    mutation_loci = [set(), {"*", "-"}, {"*", "-"}, {"*", "-"}, set()]
    expected = ["=A", "-T", "*CG", "=A", "=G"]
    assert _adopt(reads, mutation_loci, [set()] * 5) == expected
    assert _adopt(reads[::-1], mutation_loci, [set()] * 5) == expected
    # Loci at which the sample has no mutations are not changed
    assert _adopt(reads, [set()] * 5, [set()] * 5) == ["=A", "=T", "=C", "=A", "=G"]


def test_consensus_supported_by_reads_is_not_changed():
    mutation_loci = [set(), {"*"}, {"*"}, {"*"}, set()]
    reads = ["=A,*TG,*CA,*AC,=G"] * 6 + ["=A,=T,*CA,*AC,=G"] * 2 + ["=A,*TG,=C,=A,=G"] * 2
    assert _adopt(reads, mutation_loci, mutation_loci) == ["=A", "*TG", "*CA", "*AC", "=G"]
    # All the reads have different errors
    reads = ["=A,-T,*CG,=A,=G", "=A,*TG,=C,-A,=G", "=A,=T,-C,*AG,=G"]
    assert _adopt(reads, mutation_loci, [set()] * 5) == ["=A", "=T", "=C", "=A", "=G"]


def test_mutations_are_adopted_when_they_are_as_common_as_the_original_base():
    reads = ["=A,=T,=C,=A,=G"] * 4 + ["=A,=T,*CA,=A,=G"] * 4 + ["=A,=T,*CG,=A,=G"] * 3
    mutation_loci = [set(), set(), {"*"}, set(), set()]
    assert _adopt(reads, mutation_loci, mutation_loci) == ["=A", "=T", "*CA", "=A", "=G"]
    # The original base in half of the reads is not changed
    assert _adopt(reads[:8], mutation_loci, mutation_loci) == ["=A", "=T", "=C", "=A", "=G"]


def test_errors_as_frequent_as_in_the_control_are_not_adopted():
    """Most of the reads have a deletion in a homopolymer, but so do the control reads."""
    reads = ["=A,-T,=C,=A,=G"] * 6 + ["=A,=T,=C,=A,=G"] * 4
    mutation_loci = [set(), {"-"}, set(), set(), set()]
    assert _adopt(reads, mutation_loci, [set()] * 5, (0, 55, 0, 0, 0)) == ["=A", "=T", "=C", "=A", "=G"]
    assert _adopt(reads, mutation_loci, [set()] * 5, (0, 5, 0, 0, 0)) == ["=A", "-T", "=C", "=A", "=G"]


def test_consensus_with_mutations_is_not_changed():
    """The cluster has a substitution, and the reads have different deletions. No reads have only a part of them."""
    reads = ["=A,*TG,-C,-A,=G"] * 4 + ["=A,*TG,=C,-A,-G"] * 3 + ["=A,*TG,=C,=A,=G"] * 3
    mutation_loci = [set(), {"*"}, {"-"}, {"-"}, {"-"}]
    assert _adopt(reads, mutation_loci, [set(), {"*"}, set(), set(), set()]) == ["=A", "*TG", "=C", "=A", "=G"]
