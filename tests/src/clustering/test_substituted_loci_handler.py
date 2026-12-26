import random
import tracemalloc
from collections import Counter

import pytest

from DAJIN2.core.clustering.substituted_loci_handler import (
    calc_substitution_error_rates,
    extract_errors_at_substitutions,
    find_reads_without_substitutions,
    realign_around_substitutions,
    restore_reversions,
    restore_substitutions,
)

MUTATION_LOCI = [set(), {"*"}, set(), set()]
ERROR_RATES = {"*GC": 0.005, "*GT": 0.005}
# The rate of the loss of a base depends on the length of the homopolymer
LOSS_RATES = {(base, length): [0.03 * length - 0.02] * 10 for base in "ACGT" for length in (1, 2, 3)}


def create_reads(counts: dict[str, int]) -> list[dict]:
    return [{"QNAME": tag, "MIDSV": f"=G,{tag},=C,=A"} for tag, count in counts.items() for _ in range(count)]


def restore(counts: dict[str, int], num_deletions_control: int = 1, sequence: str = "GTCA") -> set[str]:
    """Return the tags that are replaced with the substitution."""
    count_control = {"=": [100] * 4, "+": [0] * 4, "-": [num_deletions_control] * 4, "*": [0] * 4}
    reads = create_reads(counts)
    restored = restore_substitutions(
        reads, extract_errors_at_substitutions(reads, MUTATION_LOCI, count_control, sequence, ERROR_RATES, LOSS_RATES)
    )
    assert reads == create_reads(counts)
    assert [read["QNAME"] for read in restored] == [read["QNAME"] for read in reads]
    return {
        tag
        for tag in counts
        if not tag.startswith("*TG")
        and all(read["MIDSV"] == "=G,*TG,=C,=A" for read in restored if read["QNAME"] == tag)
    }


@pytest.mark.parametrize(
    "counts, expected",
    [
        # All the reads have the substitution, and some of them have errors at the base
        ({"*TG": 180, "-T": 12, "*TC": 3, "+A|*TG": 3, "=T": 2}, {"-T", "*TC", "+A|*TG"}),
        # The third base is too frequent
        ({"*TG": 180, "*TC": 20}, set()),
        # Half of the reads have the substitution
        ({"*TG": 90, "-T": 10, "*TC": 3, "=T": 97}, {"-T"}),
        # Reads with the same base as the control can be derived from the control allele
        ({"*TG": 190, "=T": 10}, set()),
        # Unknown bases are not errors
        ({"*TG": 190, "=N": 10}, set()),
        # Frequent mutations are not errors
        ({"*TG": 100, "-T": 50, "*TC": 30, "+A|*TG": 20}, set()),
        # Deletions of the same base can be induced by genome editing
        ({"*TG": 100, "-T": 20, "=T": 80}, set()),
        # The substitution is too rare to explain the deletions
        ({"*TG": 10, "-T": 10, "=T": 180}, set()),
        # No substitution
        ({"-T": 10, "=T": 190}, set()),
    ],
)
def test_errors_at_substituted_bases_are_restored(counts, expected):
    assert restore(counts) == expected


def test_deletions_as_frequent_as_in_the_control_are_not_restored():
    counts = {"*TG": 100, "-T": 8, "=T": 92}
    assert restore(counts, num_deletions_control=0) == {"-T"}
    assert restore(counts, num_deletions_control=10) == set()


def test_deletions_are_restored_according_to_the_length_of_the_homopolymer():
    counts = {"*TG": 185, "-T": 15}
    assert restore(counts, sequence="GTCA") == {"-T"}
    assert restore(counts, sequence="ATCA") == set()
    assert restore({"*TG": 197, "-T": 3}, sequence="ATCA") == {"-T"}


def test_longer_deletions_are_not_restored():
    reads = [{"MIDSV": "=G,*TG,=C,=A"}] * 90 + [{"MIDSV": "=G,-T,-C,=A"}] * 10
    count_control = {"=": [100] * 4, "+": [0] * 4, "-": [0] * 4, "*": [0] * 4}

    assert extract_errors_at_substitutions(reads, MUTATION_LOCI, count_control, "GTCA", ERROR_RATES, LOSS_RATES) == {}
    assert restore_substitutions(reads, {}) == reads


def test_calc_substitution_error_rates():
    count_control = {"=": [98, 100, 100, 50], "+": [0] * 4, "-": [0] * 4, "*": [2, 0, 0, 50]}
    midsvs = ["*GA,=T,=C,*GT"] * 2 + ["=G,=T,=C,*GT"] * 48 + ["=G,=T,=C,=G"] * 50
    # The last base is a variant of the control, not errors
    assert calc_substitution_error_rates(midsvs, count_control, "GTCG") == {"*GA": 0.02}


@pytest.mark.parametrize(
    "num_original, num_substituted, expected",
    [
        (10, 990, 0),  # As frequent as the errors
        (50, 950, 50),  # Too frequent
        (10, 9, 10),  # Most of the reads do not have the substitution
    ],
)
def test_reversions_as_frequent_as_errors_are_restored(num_original, num_substituted, expected):
    reads = create_reads({"*TG": num_substituted, "=T": num_original})
    restored = restore_reversions(reads, MUTATION_LOCI, {"*GT": 0.01}, set())
    assert sum("=T" in read["MIDSV"] for read in restored) == expected
    assert reads == create_reads({"*TG": num_substituted, "=T": num_original})
    assert restore_reversions(reads, MUTATION_LOCI, {}, set()) == reads


def test_reads_without_two_substitutions_are_not_restored():
    major, single, double, control = "*TG,=A,*CA,*GC", "=T,=A,*CA,*GC", "=T,=A,=C,*GC", "=T,=A,=C,=G"
    counts = {major: 980, single: 8, double: 8, control: 4}
    reads = [{"MIDSV": midsv} for midsv, count in counts.items() for _ in range(count)]
    error_rates = dict.fromkeys(("*GT", "*AC", "*CG"), 0.02)
    restored = restore_reversions(reads, [{"*"}, set(), {"*"}, {"*"}], error_rates, set())
    assert Counter(read["MIDSV"] for read in restored) == {major: 988, double: 8, control: 4}


def test_lacks_of_corrected_substitutions_are_counted():
    major, single, double = "*TG,=A,*CA,*GC", "*TG,=A,*CA,=G", "=T,=A,*CA,=G"
    reads = [{"MIDSV": midsv} for midsv, count in {major: 980, single: 8, double: 8}.items() for _ in range(count)]
    mutation_loci, error_rates = [{"*"}, set(), {"*"}, {"*"}], dict.fromkeys(("*GT", "*AC", "*CG"), 0.02)
    restored = restore_reversions(reads, mutation_loci, error_rates, {0, 2})
    assert Counter(read["MIDSV"] for read in restored) == {major: 988, double: 8}
    # Substitutions that have already been corrected are not modified
    assert restore_reversions(reads, mutation_loci, error_rates, {0, 2, 3}) == reads


def test_find_reads_without_substitutions():
    major, single, double = "*TG,=A,*CA,*GC", "*TG,=A,*CA,=G", "=T,=A,=C,*GC"
    misaligned = "=T,-A,=C,*GC"  # The substituted bases are aligned to the wrong positions
    mutation_loci = [{"*"}, set(), {"*"}, {"*"}]
    reads = [{"MIDSV": midsv} for midsv in [major] * 20 + [single, double, misaligned]]
    assert find_reads_without_substitutions(reads, mutation_loci) == [set()] * 21 + [{0, 2}, set()]
    # A deletion shared by many reads is not an error
    reads = [{"MIDSV": midsv.replace("=A", "-A")} for midsv in [major] * 20 + [single, double]]
    assert find_reads_without_substitutions(reads, mutation_loci) == [set()] * 21 + [{0, 2}]


def _join(*tags: str) -> str:
    return ",".join(["=C", "=A", "=C", "=G", *tags, "=C", "=A", "=G", "=C"])


@pytest.mark.parametrize(
    "tags_control, substitution, tags_error, expected",
    [
        # TTA -> TGA: the loss of G is aligned as the loss of the first T
        (("=C", "=T", "=T", "=A"), ("=C", "=T", "*TG", "=A"), ("=C", "-T", "=T", "=A"), ("=C", "=T", "*TG", "=A")),
        # GGA -> TGA: the loss of G is aligned as the loss of the first G and a substitution of the second G
        (("=C", "=A", "=G", "=G"), ("=C", "=A", "*GT", "=G"), ("=C", "=A", "-G", "*GT"), ("=C", "=A", "*GT", "-G")),
        # GGA -> TGA: the insertion of G is aligned as the insertion of T
        (
            ("=C", "=A", "=G", "=G"),
            ("=C", "=A", "*GT", "=G"),
            ("=C", "=A", "+T|=G", "=G"),
            ("=C", "=A", "*GT", "+G|=G"),
        ),
    ],
)
def test_realign_around_substitutions(tags_control, substitution, tags_error, expected):
    sequence = "".join(tag[1] for tag in _join(*tags_control).split(","))
    locus = 4 + next(i for i, tag in enumerate(substitution) if tag.startswith("*"))
    mutation_loci = [{"*"} if i == locus else set() for i in range(len(sequence))]
    count_control = {"=": [99] * 12, "+": [0] * 12, "-": [1] * 12, "*": [0] * 12}

    def realign(num_substituted: int, num_errors: int, num_control: int) -> list[str]:
        midsvs = [_join(*substitution)] * num_substituted
        midsvs += [_join(*tags_control)] * num_control + [_join(*tags_error)] * num_errors
        reads = [{"MIDSV": midsv} for midsv in midsvs]
        realigned = realign_around_substitutions(reads, mutation_loci, count_control, sequence, LOSS_RATES)
        assert [read["MIDSV"] for read in reads] == midsvs
        assert [read["MIDSV"] for read in realigned[:-num_errors]] == midsvs[:-num_errors]
        return {read["MIDSV"] for read in realigned[-num_errors:]}

    assert realign(985, 15, 0) == {_join(*expected)}
    # Frequent sequences can be a minor allele, except for the loss of the substituted base
    if expected != substitution:
        assert realign(900, 100, 0) == {_join(*tags_error)}
    # The substitution is too rare to explain the errors
    assert realign(10, 20, 970) == {_join(*tags_error)}


@pytest.mark.parametrize("num_errors, is_realigned", [(60, True), (150, False)])
def test_errors_in_homopolymers_next_to_a_substitution_are_realigned(num_errors, is_realigned):
    """The control is CAAA and the allele is TAAA. Reads that lost A are aligned as the loss of C and a substitution."""
    sequence, locus = "ACGTGCAAAGTCGA", 5
    tags = [f"={base}" for base in sequence]
    major, misaligned, expected = ([*tags] for _ in range(3))
    major[locus] = expected[locus] = "*CT"
    misaligned[locus : locus + 2] = "-C", "*AT"
    expected[locus + 1] = "-A"
    reads = [{"MIDSV": ",".join(major)}] * (1000 - num_errors) + [{"MIDSV": ",".join(misaligned)}] * num_errors
    mutation_loci = [{"*"} if i == locus else set() for i in range(len(sequence))]
    count_control = {"=": [100] * 14, "+": [0] * 14, "-": [0] * 14, "*": [0] * 14}
    loss_rates = {("A", 3): [0.06] * 10}
    realigned = realign_around_substitutions(reads, mutation_loci, count_control, sequence, loss_rates)
    assert realigned[-1]["MIDSV"] == ",".join(expected if is_realigned else misaligned)


@pytest.mark.parametrize("num_both", [199, 201])
def test_original_bases_are_compared_with_reads_that_differ_at_one_locus(num_both):
    """A single error in the reads with only the first substitution produces the same sequence as the control."""
    control, single, both = "=T,=A,=C", "*TG,=A,=C", "*TG,=A,*CA"
    mutation_loci, error_rates = [{"*"}, set(), {"*"}], dict.fromkeys(("*GT", "*AC"), 0.02)

    def restore(counts: dict[str, int]) -> Counter:
        reads = [{"MIDSV": midsv} for midsv, count in counts.items() for _ in range(count)]
        return Counter(read["MIDSV"] for read in restore_reversions(reads, mutation_loci, error_rates, set()))

    # The result does not change suddenly when half of the reads have the second substitution
    assert restore({single: 390 - num_both, both: num_both, control: 8}) == {single: 398 - num_both, both: num_both}
    # The errors in 40 reads cannot explain 12 reads
    assert restore({single: 40, both: 350, control: 12}) == {single: 40, both: 350, control: 12}


@pytest.mark.parametrize("other", ["*GA", "=N", "-G"])
def test_reads_with_other_bases_do_not_produce_the_original_base(other):
    """Errors of T to G do not occur in the reads with other bases or without the base."""
    reads = create_reads({"*GT": 205, other: 180, "=G": 12})
    restored = restore_reversions(reads, MUTATION_LOCI, {"*TG": 0.009}, set())
    assert restored == reads


@pytest.mark.parametrize("step", [1, -1])
@pytest.mark.parametrize("error_rate, expected", [(0.036, 0), (0.01, 10)])
def test_errors_in_all_the_similar_reads_are_summed_up(step, error_rate, expected):
    """Reads of the two groups are equally abundant, but the errors occur only in one of them."""
    counts = {"*CA,=A,*GT": 190, "*CA,=A,=G": 100, "=C,=A,*GT": 100, "=C,=A,=G": 10}
    reads = [{"MIDSV": ",".join(midsv.split(",")[::step])} for midsv, n in counts.items() for _ in range(n)]
    restored = Counter(
        read["MIDSV"] for read in restore_reversions(reads, [{"*"}, set(), {"*"}], {"*TG": error_rate}, set())
    )
    assert restored[",".join(["=C", "=A", "=G"][::step])] == expected
    assert restored[",".join(["=C", "=A", "*GT"][::step])] == 110 - expected


def test_equally_probable_reversions_are_not_restored():
    counts = {"*CA,=A,*CA": 190, "*CA,=A,=C": 100, "=C,=A,*CA": 100, "=C,=A,=C": 5}
    reads = [{"MIDSV": midsv} for midsv, n in counts.items() for _ in range(n)]
    assert restore_reversions(reads, [{"*"}, set(), {"*"}], {"*AC": 0.02}, set()) == reads


def test_equally_probable_origins_are_compared_with_a_tolerance():
    """66 * 0.0185 and 74 * 0.0165 are equal, but their floating-point numbers are not."""
    both, first, second, control = "*TG,=A,*CA,=G", "*TG,=A,=C,=G", "=T,=A,*CA,=G", "=T,=A,=C,=G"
    counts = {both: 180, first: 66, second: 74, control: 10}
    reads = [{"MIDSV": midsv} for midsv, count in counts.items() for _ in range(count)]
    error_rates = {"*GT": 0.0185, "*AC": 0.0165}
    assert restore_reversions(reads, [{"*"}, set(), {"*"}, set()], error_rates, set()) == reads


def test_memory_is_not_increased_by_many_substitutions():
    """Reads with other errors at various loci must not require a table of counts for each combination of the loci."""
    rng = random.Random(1)
    num_loci = 40
    reads = [
        {"MIDSV": ",".join(rng.choices(["*TG", "=T", "-T"], weights=[95, 2, 3], k=num_loci))} for _ in range(1000)
    ]
    tracemalloc.start()
    restored = restore_reversions(reads, [{"*"}] * num_loci, {"*GT": 0.02}, set())
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    assert restored != reads
    assert peak < 10 * 1024**2
