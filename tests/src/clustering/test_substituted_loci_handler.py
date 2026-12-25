import pytest

from DAJIN2.core.clustering.substituted_loci_handler import (
    calc_substitution_error_rates,
    extract_errors_at_substitutions,
    extract_reversions,
    realign_around_substitutions,
    restore_reversions,
    restore_substitutions,
)

MUTATION_LOCI = [set(), {"*"}, set(), set()]


def create_reads(counts: dict[str, int]) -> list[dict]:
    return [{"QNAME": tag, "MIDSV": f"=G,{tag},=C,=A"} for tag, count in counts.items() for _ in range(count)]


def restore(counts: dict[str, int], num_deletions_control: int = 1) -> set[str]:
    """Return the tags that are replaced with the substitution."""
    count_control = {"=": [100] * 4, "+": [0] * 4, "-": [num_deletions_control] * 4, "*": [0] * 4}
    reads = create_reads(counts)
    restored = restore_substitutions(reads, extract_errors_at_substitutions(reads, MUTATION_LOCI, count_control))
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
    # The substitution breaks a homopolymer, in which bases are frequently lost
    counts = {"*TG": 100, "-T": 13, "=T": 87}
    assert restore(counts, num_deletions_control=1) == {"-T"}
    assert restore(counts, num_deletions_control=10) == set()


def test_longer_deletions_are_not_restored():
    reads = [{"MIDSV": "=G,*TG,=C,=A"}] * 90 + [{"MIDSV": "=G,-T,-C,=A"}] * 10
    count_control = {"=": [100] * 4, "+": [0] * 4, "-": [0] * 4, "*": [0] * 4}

    assert extract_errors_at_substitutions(reads, MUTATION_LOCI, count_control) == {}
    assert restore_substitutions(reads, {}) == reads


def test_calc_substitution_error_rates():
    rates = calc_substitution_error_rates(["=G,=G,*TC,+A|=G", "=G,*GT,=T,-G"])
    assert rates == {"*TC": 0.5, "*GT": 0.25}


@pytest.mark.parametrize(
    "num_original, num_substituted, expected",
    [
        (10, 990, True),  # As frequent as the errors
        (50, 950, False),  # Too frequent
        (10, 9, False),  # Most of the reads do not have the substitution
    ],
)
def test_extract_reversions(num_original, num_substituted, expected):
    reads = create_reads({"*TG": num_substituted, "=T": num_original})
    reversions = extract_reversions(reads, MUTATION_LOCI, {"*GT": 0.01})
    assert reversions == ({1: {"=T": "*TG"}} if expected else {})
    assert extract_reversions(reads, MUTATION_LOCI, {}) == {}


def test_restore_reversions():
    reads = [{"MIDSV": midsv} for midsv in ["=T,=A,=C", "*TG,=A,=C", "=T,=A,*CA", "=T,=A,-C"]]
    first, second = {0: {"=T": "*TG"}}, {2: {"=C": "*CA"}}
    assert [r["MIDSV"] for r in restore_reversions(reads, first)] == [
        "*TG,=A,=C",
        "*TG,=A,=C",
        "*TG,=A,*CA",
        "*TG,=A,-C",
    ]
    # A read without any of the substitutions is derived from the control allele
    restored = [r["MIDSV"] for r in restore_reversions(reads, first | second)]
    assert restored == ["=T,=A,=C", "*TG,=A,*CA", "*TG,=A,*CA", "=T,=A,-C"]
    assert restore_reversions(reads, {}) == reads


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
        realigned = realign_around_substitutions(reads, mutation_loci, count_control, sequence)
        assert [read["MIDSV"] for read in reads] == midsvs
        assert [read["MIDSV"] for read in realigned[:-num_errors]] == midsvs[:-num_errors]
        return {read["MIDSV"] for read in realigned[-num_errors:]}

    assert realign(980, 20, 0) == {_join(*expected)}
    # The substitution is too rare to explain the errors
    assert realign(10, 20, 970) == {_join(*tags_error)}
