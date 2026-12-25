import pytest

from DAJIN2.core.clustering.substituted_loci_handler import extract_errors_at_substitutions, restore_substitutions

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
