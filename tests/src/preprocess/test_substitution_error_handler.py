from __future__ import annotations

from DAJIN2.core.preprocess.error_correction.substitution_error_handler import (
    extract_loci_without_reliable_substitutions,
    extract_substitution_errors,
)
from DAJIN2.utils import fileio

LENGTH = 100
LOCUS = 50


def _write_midsv(path, num_reads: dict[tuple[str, str], int]) -> list[int]:
    """Write reads with the given tags ({(strand, tag): number of reads}) at LOCUS and return the number of matches."""
    reads = []
    for (strand, tag), num in num_reads.items():
        tags = ["=G"] * LENGTH
        tags[LOCUS] = tag
        reads.extend({"QNAME": f"{strand}{tag}{i}", "STRAND": strand, "MIDSV": ",".join(tags)} for i in range(num))
    fileio.write_jsonl(reads, path)
    matches = [len(reads)] * LENGTH
    matches[LOCUS] = sum(num for (_, tag), num in num_reads.items() if tag == "=G")
    return matches


def _extract(tmp_path, sample, control) -> tuple[dict[int, set[str]], set[int]]:
    paths = tmp_path / "sample.jsonl", tmp_path / "control.jsonl"
    matches = [_write_midsv(path, num_reads) for path, num_reads in zip(paths, (sample, control))]
    errors = extract_substitution_errors(*paths, *matches, {LOCUS})
    return errors, extract_loci_without_reliable_substitutions(paths[0], {LOCUS}, errors)


CONTROL = {("+", "=G"): 495, ("-", "=G"): 495, ("+", "*GT"): 5, ("-", "*GT"): 5}


def test_error_at_the_locus_of_a_true_mutation_is_extracted(tmp_path):
    sample = {
        ("+", "=G"): 390,
        ("-", "=G"): 390,
        ("+", "*GA"): 100,
        ("-", "*GA"): 100,
        ("+", "*GT"): 10,
        ("-", "*GT"): 10,
    }
    errors, loci_errors = _extract(tmp_path, sample, CONTROL)
    assert errors == {LOCUS: {"*GT"}}
    assert loci_errors == set()


def test_strand_bias_is_not_hidden_by_other_substitutions(tmp_path):
    # G>A is skewed to the plus strand (86%), but all the substitutions together are not (75%)
    sample = {("+", "=G"): 440, ("-", "=G"): 399, ("+", "*GA"): 56, ("-", "*GA"): 9, ("+", "*GT"): 1, ("-", "*GT"): 10}
    errors, loci_errors = _extract(tmp_path, sample, CONTROL)
    assert errors == {LOCUS: {"*GA", "*GT"}}
    assert loci_errors == {LOCUS}


def test_inversions_are_not_counted_as_substitutions(tmp_path):
    errors, _ = _extract(tmp_path, {("+", "=G"): 50, ("+", "*ga"): 50}, CONTROL)
    assert errors == {}


def test_no_candidate_loci(tmp_path):
    assert extract_substitution_errors(tmp_path / "s", tmp_path / "c", [1], [1], set()) == {}
