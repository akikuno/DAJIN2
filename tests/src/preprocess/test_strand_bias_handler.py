from __future__ import annotations

import pytest

from DAJIN2.core.preprocess.error_correction.strand_bias_handler import extract_sequence_errors_in_strand_biased_loci
from DAJIN2.utils import fileio

ANOMAL_LOCI = [set(), {"*"}, set()]


def _write_midsv(path, num_reads: dict[tuple[str, str], int]) -> None:
    """num_reads: {(strand, tag at the second base): number of reads}"""
    records = [
        {"QNAME": f"{strand}{tag}{i}", "STRAND": strand, "MIDSV": f"=A,{tag},=T"}
        for (strand, tag), num in num_reads.items()
        for i in range(num)
    ]
    fileio.write_jsonl(records, path)


@pytest.mark.parametrize(
    "num_reads, expected",
    [
        # Heterozygous mutation in an almost single-stranded library is not a strand-specific error
        ({("+", "*GT"): 2370, ("+", "=G"): 2363, ("-", "=G"): 25}, set()),
        # Mutation observed only on the plus strand of a balanced library is a strand-specific error
        ({("+", "*GT"): 100, ("+", "=G"): 400, ("-", "=G"): 500}, {1}),
        # Mutation observed on both strands of a balanced library
        ({("+", "*GT"): 250, ("-", "*GT"): 250, ("+", "=G"): 250, ("-", "=G"): 250}, set()),
    ],
)
def test_extract_sequence_errors_in_strand_biased_loci(tmp_path, num_reads, expected):
    path_midsv = tmp_path / "midsv.jsonl"
    _write_midsv(path_midsv, num_reads)
    assert extract_sequence_errors_in_strand_biased_loci(path_midsv, ANOMAL_LOCI)["*"] == expected
