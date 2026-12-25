from pathlib import Path
from types import SimpleNamespace

import pytest

from DAJIN2.core.preprocess.error_correction.sequence_error_fastq import (
    extract_qname_from_fastq_identifier,
    format_fastq_record,
    split_fastq_records_by_qname,
)
from DAJIN2.core.preprocess.error_correction.sequence_error_handler import detect_sequence_error_reads
from DAJIN2.utils import fileio
from DAJIN2.utils.allele_handler import to_allele_key


def test_extract_qname_from_fastq_identifier_ignores_metadata():
    assert extract_qname_from_fastq_identifier("@read1 runid=abc") == "read1"
    assert extract_qname_from_fastq_identifier("read2") == "read2"


def test_split_fastq_records_by_qname_separates_passed_and_error_reads():
    fastq_records = [
        {"identifier": "@read1 runid=abc", "sequence": "AAAA", "separator": "+", "quality": "!!!!"},
        {"identifier": "@read2", "sequence": "CCCC", "separator": "+", "quality": "####"},
        {"identifier": "@read3", "sequence": "GGGG", "separator": "+", "quality": "$$$$"},
    ]

    passed, error = split_fastq_records_by_qname(fastq_records, {"read1", "read3"})

    assert [record["identifier"] for record in passed] == ["@read1 runid=abc", "@read3"]
    assert [record["identifier"] for record in error] == ["@read2"]


def test_format_fastq_record_writes_four_line_record():
    read = {"identifier": "@read1", "sequence": "ACGT", "separator": "+", "quality": "!!!!"}

    assert format_fastq_record(read) == "@read1\nACGT\n+\n!!!!\n"


def test_all_reads_pass_when_control_reads_are_the_same(tmp_path):
    ARGS = SimpleNamespace(tempdir=tmp_path, control_name="control", sample_name="sample")
    for name, num_reads in (("control", 60), ("sample", 10)):
        path_midsv = Path(tmp_path, name, "midsv", to_allele_key("control"), f"{name}_midsv.jsonl")
        path_midsv.parent.mkdir(parents=True)
        fileio.write_jsonl([{"QNAME": f"{name}{i}", "MIDSV": "=A,=C,=G"} for i in range(num_reads)], path_midsv)

    detect_sequence_error_reads(ARGS, is_control=True)
    detect_sequence_error_reads(ARGS)

    qnames = Path(tmp_path, "sample", "sequence_error", "qnames_without_error.txt").read_text().split()
    assert qnames == [f"sample{i}" for i in range(10)]


def write_reads(tmp_path, name, midsvs):
    path_midsv = Path(tmp_path, name, "midsv", to_allele_key("control"), f"{name}_midsv.jsonl")
    path_midsv.parent.mkdir(parents=True)
    fileio.write_jsonl([{"QNAME": f"read{i}", "MIDSV": midsv} for i, midsv in enumerate(midsvs)], path_midsv)


@pytest.mark.parametrize("midsvs", [None, [], ["=A,=C,=G"], ["=A,=C,=G", "=A,=N,=N"]])
def test_too_few_control_reads_are_reported(tmp_path, midsvs):
    if midsvs is not None:  # The file is not created when no reads are aligned
        write_reads(tmp_path, "control", midsvs)
    ARGS = SimpleNamespace(tempdir=tmp_path, control_name="control", sample_name="sample")

    with pytest.raises(ValueError, match="Usable reads of control aligned to the control allele: [01] "):
        detect_sequence_error_reads(ARGS, is_control=True)


def test_no_aligned_sample_reads_are_reported(tmp_path):
    write_reads(tmp_path, "control", ["=A,=C,=G"] * 5 + ["=A,=N,=N"])
    ARGS = SimpleNamespace(tempdir=tmp_path, control_name="control", sample_name="sample")
    detect_sequence_error_reads(ARGS, is_control=True)

    with pytest.raises(ValueError, match="Usable reads of sample aligned to the control allele: 0 "):
        detect_sequence_error_reads(ARGS, is_control=False)


def test_samples_without_usable_reads_are_reported(tmp_path):
    """Reads are aligned to the control allele, but all of them are regarded as sequence errors."""
    write_reads(tmp_path, "control", ["=A,=C,=G,=T"] * 50 + ["=N,=N,=N,=T"] * 5)
    write_reads(tmp_path, "sample", ["=N,=N,=N,=T"] * 5)
    ARGS = SimpleNamespace(tempdir=tmp_path, control_name="control", sample_name="sample")
    detect_sequence_error_reads(ARGS, is_control=True)

    with pytest.raises(ValueError, match="Usable reads of sample aligned to the control allele: 0 "):
        detect_sequence_error_reads(ARGS, is_control=False)
