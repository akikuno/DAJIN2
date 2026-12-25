from pathlib import Path
from types import SimpleNamespace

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
