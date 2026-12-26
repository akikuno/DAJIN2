import random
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


@pytest.mark.filterwarnings("error")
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


def test_removed_reads_do_not_depend_on_the_names_of_reads(tmp_path):
    """The reads are sorted by their names, so that their order changes with the names."""
    rng = random.Random(2)
    # The numbers of unread bases vary continuously, so that the reads are not clearly divided into two groups
    num_unknowns = [int(200 * rng.random() ** 3) for _ in range(200)]
    results = []
    for seed in range(8):
        order = list(range(len(num_unknowns)))
        random.Random(seed).shuffle(order)
        ARGS = SimpleNamespace(tempdir=tmp_path / str(seed), sample_name="sample", control_name="control")
        for name in ("control", "sample"):
            path_midsv = Path(ARGS.tempdir, name, "midsv", to_allele_key("control"), f"{name}_midsv.jsonl")
            path_midsv.parent.mkdir(parents=True)
            records = [
                {"QNAME": str(i), "MIDSV": ",".join(["=N"] * num_unknowns[i] + ["=A"] * (200 - num_unknowns[i]))}
                for i in order
            ]
            fileio.write_jsonl(records, path_midsv)
        detect_sequence_error_reads(ARGS, is_control=True)
        path_qnames = Path(ARGS.tempdir, "control", "sequence_error", "qnames_without_error.txt")
        results.append(set(path_qnames.read_text().splitlines()))
    assert all(result == results[0] for result in results)


@pytest.mark.filterwarnings("error")
def test_control_with_identical_features_and_different_n_positions(tmp_path):
    write_reads(tmp_path, "control", ["=N,=C,=G", "=A,=N,=G", "=A,=C,=N"])
    args = SimpleNamespace(tempdir=tmp_path, control_name="control")
    detect_sequence_error_reads(args, is_control=True)
    out = tmp_path / "control" / "sequence_error"
    assert (out / "qnames_without_error.txt").read_text().splitlines() == ["read0", "read1", "read2"]
    assert float((out / "error_fraction.txt").read_text()) == 0


def test_control_error_fraction_and_names_preserve_input_order(tmp_path):
    write_reads(tmp_path, "control", ["=A,=C,=G", "=A,=N,=N", "=A,=C,=G", "=A,=C,=G"])
    args = SimpleNamespace(tempdir=tmp_path, control_name="control")
    detect_sequence_error_reads(args, is_control=True)
    out = tmp_path / "control" / "sequence_error"
    assert (out / "qnames_without_error.txt").read_text().splitlines() == ["read0", "read2", "read3"]
    assert float((out / "error_fraction.txt").read_text()) == 0.25
