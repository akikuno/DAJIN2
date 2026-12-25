from __future__ import annotations

import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import pysam
import pytest

from DAJIN2.utils import fastx_handler
from DAJIN2.utils.allele_handler import to_allele_key

########################################################################
# Extract basename
########################################################################


def test_extract_filename():
    fastq_path = "tests/hoge/fuga/example.fq.gz"
    test = fastx_handler.extract_filename(fastq_path)
    answer = "example"
    assert test == answer


def test_extract_filename_fail():
    fastq_path = "tests/hoge/fuga/.fq.gz"
    with pytest.raises(ValueError) as e:
        fastx_handler.extract_filename(fastq_path)
    assert str(e.value) == "Provided name is empty or consists only of whitespace"


def test_extract_filename_change_filename():
    fastq_path = "tests/hoge/fuga/x?y|z.fq.gz"
    test = fastx_handler.extract_filename(fastq_path)
    answer = "x-y-z"
    assert test == answer


########################################################################
# Convert allele file to dictionary type fasta format
########################################################################


def test_dictionize_allele_fasta():
    path_fasta = "tests/data/preprocess/format_input/fasta.fa"
    test = fastx_handler.dictionize_allele(path_fasta)
    answer = {"test1": "ACGTACGTACGTACGTACGTACGTACGTACGTACGT", "test2": "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC"}
    assert test == answer


def test_dictionize_allele_fasta_wrap():
    path_fasta = "tests/data/preprocess/format_input/fasta_wrap.fa"
    test = fastx_handler.dictionize_allele(path_fasta)
    answer = {"test1": "ACGTACGTACGTACGTACGTACGTACGTACGTACGT", "test2": "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC"}
    assert test == answer


########################################################################
# convert_fasta_to_fastq
########################################################################


@pytest.mark.parametrize(
    "fasta_content, expected_fastq_content",
    [
        (
            ">seq1\nAGCTTAGCTAG\n>seq2\nCGATCGTAGC\n",
            "@seq1\nAGCTTAGCTAG\n+\nIIIIIIIIIII\n@seq2\nCGATCGTAGC\n+\nIIIIIIIIII\n",
        ),
    ],
)
def test_convert_fasta_to_fastq(tmp_path, fasta_content, expected_fastq_content):
    fasta_path = tmp_path / "test.fasta"
    fastq_path = tmp_path / "test.fastq.gz"

    # Write test FASTA content
    fasta_path.write_text(fasta_content)

    # Run conversion function
    fastx_handler.convert_fasta_to_fastq(fasta_path, fastq_path)

    # Read and check if gzipped FASTQ output matches expected output
    with gzip.open(fastq_path, "rt") as f:
        result = f.read()
    assert result == expected_fastq_content


@pytest.mark.parametrize(
    "filenames, suffixes, expected",
    [
        # Simple case: suffix match
        (["a.txt", "b.csv", "c.txt"], {".txt"}, ["a.txt", "c.txt"]),
        # Exclude .fai and .bai
        (["ref.fai", "sample.bam", "sample.bai"], {".bam"}, ["sample.bam"]),
        # No matches
        (["a.txt", "b.csv"], {".tsv"}, []),
        # Allow multiple suffixes
        (["a.txt", "b.csv", "c.tsv"], {".csv", ".tsv"}, ["b.csv", "c.tsv"]),
        # Empty directory
        ([], {".txt"}, []),
    ],
)
def test_get_path_input_files(filenames, suffixes, expected):
    with TemporaryDirectory() as tmpdir:
        dir_path = Path(tmpdir)
        for name in filenames:
            (dir_path / name).touch()
        result = fastx_handler._get_path_input_files(dir_path, suffixes)
        result_names = sorted([p.name for p in result])
        assert result_names == sorted(expected)


def test_export_fasta_files_uses_md5_filename(tmp_path):
    long_allele_name = "deletion_" + "A" * 400
    args = SimpleNamespace(
        tempdir=tmp_path,
        sample_name="sample",
        control_name="control",
        fasta_alleles={"control": "ACGT", long_allele_name: "TGCA"},
    )
    (tmp_path / "sample" / "fasta").mkdir(parents=True, exist_ok=True)

    fastx_handler.export_fasta_files(args, is_control=False)

    expected_names = {f"{to_allele_key(name)}.fasta" for name in args.fasta_alleles}
    got_names = {path.name for path in (tmp_path / "sample" / "fasta").glob("*.fasta")}

    assert got_names == expected_names


###########################################################
# Merge input files
###########################################################


def _read_merged_fastq(tempdir: Path, name: str) -> str:
    with gzip.open(tempdir / name / "fastq" / f"{name}.fastq.gz", "rt") as f:
        return f.read()


def test_save_fastx_files_accepts_fasta_reads_without_final_newline(tmp_path):
    (tmp_path / "s" / "fastq").mkdir(parents=True)
    paths = [tmp_path / "a.fasta", tmp_path / "b.fastq.gz"]
    paths[0].write_text(">r1 comment\nACGT\nAC\n>r2\nGG")
    paths[1].write_bytes(gzip.compress(b"@r3\nTT\n+\nAB\n"))

    fastx_handler.save_fastx_files_to_single_fastq(tmp_path, paths, "s")

    expected = "@r1 comment\nACGTAC\n+\nIIIIII\n@r2\nGG\n+\nII\n@r3\nTT\n+\nAB\n"
    assert _read_merged_fastq(tmp_path, "s") == expected


def test_convert_bam_to_fastq_writes_each_read_once_in_original_orientation(tmp_path):
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "ref", "LN": 100}]})
    path_bam = tmp_path / "reads.bam"
    with pysam.AlignmentFile(str(path_bam), "wb", header=header) as bam_file:
        for name, flag, sequence, quality, cigar in [
            ("forward", 0, "AACCG", "ABCDE", "5M"),
            ("reverse", 16, "AACCG", "ABCDE", "5M"),
            ("reverse", 16 | 2048, "AAC", "ABC", "3M2H"),
            ("forward", 256, None, None, "5M"),
        ]:
            read = pysam.AlignedSegment(header)
            read.query_name, read.flag, read.reference_id, read.reference_start = name, flag, 0, 5
            read.query_sequence, read.cigarstring = sequence, cigar
            if quality:
                read.query_qualities = pysam.qualitystring_to_array(quality)
            bam_file.write(read)

    fastx_handler.convert_bam_to_fastq(path_bam, tmp_path / "reads.fastq.gz")

    with gzip.open(tmp_path / "reads.fastq.gz", "rt") as f:
        assert f.read() == "@forward\nAACCG\n+\nABCDE\n@reverse\nCGGTT\n+\nEDCBA\n"


def test_downsampling_keeps_complete_reads(tmp_path):
    path_fastq = tmp_path / "reads.fastq.gz"
    with gzip.open(path_fastq, "wt") as f:
        f.writelines(f"@read{i}\n{'ACGT' * (i % 3 + 1)}\n+\n{'IIII' * (i % 3 + 1)}\n" for i in range(50))

    fastx_handler.overwrite_with_downsampled_fastq(path_fastq, num_reads=10)

    reads = list(fastx_handler.read_fastq(path_fastq))
    assert len({read["identifier"] for read in reads}) == len(reads) == 10
    assert all(len(read["sequence"]) == len(read["quality"]) for read in reads)
