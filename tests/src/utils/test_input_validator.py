from __future__ import annotations

import ssl
from pathlib import Path
from urllib.error import URLError

import pytest

from DAJIN2.utils import input_validator

###############################################################################
# validate File existance and the extentions
###############################################################################


def test_exists():
    with pytest.raises(FileNotFoundError) as e:
        test = "filenotfound.txt"
        input_validator.validate_file_existence(test)
    assert str(e.value) == f"{test} is not found"


def test_return_file_extension():
    with pytest.raises(ValueError) as e:
        test = Path("test.fqq")
        expected = f"{test} requires extensions either .fastq, .fastq.gz, .fq, .fq.gz, .fasta, .fasta.gz, .fa, .fa.gz, or .bam"
        input_validator.return_file_extension(test)
    assert str(e.value) == expected


###############################################################################
# validate FASTQ
###############################################################################


def test_validate_fastq_content_empty():
    with pytest.raises(ValueError):
        fastq_path = "tests/data/utils/validate_inputs/empty.fq"
        _ = input_validator.validate_fastq_content(fastq_path)


def test_validate_fastq_content_without_error():
    fasta_path = "tests/data/utils/validate_inputs/control.fq.gz"
    assert input_validator.validate_fastq_content(fasta_path) is None


###############################################################################
# validate FASTA
###############################################################################


def test_non_proper_fasta_format():
    with pytest.raises(ValueError) as e:
        fasta_path = "tests/data/utils/validate_inputs/empty.fa"
        _ = input_validator.validate_fasta_content(fasta_path)
    assert str(e.value) == f"{fasta_path} is not a proper FASTA format"


def test_validate_fasta_content_no_seq():
    with pytest.raises(ValueError):
        fasta_path = "tests/data/utils/validate_inputs/no_seq.fa"
        _ = input_validator.validate_fasta_content(fasta_path)


def test_fasta_error_duplicated_identifiers():
    with pytest.raises(ValueError) as e:
        fasta_path = "tests/data/utils/validate_inputs/duplicated_name.fa"
        _ = input_validator.validate_fasta_content(fasta_path)
    assert str(e.value) == f"{fasta_path} must include unique identifiers"


def test_fasta_error_without_control():
    with pytest.raises(ValueError) as e:
        fasta_path = "tests/data/utils/validate_inputs/no_control.fa"
        _ = input_validator.validate_fasta_content(fasta_path, allele_file=True)
    assert str(e.value) == f"One of the headers in the {fasta_path} must be '>control'"


def test_fasta_without_error():
    fasta_path = "tests/data/utils/validate_inputs/design_stx2.fa"
    assert input_validator.validate_fasta_content(fasta_path) is None


###############################################################################
# validate URL
###############################################################################


def test_fetch_html_verifies_ssl_certificates(monkeypatch):
    """A server whose certificate cannot be verified is regarded as unavailable."""
    calls = []

    def fake_urlopen(url, **kwargs):
        calls.append(kwargs)
        raise URLError(ssl.SSLCertVerificationError("certificate verify failed"))

    monkeypatch.setattr(input_validator, "urlopen", fake_urlopen)
    monkeypatch.setattr(input_validator.time, "sleep", lambda seconds: None)

    assert input_validator.fetch_html("https://example.com", retries=2) == ""
    assert calls == [{"timeout": 10}] * 2  # No context that disables the verification


def test_get_first_available_url_skips_unavailable_servers(monkeypatch):
    monkeypatch.setattr(input_validator, "fetch_html", lambda url: "bigZips" if url == "https://b/hg38" else "")
    assert input_validator.get_first_available_url("goldenpath", ["https://a", "https://b"]) == "https://b"
    assert input_validator.get_first_available_url("goldenpath", ["https://a"]) is None


###############################################################################
# validate BED file
###############################################################################


@pytest.fixture
def noop_validate_exists(monkeypatch):
    """Make validate_file_existence a no-op by default."""
    monkeypatch.setattr(input_validator, "validate_file_existence", lambda p: None)


@pytest.mark.parametrize(
    "fname",
    [
        "ok.bed",
        "ok.bed.gz",
        "OK.BED",
        "OK.BED.GZ",
        "sample.region.bed",
        "sample.region.bed.gz",
    ],
)
def test_validate_bed_file_valid_extensions(tmp_path, monkeypatch, noop_validate_exists, fname):
    bed_path = tmp_path / fname
    bed_path.write_text("chr1\t0\t4\tmm39\t1000\t+\n", encoding="utf-8")

    assert input_validator.validate_bed_file(str(bed_path)) is None


@pytest.mark.parametrize(
    "fname",
    [
        "bad.txt",
        "bad.bed.bgz",
        "bad.gz",
        "badbed",  # no suffix
        "bad.bed.zip",
        "bad.bedgz",  # looks similar but not .bed.gz
        "bad.bed.GZ.bak",
    ],
)
def test_validate_bed_file_invalid_extensions(tmp_path, monkeypatch, noop_validate_exists, fname):
    bed_path = tmp_path / fname
    bed_path.write_text("# dummy\n", encoding="utf-8")

    with pytest.raises(ValueError) as ei:
        input_validator.validate_bed_file(str(bed_path))
    msg = str(ei.value)
    assert "BED file must have .bed or .bed.gz extension" in msg
    assert str(bed_path) in msg


def test_validate_bed_file_wraps_bederror(monkeypatch, tmp_path):
    # Simulate a format error raised by validate_file_existence as BEDError
    err = input_validator.BEDError("malformed header")
    monkeypatch.setattr(input_validator, "validate_file_existence", lambda p: (_ for _ in ()).throw(err))

    bed_path = tmp_path / "looks_ok.bed"
    bed_path.write_text("# dummy\n", encoding="utf-8")

    with pytest.raises(ValueError) as ei:
        input_validator.validate_bed_file(str(bed_path))
    assert "Invalid BED file format: malformed header" in str(ei.value)


@pytest.mark.parametrize("exc_type", [FileNotFoundError, PermissionError, OSError, RuntimeError])
def test_validate_bed_file_wraps_other_exceptions(monkeypatch, tmp_path, exc_type):
    # Any non-BEDError exception should be wrapped with a generic message
    def raise_exc(_):
        raise exc_type("boom")

    monkeypatch.setattr(input_validator, "validate_file_existence", raise_exc)

    bed_path = tmp_path / "missing.bed"
    # Do not create the file; existence is checked by the patched function

    with pytest.raises(ValueError) as ei:
        input_validator.validate_bed_file(str(bed_path))
    msg = str(ei.value)
    assert f"Error processing BED file {bed_path}" in msg
    assert "boom" in msg


def test_validate_bed_file_accepts_double_suffix_recognition(tmp_path, monkeypatch, noop_validate_exists):
    # Ensure logic uses all suffixes (e.g., ".bed.gz") rather than only .suffix
    bed_path = tmp_path / "double.suffix.name.bed.gz"
    bed_path.write_text("chr1\t0\t4\tmm39\t1000\t+\n", encoding="utf-8")
    assert input_validator.validate_bed_file(str(bed_path)) is None


###########################################################
# validate_name
###########################################################


@pytest.mark.parametrize("name", ["Results", "my sample", "v1.0", "解析1", "group/sample", "Results/", "a..b"])
def test_validate_name_accepts_directories_inside_results(tmp_path, monkeypatch, name):
    monkeypatch.chdir(tmp_path)
    input_validator.validate_name(name)


@pytest.mark.parametrize(
    "name",
    [
        "", " ", ".", "..", "../outside", "a/../../outside", "a/..", "/", "/tmp/outside", "a//b", ".tempdir",
        ".gui_upload/a", " ..", "..\\outside", "a\\..\\..\\outside", "C:\\outside", "C:outside", "\\\\server\\share", "a\0b",
    ],
)  # fmt: skip
def test_validate_name_rejects_directories_outside_results(tmp_path, monkeypatch, name):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="Invalid name"):
        input_validator.validate_name(name)


@pytest.mark.parametrize("name", ["a" * 256, "group/" + "a" * 256, "解" * 86])
def test_validate_name_rejects_too_long_names(tmp_path, monkeypatch, name):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="too long"):
        input_validator.validate_name(name)
    input_validator.validate_name(name[:-1])


@pytest.mark.parametrize("name", [None, 1, 1.5])
def test_validate_name_rejects_values_other_than_text(name):
    with pytest.raises(ValueError, match="must be text"):
        input_validator.validate_name(name)


def test_validate_name_rejects_symbolic_link_to_outside(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "outside" / "data").mkdir(parents=True)
    (tmp_path / "DAJIN_Results").mkdir()
    (tmp_path / "DAJIN_Results" / "link").symlink_to(tmp_path / "outside")
    for name in ("link", "link/data"):
        with pytest.raises(ValueError, match="Invalid name"):
            input_validator.validate_name(name)


def test_validate_name_accepts_results_directory_on_another_disk(tmp_path, monkeypatch):
    (tmp_path / "disk").mkdir()
    (tmp_path / "work").mkdir()
    (tmp_path / "work" / "DAJIN_Results").symlink_to(tmp_path / "disk")
    monkeypatch.chdir(tmp_path / "work")
    input_validator.validate_name("Results")


@pytest.mark.parametrize("directory", ["", ".tempdir", ".gui_upload"])
def test_validate_name_rejects_symbolic_links_in_all_output_directories(tmp_path, monkeypatch, directory):
    monkeypatch.chdir(tmp_path)
    root = tmp_path / "DAJIN_Results" / directory
    (root / "other").mkdir(parents=True)
    (tmp_path / "outside").mkdir()
    (root / "group").symlink_to(tmp_path / "outside")
    (root / "link").symlink_to(root / "other")
    for name in ("group", "group/sample", "link", "link/sample"):
        with pytest.raises(ValueError, match="Invalid name"):
            input_validator.validate_name(name)


@pytest.mark.parametrize(
    "names",
    [
        {"Run", "Run/"},
        {"Study", "study"},
        {"a/b", "a\\b"},
        {"\u304c", "\u304b\u3099"},
        {"group", "group/sample"},
        {"a", "A/b/c"},
    ],
)
def test_overlapping_names_are_rejected(names):
    with pytest.raises(ValueError, match="same output directory|is inside that of"):
        input_validator.validate_names_do_not_overlap(names)


def test_separate_names_are_accepted():
    input_validator.validate_names_do_not_overlap({"group/sample1", "group/sample2", "group1", "sample1"})


@pytest.mark.parametrize(
    "paths",
    [
        ["run1/barcode01", "run2/barcode01"],
        ["run1/barcode01", "run2/barcode01/"],
        ["samples/S1.A", "samples/S1.B"],
        ["samples/a b", "samples/a-b"],
        ["samples/WT", "controls/wt"],
        ["samples/\u304c", "controls/\u304b\u3099"],
    ],
)
def test_directories_with_the_same_name_are_rejected(paths):
    with pytest.raises(ValueError, match="regarded as the same sample"):
        input_validator.validate_directory_names_are_unique(paths)


def test_different_notations_of_a_directory_are_explained(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "run" / "barcode01").mkdir(parents=True)
    with pytest.raises(ValueError, match="are the same directory"):
        input_validator.validate_directory_names_are_unique(["run/barcode01", str(tmp_path / "run" / "barcode01")])


def test_directories_with_different_names_are_accepted():
    paths = ["run1/barcode01", "run1/barcode01", "run1/barcode02", "control"]
    input_validator.validate_directory_names_are_unique(paths)


def test_sample_with_different_conditions_is_rejected():
    record = {"sample": "s", "control": "c", "allele": "a", "name": "n", "genome": None}
    input_validator.validate_samples_are_analyzed_once([record, record, record | {"sample": "s2"}])
    for difference in ({"control": "c2"}, {"genome": "mm39"}):
        with pytest.raises(ValueError, match="listed more than once"):
            input_validator.validate_samples_are_analyzed_once([record, record | difference])
