from __future__ import annotations

import random
import sys
import types
from pathlib import Path

for module_name in ("pysam", "cstag", "mappy", "wslPath"):
    try:
        __import__(module_name)
    except ModuleNotFoundError:
        sys.modules[module_name] = types.SimpleNamespace()

from src.DAJIN2.core import report
from src.DAJIN2.utils.allele_handler import to_allele_key
from src.DAJIN2.utils.midsv_handler import revcomp_midsvs


def test_midsv_to_vcf_records_insertion_uses_left_anchor_position():
    midsv_tags = ["=A", "+G|+T|=A", "=G"]
    records = report.vcf_exporter._midsv_to_vcf_records(midsv_tags, "chr1", 0, "allele01", 50)

    assert len(records) == 1
    record = records[0]
    assert record["POS"] == 1
    assert record["REF"] == "A"
    assert record["ALT"] == "AGT"
    assert record["INFO"]["SVLEN"] == 2


def test_midsv_to_vcf_records_deletion_uses_preceding_base_position_and_end():
    midsv_tags = ["=A", "-G", "-T", "=G"]
    records = report.vcf_exporter._midsv_to_vcf_records(midsv_tags, "chr1", 0, "allele01", 50)

    assert len(records) == 1
    record = records[0]
    assert record["POS"] == 1
    assert record["REF"] == "A"
    assert record["ALT"] == "<DEL>"
    assert record["INFO"]["SVLEN"] == -2
    assert record["INFO"]["SEQ"] == "GT"
    assert record["INFO"]["END"] == 3


def test_midsv_to_vcf_records_deletion_with_offset_sets_expected_coordinates():
    midsv_tags = ["=A", "-G", "=T"]
    records = report.vcf_exporter._midsv_to_vcf_records(midsv_tags, "chr7", 100, "allele01", 50)

    assert len(records) == 1
    record = records[0]
    assert record["POS"] == 101
    assert record["REF"] == "A"
    assert record["INFO"]["END"] == 102


def test_midsv_to_vcf_records_insertion_after_revcomp_keeps_left_anchor_logic():
    midsv_tags = ["=A", "+G|+T|=A", "=G"]
    midsv_tags_revcomp = revcomp_midsvs(midsv_tags)
    records = report.vcf_exporter._midsv_to_vcf_records(midsv_tags_revcomp, "chr1", 0, "allele01", 50)

    assert len(records) == 1
    record = records[0]
    assert record["POS"] == 2
    assert record["REF"] == "T"
    assert record["ALT"] == "TAC"


def test_export_to_vcf_skips_false_positive_when_consensus_matches_control(tmp_path, monkeypatch):
    monkeypatch.setattr(report.vcf_exporter, "_load_control_sequence", lambda _tempdir, _sample_name: "ACGT")
    monkeypatch.setattr(report.vcf_exporter, "convert_midsvs_to_sequence", lambda _tags: "ACGT")
    monkeypatch.setattr(
        report.vcf_exporter, "_align_sequence_to_control", lambda _control, _query: ["=A", "=C", "=G", "=T"]
    )

    report.vcf_exporter.export_to_vcf(
        tmp_path,
        "sample",
        {"chrom": "chr1", "start": 100, "strand": "+"},
        {"allele02_control_intact_35.0%": ["=A"]},
    )

    path_vcf = Path(tmp_path, "report", "VCF", "sample", "sample_allele02_control_intact_35.0%.vcf")
    contents = path_vcf.read_text(encoding="utf-8").strip().splitlines()
    assert contents[0] == "##fileformat=VCFv4.3"
    assert [line for line in contents if not line.startswith("##")] == [
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    ]


def test_export_to_vcf_emits_multiple_insertions_from_consensus_alignment(tmp_path, monkeypatch):
    monkeypatch.setattr(report.vcf_exporter, "_load_control_sequence", lambda _tempdir, _sample_name: "ACGT")
    monkeypatch.setattr(report.vcf_exporter, "convert_midsvs_to_sequence", lambda _tags: "ATCGGT")
    monkeypatch.setattr(
        report.vcf_exporter,
        "_align_sequence_to_control",
        lambda _control, _query: ["=A", "+T|=A", "=C", "+G|+G|=C", "=G", "=T"],
    )

    report.vcf_exporter.export_to_vcf(
        tmp_path,
        "sample",
        {"chrom": "chr1", "start": 100, "strand": "+"},
        {"allele01_flox_intact_53.021%": ["=A"]},
    )

    path_vcf = Path(tmp_path, "report", "VCF", "sample", "sample_allele01_flox_intact_53.021%.vcf")
    lines = path_vcf.read_text(encoding="utf-8").strip().splitlines()
    records = [line for line in lines if not line.startswith("#")]

    assert len(records) == 2
    assert records[0].startswith("chr1\t101\tallele01_flox_intact_53.021%25_1\tA\tAT")
    assert "SVLEN" not in records[0]
    assert records[1].startswith("chr1\t103\tallele01_flox_intact_53.021%25_2\tC\tCGG")
    assert "SVLEN" not in records[1]


def test_convert_records_to_genomic_coordinates_minus_strand_sanitizes_inserted_sequence():
    records = [
        {
            "CHROM": "control",
            "POS": 10,
            "ID": "allele01",
            "REF": "A",
            "ALT": "AAC",
            "INFO": {"TYPE": "INS", "SVLEN": 2, "SEQ": "=AC", "QNAME": "allele01"},
        }
    ]

    converted = report.vcf_exporter._convert_records_to_genomic_coordinates(
        records,
        {"chrom": "chr2", "start": 100, "end": 200, "strand": "-"},
    )

    assert len(converted) == 1
    record = converted[0]
    assert record["POS"] == 191
    assert record["REF"] == "T"
    assert record["ALT"] == "TGT"
    assert record["INFO"]["SEQ"] == "GT"


def test_convert_records_to_genomic_coordinates_minus_strand_uses_right_anchor_for_insertion():
    records = report.vcf_exporter._midsv_to_vcf_records(["=A", "+G|=G", "=T"], "control", 0, "allele01", 50)

    converted = report.vcf_exporter._convert_records_to_genomic_coordinates(
        records,
        {"chrom": "chr2", "start": 100, "end": 200, "strand": "-"},
    )

    assert len(converted) == 1
    record = converted[0]
    assert record["POS"] == 199
    assert record["REF"] == "C"
    assert record["ALT"] == "CC"
    assert record["INFO"]["SEQ"] == "C"
    assert report.vcf_exporter._format_info(record["INFO"]) == "TYPE=INS;SVLEN=1;SEQ=C;QNAME=allele01"


def test_midsv_to_vcf_records_deletion_following_insertion():
    midsv_tags = ["=A", "+T|+T|-C", "-G", "=T"]
    records = report.vcf_exporter._midsv_to_vcf_records(midsv_tags, "chr1", 0, "allele01", 50)

    assert [(r["POS"], r["REF"], r["ALT"]) for r in records] == [(2, "CG", "TT")]
    assert records[0]["INFO"]["TYPE"] == "DELINS"
    assert records[0]["INFO"]["END"] == 3


def test_unknown_bases_are_not_described_as_mutations():
    midsv_tags = ["=N", "=N", "=A", "=N", "=C", "*GN", "=A", "=N"]
    assert report.vcf_exporter._midsv_to_vcf_records(midsv_tags, "chr1", 0, "allele01", 50) == []


def test_mutations_next_to_unknown_bases_are_described_with_control_bases():
    midsv_tags = ["=A", "=N", "+T|+T|*GN", "=A", "=N", "-C", "=A"]
    records = report.vcf_exporter._midsv_to_vcf_records(midsv_tags, "chr1", 0, "allele01", 50, "ACGATCA")

    assert [(r["POS"], r["REF"], r["ALT"]) for r in records] == [(2, "C", "CTT"), (5, "T", "<DEL>")]


def test_inversion_on_minus_strand_uses_preceding_base_position():
    midsv_tags = ["=A", "=c", "=g", "=t", "=A"]
    records = report.vcf_exporter._midsv_to_vcf_records(midsv_tags, "chr1", 0, "allele01", 50)
    coordinates = {"chrom": "chr1", "start": 101, "end": 105, "strand": "-"}
    record = report.vcf_exporter._convert_records_to_genomic_coordinates(records, coordinates)[0]

    assert (record["POS"], record["INFO"]["END"], record["REF"]) == (101, 104, "T")


def test_export_to_vcf_reports_predicted_inversion(tmp_path):
    control_sequence = "AACCGGTTACGTTGCA"
    path_fasta = tmp_path / "sample" / "fasta" / f"{to_allele_key('control')}.fasta"
    path_fasta.parent.mkdir(parents=True)
    path_fasta.write_text(f">control\n{control_sequence}\n")
    # The bases in the inverted region are those of the inversion allele: revcomp("CGGTTA") = "TAACCG"
    midsv_tags = ["=A", "=A", "=C", *[f"={base}" for base in "taaccg"], *[f"={base}" for base in "CGTTGCA"]]

    report.vcf_exporter.export_to_vcf(tmp_path, "sample", None, {"allele01|inversion01|SV|100%": midsv_tags})

    path_vcf = next((tmp_path / "report" / "VCF" / "sample").glob("*.vcf"))
    records = [line.split("\t") for line in path_vcf.read_text().splitlines() if not line.startswith("#")]
    assert len(records) == 1
    assert records[0][1] == "3"
    assert records[0][3:5] == ["C", "<INV>"]
    assert "SVTYPE=INV;SEQ=CGGTTA" in records[0][7]
    assert "SVLEN" not in records[0][7]
    assert "END=9" in records[0][7]


def test_deletion_on_minus_strand_uses_preceding_base_position():
    midsv_tags = ["=A", "-C", "-G", "=T", "=A"]
    records = report.vcf_exporter._midsv_to_vcf_records(midsv_tags, "chr1", 0, "allele01", 50)
    coordinates = {"chrom": "chr1", "start": 101, "end": 105, "strand": "-"}
    record = report.vcf_exporter._convert_records_to_genomic_coordinates(records, coordinates)[0]

    # The plus strand is T(101) A(102) C(103) G(104) T(105), and C(103)-G(104) is deleted.
    assert (record["POS"], record["INFO"]["END"], record["REF"]) == (102, 104, "A")
    assert record["INFO"]["SEQ"] == "CG"


def test_deletion_from_first_base_is_described_with_following_base(tmp_path):
    _write_control(tmp_path, "ACGT")
    report.vcf_exporter.export_to_vcf(
        tmp_path, "sample", None, {"allele01|deletion01|SV|100%": ["-A", "-C", "=G", "=T"]}
    )
    path_vcf = next((tmp_path / "report" / "VCF" / "sample").glob("*.vcf"))
    records = [line.split("\t") for line in path_vcf.read_text().splitlines() if not line.startswith("#")]

    assert [(r[1], r[3], r[4]) for r in records] == [("1", "ACG", "G")]


def _write_control(tmp_path, sequence: str) -> None:
    path_fasta = tmp_path / "sample" / "fasta" / f"{to_allele_key('control')}.fasta"
    path_fasta.parent.mkdir(parents=True)
    path_fasta.write_text(f">control\n{sequence}\n")


def _export_records(tmp_path, allele: str, midsv_tags: list[str]) -> list[tuple[str, str, str]]:
    """Return (POS, ALT, END) of the exported records."""
    report.vcf_exporter.export_to_vcf(tmp_path, "sample", None, {f"allele01|{allele}|indels|100%": midsv_tags})
    path_vcf = next((tmp_path / "report" / "VCF" / "sample").glob("*.vcf"))
    records = [line.split("\t") for line in path_vcf.read_text().splitlines() if not line.startswith("#")]
    return [(r[1], r[4], r[7].split("END=")[1].split(";")[0]) for r in records]


def test_export_to_vcf_reports_predicted_deletion_with_short_flank(tmp_path):
    control = "".join(random.Random(1).choices("ACGT", k=3800))
    _write_control(tmp_path, control)
    midsv_tags = [f"-{base}" if 40 <= i < 3300 else f"={base}" for i, base in enumerate(control)]

    assert _export_records(tmp_path, "deletion01", midsv_tags) == [("40", "<DEL>", "3300")]


def test_export_to_vcf_reports_user_defined_deletion_with_split_alignment(tmp_path):
    """The left flank is aligned separately from the right flank, and not at all by map-ont."""
    control = "".join(random.Random(1).choices("ACGT", k=3800))
    _write_control(tmp_path, control)
    # The bases on both sides of the junction must differ so that the position is unique.
    start = next(i for i in range(365, 400) if control[i] != control[i + 2660] and control[i - 1] != control[i + 2659])
    allele = control[:start] + control[start + 2660 :]

    records = _export_records(tmp_path, "knockout", [f"={base}" for base in allele])

    assert records == [(str(start), "<DEL>", str(start + 2660))]


def test_export_to_vcf_does_not_hide_unaligned_end_of_sequenced_allele(tmp_path):
    rng = random.Random(1)
    control = "".join(rng.choices("ACGT", k=3000))
    _write_control(tmp_path, control)
    allele = "".join(rng.choices("ACGT", k=30)) + control[1000:]

    records = _export_records(tmp_path, "knockout", [f"={base}" for base in allele])

    # The first 1000 bases are replaced with 30 bases
    assert len(records) == 1
    position, alternate, end = records[0]
    assert (position, end) == ("1", "1000")
    assert allele.startswith(alternate)
