from __future__ import annotations

from collections import Counter

import pysam
import pytest

from DAJIN2.core.report.bam_exporter import discard_cs_tag, update_genome_coordinates, write_sam_to_bam
from DAJIN2.utils.dna_handler import revcomp

CONTROL = "ACGGTCATTGCAGGCTTAAC" + "TTGACCGATAGCCATGGTCA" + "GGATCCTTAGCAATCGCGTA"


def _make_split_read(genome_coordinates: dict) -> list[list[str]]:
    """The read lacks the middle 20 bases of the control, and both alignments include the whole read."""
    read = CONTROL[:20] + CONTROL[40:]
    quality = "I" * len(read)
    sam = [
        ["@SQ", "SN:control", f"LN:{len(CONTROL)}"],
        ["read", "0", "control", "1", "60", "20M20S", "*", "0", "0", read, quality, f"cs:Z:={read[:20]}"],
        ["read", "0", "control", "41", "60", "20S20M", "*", "0", "0", read, quality, f"cs:Z:={read[20:]}"],
    ]
    return update_genome_coordinates([discard_cs_tag(record) for record in sam], genome_coordinates)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_bam_records_match_the_chromosome(tmp_path, strand):
    chromosome = "T" * 100 + (CONTROL if strand == "+" else revcomp(CONTROL)) + "T" * 40
    coordinates = {"chrom": "chr1", "start": 100, "end": 160, "strand": strand, "chrom_size": len(chromosome)}
    path_bam = tmp_path / "test.bam"

    write_sam_to_bam(_make_split_read(coordinates), path_bam)

    with pysam.AlignmentFile(str(path_bam)) as bam_file:
        records = list(bam_file)
    assert len(records) == 2
    assert Counter(record.is_supplementary for record in records) == {False: 1, True: 1}
    for record in records:
        aligned_pairs = record.get_aligned_pairs(matches_only=True)
        assert aligned_pairs
        assert all(record.query_sequence[query] == chromosome[ref] for query, ref in aligned_pairs)
        assert not record.has_tag("cs")


@pytest.mark.parametrize("chrom_size, suffix", [(1000, ".bai"), (600_000_000, ".csi")])
def test_long_chromosomes_are_indexed(tmp_path, chrom_size, suffix):
    coordinates = {"chrom": "chr1", "start": chrom_size - 100, "end": chrom_size - 40, "strand": "+"}
    path_bam = tmp_path / "test.bam"

    write_sam_to_bam(_make_split_read(coordinates | {"chrom_size": chrom_size}), path_bam)

    assert path_bam.with_name(path_bam.name + suffix).exists()
    with pysam.AlignmentFile(str(path_bam)) as bam_file:
        assert len(list(bam_file.fetch("chr1", chrom_size - 100, chrom_size - 40))) == 2
