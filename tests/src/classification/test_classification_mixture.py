"""
Regression tests that classify synthetic reads with a known allele of origin.

Reads pass through the real mapping, MIDSV conversion, and classification steps, because
a biased allele score only becomes visible when alleles of different lengths compete for the same read.
"""

from __future__ import annotations

import gzip
import random
from collections import Counter
from types import SimpleNamespace

import pytest

from DAJIN2.core.classification.classifier import classify_alleles
from DAJIN2.core.preprocess.alignment.mapping import generate_sam
from DAJIN2.core.preprocess.alignment.midsv_caller import generate_midsv
from DAJIN2.utils.allele_handler import to_allele_key
from DAJIN2.utils.dna_handler import revcomp

LENGTH_CONTROL = 3820
NUM_READS = {"control": 30, "variant": 15}


def _random_sequence(rng: random.Random, length: int) -> str:
    return "".join(rng.choices("ACGT", k=length))


def _add_sequencing_errors(rng: random.Random, sequence: str, error_rate: float) -> str:
    """Introduce substitutions, insertions, and deletions at equal rates."""
    bases = []
    for base in sequence:
        if rng.random() >= error_rate:
            bases.append(base)
            continue
        error = rng.choice(["substitution", "insertion", "deletion"])
        if error == "substitution":
            bases.append(rng.choice([b for b in "ACGT" if b != base]))
        elif error == "insertion":
            bases.append(base + rng.choice("ACGT"))
    return "".join(bases)


def _simulate_read(rng: random.Random, sequence: str, error_rate: float) -> str:
    """Simulate a full-length read flanked by adapters, on a random strand."""
    read = _random_sequence(rng, 60) + _add_sequencing_errors(rng, sequence, error_rate) + _random_sequence(rng, 60)
    return revcomp(read) if rng.random() < 0.5 else read


def _build_variant(rng: random.Random, control: str, variant_type: str) -> str:
    if variant_type == "deletion":
        return control[:500] + control[3344:]
    if variant_type == "insertion":
        return control[:1900] + _random_sequence(rng, 1000) + control[1900:]
    if variant_type == "inversion":
        return control[:1400] + revcomp(control[1400:2400]) + control[2400:]
    raise ValueError(variant_type)


def _classify(tmp_path, fasta_alleles: dict[str, str], reads: dict[str, str]) -> dict[str, str]:
    ARGS = SimpleNamespace(
        tempdir=tmp_path, sample_name="sample", control_name="control", fasta_alleles=fasta_alleles, threads=1
    )
    path_fastq = tmp_path / "sample" / "fastq" / "sample.fastq.gz"
    path_fasta_directory = tmp_path / "sample" / "fasta"
    path_fastq.parent.mkdir(parents=True)
    path_fasta_directory.mkdir(parents=True)

    with gzip.open(path_fastq, "wt") as f:
        for qname, sequence in reads.items():
            f.write(f"@{qname}\n{sequence}\n+\n{'I' * len(sequence)}\n")

    paths_fasta = []
    for allele, sequence in fasta_alleles.items():
        path_fasta = path_fasta_directory / f"{to_allele_key(allele)}.fasta"
        path_fasta.write_text(f">{allele}\n{sequence}\n")
        paths_fasta.append(path_fasta)

    generate_sam(ARGS, paths_fasta)
    generate_midsv(ARGS)
    classified, _ = classify_alleles(tmp_path, fasta_alleles, "sample", no_filter=True)
    return {record["QNAME"]: record["ALLELE"] for record in classified}


@pytest.mark.parametrize("error_rate", [0.01, 0.05])
@pytest.mark.parametrize("variant_type", ["deletion", "insertion", "inversion"])
def test_reads_are_assigned_to_allele_of_origin(tmp_path, variant_type, error_rate):
    rng = random.Random(1)
    control = _random_sequence(rng, LENGTH_CONTROL)
    fasta_alleles = {"control": control, "variant": _build_variant(rng, control, variant_type)}

    reads = {
        f"{allele}_{i}": _simulate_read(rng, fasta_alleles[allele], error_rate)
        for allele, num_reads in NUM_READS.items()
        for i in range(num_reads)
    }
    assignments = _classify(tmp_path, fasta_alleles, reads)

    confusion = Counter((qname.split("_")[0], allele) for qname, allele in assignments.items())
    assert confusion == {(allele, allele): num_reads for allele, num_reads in NUM_READS.items()}


def test_allele_order_does_not_affect_assignment(tmp_path):
    rng = random.Random(1)
    control = _random_sequence(rng, LENGTH_CONTROL)
    deletion = _build_variant(rng, control, "deletion")
    reads = {f"control_{i}": _simulate_read(rng, control, 0.03) for i in range(10)}
    reads |= {f"variant_{i}": _simulate_read(rng, deletion, 0.03) for i in range(10)}

    forward = _classify(tmp_path / "forward", {"control": control, "variant": deletion}, reads)
    reverse = _classify(tmp_path / "reverse", {"variant": deletion, "control": control}, reads)

    assert forward == reverse


@pytest.mark.parametrize("error_rate", [0, 0.01, 0.05])
def test_duplicated_sequence_is_not_counted_twice(tmp_path, error_rate):
    """A control read must not be assigned to a tandem duplication by aligning the same bases to both copies."""
    rng = random.Random(9)
    left, right, repeat = (_random_sequence(rng, length) for length in (1300, 1300, 500))
    substituted_base = "A" if repeat[250] != "A" else "C"
    repeat_with_substitution = repeat[:250] + substituted_base + repeat[251:]
    fasta_alleles = {
        "control": left + repeat + right,
        "variant": left + repeat_with_substitution + repeat + right,
    }
    reads = {
        f"{allele}_{i}": _add_sequencing_errors(rng, sequence, error_rate)
        for allele, sequence in fasta_alleles.items()
        for i in range(15)
    }

    assignments = _classify(tmp_path, fasta_alleles, reads)

    assert all(allele == qname.split("_")[0] for qname, allele in assignments.items())


def test_deletion_with_microhomology_at_junction(tmp_path):
    rng = random.Random(1)
    control = _random_sequence(rng, LENGTH_CONTROL)
    repeat = control[1400:1425]
    control = control[:2400] + repeat + control[2425:]
    fasta_alleles = {"control": control, "variant": control[:1400] + control[2400:]}
    reads = {
        f"{allele}_{i}": _simulate_read(rng, sequence, 0.03)
        for allele, sequence in fasta_alleles.items()
        for i in range(15)
    }

    assignments = _classify(tmp_path, fasta_alleles, reads)

    assert all(allele == qname.split("_")[0] for qname, allele in assignments.items())
