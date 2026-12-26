"""Simulate amplicon reads from alleles whose sequences and percentages are known."""

from __future__ import annotations

import gzip
import random
from dataclasses import dataclass, field
from pathlib import Path

from DAJIN2.utils.dna_handler import revcomp

LENGTH_CONTROL = 2500
LOXP = "ATAACTTCGTATAGCATACATTATACGAAGTTAT"


@dataclass(frozen=True)
class Case:
    """`truth` maps allele names to (sequence, percentage). `alleles` are the sequences given to DAJIN2 by the user."""

    truth: dict[str, tuple[str, float]]
    alleles: dict[str, str] = field(default_factory=dict)


def random_sequence(rng: random.Random, length: int) -> str:
    return "".join(rng.choices("ACGT", k=length))


def substitute(sequence: str, positions: list[int]) -> str:
    """Replace the bases by transversions (A<->C, G<->T)."""
    bases = list(sequence)
    for position in positions:
        bases[position] = {"A": "C", "C": "A", "G": "T", "T": "G"}[bases[position]]
    return "".join(bases)


def build_cases(rng: random.Random) -> dict[str, Case]:
    control = random_sequence(rng, LENGTH_CONTROL)
    # Unique bases around the edited sites prevent ambiguous positions of indels
    control = control[:1200] + "ACGTCAGT" + control[1208:]
    small_deletion = control[:1202] + control[1207:]
    small_insertion = control[:1204] + "GGATTC" + control[1204:]
    left_loxp = control[:800] + LOXP + control[800:]
    flox = control[:800] + LOXP + control[800:1700] + LOXP + control[1700:]
    target = substitute(control, [1203])
    dense = [1200 + i for i in (0, 3, 5, 9, 12, 16, 20, 27, 33, 40)]

    def mix(sequences: dict[str, tuple[str, float]], alleles: dict[str, str] | None = None) -> Case:
        percent_control = 100 - sum(percent for _, percent in sequences.values())
        truth = {"control": (control, percent_control)} if percent_control else {}
        return Case(truth | sequences, {"control": control} | (alleles or {}))

    return {
        "control_only": mix({}),
        "substitution": mix({"substitution": (substitute(control, [1203]), 50)}),
        "low_frequency_substitution": mix({"substitution": (substitute(control, [1203]), 5)}),
        "low_frequency_deletion": mix({"deletion1": (control[:1205] + control[1206:], 5)}),
        "small_indels": mix({"deletion5": (small_deletion, 30), "insertion6": (small_insertion, 20)}),
        "homozygous_substitution": mix({"substitution": (substitute(control, [1203]), 100)}),
        "homozygous_deletion": mix({"deletion5": (control[:1202] + control[1207:], 100)}),
        "homozygous_insertion": mix({"insertion6": (control[:1204] + "GGATTC" + control[1204:], 100)}),
        "shared_substitution": mix(
            {
                "substitution": (substitute(control, [1203]), 60),
                "two_substitutions": (substitute(control, [1203, 1500]), 40),
            }
        ),
        "dense_substitutions": mix({"dense": (substitute(control, dense), 50)}),
        "large_deletion": mix({"deletion800": (control[:900] + control[1700:], 50)}),
        "large_insertion": mix({"insertion400": (control[:1204] + random_sequence(rng, 400) + control[1204:], 50)}),
        "inversion": mix({"inversion600": (control[:900] + revcomp(control[900:1500]) + control[1500:], 50)}),
        "flox": mix({"flox": (flox, 50), "left_loxp": (left_loxp, 20)}, {"flox": flox}),
        "flox_with_substitution": mix(
            {"flox": (flox, 40), "flox_substitution": (substitute(flox, [1203]), 30)}, {"flox": flox}
        ),
        "known_substitution": mix({"target": (target, 50)}, {"target": target}),
        "known_substitution_with_deletion": mix(
            {"target": (target, 5), "target_deletion": (target[:1210] + target[1211:], 40)}, {"target": target}
        ),
        "homozygous_codon": mix({"codon": (substitute(control, [1203, 1204, 1205]), 100)}),
        # The correction of sequencing errors must not remove minor alleles similar to a major one
        "minor_deletion_near_substitution": mix(
            {
                "substitution": (substitute(control, [1203]), 88),
                "substitution_deletion": (substitute(control, [1203])[:1206] + control[1207:], 12),
            }
        ),
        "minor_substitution_near_deletion": mix(
            {"deletion5": (small_deletion, 88), "deletion5_substitution": (substitute(small_deletion, [1210]), 12)}
        ),
    }


def add_sequencing_errors(rng: random.Random, sequence: str, error_rate: float) -> str:
    """Introduce errors at the given rate. Deletions are three times more frequent within homopolymers."""
    bases = []
    for i, base in enumerate(sequence):
        # Every triplet in this window contains i, including the one centered on i.
        is_homopolymer = base * 3 in sequence[max(0, i - 2) : i + 3]
        rate_deletion = error_rate / 3 * (3 if is_homopolymer else 1)
        value = rng.random()
        if value < rate_deletion:
            continue
        if value < rate_deletion + error_rate / 3:
            bases.append(rng.choice([b for b in "ACGT" if b != base]))
        elif value < rate_deletion + error_rate * 2 / 3:
            bases.append(base + rng.choice("ACGT"))
        else:
            bases.append(base)
    return "".join(bases)


def write_reads(
    rng: random.Random, path_fastq: Path, truth: dict[str, tuple[str, float]], num_reads: int, error_rate: float
) -> dict[str, int]:
    """Write full-length reads on random strands. The allele of origin is recorded in the read name."""
    path_fastq.parent.mkdir(parents=True)
    counts = {allele: round(num_reads * percent / 100) for allele, (_, percent) in truth.items()}
    reads = []
    for allele, count in counts.items():
        for i in range(count):
            read = add_sequencing_errors(rng, truth[allele][0], error_rate)
            reads.append((f"{allele}:{i}", revcomp(read) if rng.random() < 0.5 else read))
    rng.shuffle(reads)
    with gzip.open(path_fastq, "wt") as f:
        for qname, sequence in reads:
            f.write(f"@{qname}\n{sequence}\n+\n{'5' * len(sequence)}\n")
    return counts


def write_inputs(directory: Path, case: Case, seed: int, num_reads: int, error_rate: float) -> dict[str, int]:
    rng = random.Random(seed)
    control = {"control": (case.alleles["control"], 100)}
    write_reads(rng, directory / "control" / "control.fastq.gz", control, num_reads, error_rate)
    counts = write_reads(rng, directory / "sample" / "sample.fastq.gz", case.truth, num_reads, error_rate)
    fasta = "".join(f">{allele}\n{sequence}\n" for allele, sequence in case.alleles.items())
    (directory / "alleles.fa").write_text(fasta)
    return counts
