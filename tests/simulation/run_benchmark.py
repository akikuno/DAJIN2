"""Run DAJIN2 on simulated reads, and compare the reported alleles with the truth.

Usage: python tests/simulation/run_benchmark.py OUTPUT_DIR [--cases flox inversion] [--seeds 1 2] [--jobs 4] [--reverse]
"""

from __future__ import annotations

import argparse
import json
import random
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
from rapidfuzz.distance import Levenshtein

sys.path.insert(0, str(Path(__file__).resolve().parent))
from simulator import Case, build_cases, write_inputs  # noqa: E402

from DAJIN2.utils.dna_handler import revcomp  # noqa: E402
from DAJIN2.utils.fileio import read_fasta  # noqa: E402

MAX_PERCENT_ERROR = 5
RUN_DAJIN2 = "from DAJIN2.main import execute; execute()"


def run_dajin2(directory: Path) -> tuple[int, float, float]:
    """Return the exit code, elapsed seconds, and maximum memory (MB) of the largest process."""
    options = ["-s", "sample", "-c", "control", "-a", "alleles.fa", "-n", "result", "-t", "1"]
    # `resource` accumulates over all the children, so that each analysis is measured in its own Python process
    code = (
        "import json, resource, subprocess, sys; "
        "p = subprocess.run(sys.argv[1:], stdout=open('stdout.txt', 'w'), stderr=open('stderr.txt', 'w')); "
        "print(json.dumps([p.returncode, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss]))"
    )
    start = time.monotonic()
    command = [sys.executable, "-c", code, sys.executable, "-W", "ignore", "-c", RUN_DAJIN2, *options]
    output = subprocess.run(command, cwd=directory, capture_output=True, text=True, check=True).stdout
    return_code, max_rss = json.loads(output)
    megabytes = max_rss / (1024**2 if sys.platform == "darwin" else 1024)
    return return_code, time.monotonic() - start, megabytes


def read_reported_alleles(directory: Path) -> dict[str, tuple[str, float]]:
    results = directory / "DAJIN_Results" / "result"
    df = pd.read_excel(results / "read_summary.xlsx")
    alleles = {}
    for label, percent in zip(df["Label"], df["Percent of reads"]):
        path_fasta = next((results / "FASTA" / "sample").glob(f"sample_{label.lower()}_*.fasta"))
        sequence = next(iter(read_fasta(path_fasta)))["sequence"].upper()
        alleles[path_fasta.stem] = (sequence, float(percent))
    return alleles


def compare(case: Case, reported: dict[str, tuple[str, float]]) -> dict:
    """An allele is recovered only when its whole sequence is identical to the truth."""
    percents = dict.fromkeys(case.truth, 0.0)
    false_alleles = []
    for name, (sequence, percent) in reported.items():
        distances = {a: Levenshtein.distance(sequence, truth) for a, (truth, _) in case.truth.items()}
        nearest = min(distances, key=distances.get)
        if distances[nearest] == 0:
            percents[nearest] += percent
        else:
            false_alleles.append(
                {"name": name, "percent": percent, "nearest": nearest, "distance": distances[nearest]}
            )
    errors = {allele: round(percents[allele] - case.truth[allele][1], 2) for allele in case.truth}
    missing = [allele for allele, percent in percents.items() if percent == 0]
    is_passed = not missing and not false_alleles and all(abs(e) <= MAX_PERCENT_ERROR for e in errors.values())
    return {"passed": is_passed, "missing": missing, "false_alleles": false_alleles, "percent_errors": errors}


def reverse_alleles(directory: Path, case: Case) -> Case:
    """Use the reverse complement of the FASTA alleles for the same reads. The results should not depend on the strand."""
    alleles = {allele: revcomp(sequence) for allele, sequence in case.alleles.items()}
    fasta = "".join(f">{allele}\n{sequence}\n" for allele, sequence in alleles.items())
    (directory / "alleles.fa").write_text(fasta)
    return Case({allele: (revcomp(sequence), percent) for allele, (sequence, percent) in case.truth.items()}, alleles)


def run_case(
    directory: Path, name: str, seed: int, num_reads: int, error_rate: float, is_reversed: bool = False
) -> dict:
    case = build_cases(random.Random(seed))[name]
    directory.mkdir(parents=True)
    write_inputs(directory, case, seed, num_reads, error_rate)
    if is_reversed:
        case = reverse_alleles(directory, case)
    return_code, seconds, megabytes = run_dajin2(directory)
    result = {
        "case": name,
        "seed": seed,
        "is_reversed": is_reversed,
        "seconds": round(seconds, 1),
        "megabytes": round(megabytes),
    }
    if return_code:
        return result | {"passed": False, "error": (directory / "stderr.txt").read_text()[-500:]}
    return result | compare(case, read_reported_alleles(directory))


def main() -> None:
    names = list(build_cases(random.Random(0)))
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output", type=Path, help="A new directory for the inputs and results")
    parser.add_argument("--cases", nargs="+", choices=names, default=names)
    parser.add_argument("--seeds", nargs="+", type=int, default=[1])
    parser.add_argument("--num-reads", type=int, default=1000)
    parser.add_argument("--error-rate", type=float, default=0.03)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--reverse", action="store_true", help="Use the reverse complement of the alleles")
    args = parser.parse_args()

    args.output.mkdir(parents=True)
    with ThreadPoolExecutor(args.jobs) as executor:
        futures = [
            executor.submit(
                run_case,
                args.output.resolve() / f"{name}_{seed}",
                name,
                seed,
                args.num_reads,
                args.error_rate,
                args.reverse,
            )
            for name in args.cases
            for seed in args.seeds
        ]
        results = []
        for future in futures:
            results.append(future.result())
            print(json.dumps(results[-1]), flush=True)

    (args.output / "results.jsonl").write_text("".join(json.dumps(result) + "\n" for result in results))
    num_passed = sum(result["passed"] for result in results)
    print(f"{num_passed}/{len(results)} passed")
    sys.exit(num_passed != len(results))


if __name__ == "__main__":
    main()
