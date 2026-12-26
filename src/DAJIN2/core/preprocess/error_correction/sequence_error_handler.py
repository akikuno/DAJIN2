from __future__ import annotations

import gzip
from collections.abc import Callable, Iterable, Iterator
from pathlib import Path

import numpy as np
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, ConstantKernel, WhiteKernel
from sklearn.linear_model import LogisticRegression

from DAJIN2.core.preprocess.error_correction.sequence_error_fastq import (
    extract_qname_from_fastq_identifier,
    format_fastq_record,
)
from DAJIN2.utils import fileio, midsv_handler
from DAJIN2.utils.allele_handler import to_allele_key
from DAJIN2.utils.fastx_handler import read_fastq

###############################################################################
# Detect sequence errors
###############################################################################


def check_number_of_reads(num_reads: int, name: str, min_reads: int) -> None:
    if num_reads < min_reads:
        raise ValueError(
            f"Usable reads of {name} aligned to the control allele: {num_reads} (at least {min_reads} required). "
            "Check that the FASTQ files contain enough reads and that the control allele in the FASTA file is correct."
        )


def load_midsv_on_control_allele(tempdir: Path, control_or_sample: str) -> Iterable[dict]:
    """Return an empty list when no reads are aligned, because the file is not created."""
    path_midsv = Path(
        tempdir, control_or_sample, "midsv", to_allele_key("control"), f"{control_or_sample}_midsv.jsonl"
    )
    return fileio.read_jsonl(path_midsv) if path_midsv.exists() else []


def convert_nm_tag(midsv_tags: list[str]) -> str:
    """Convert MIDSV tokens with '=N' reference bases to N and mapped bases to M."""
    return "".join(["N" if midsv_handler.is_n_tag(tag) else "M" for tag in midsv_tags])


def extract_n_features(nm_tags: Iterable[str]) -> np.ndarray[np.float64]:
    """Extract N ratio and maximum N-run length from NM feature strings."""
    features = []
    for s in nm_tags:
        total_length = len(s)
        n_count = s.count("N")
        n_ratio = n_count / total_length if total_length > 0 else 0
        max_n_run = max([len(run) for run in s.split("M")] + [0])
        features.append([n_ratio, max_n_run])
    return np.array(features)


def split_control_reads(features: np.ndarray) -> np.ndarray:
    """Split on either unread fraction or longest unread run, scoring both features.

    Consider every threshold between distinct values on each axis. Maximizing
    the between-group sum of squares minimizes the within-group sum of squares
    among these splits. Sort ties on the other axis for repeatable summation.
    """
    n = len(features)
    labels = np.zeros(n, dtype=bool)
    best = -1.0
    for axis in (1, 0):
        order = np.lexsort((features[:, 1 - axis], features[:, axis]))
        ordered = features[order]
        cuts = np.flatnonzero(np.diff(ordered[:, axis])) + 1
        if not cuts.size:
            continue
        sums = np.cumsum(ordered, axis=0)
        lower = sums[cuts - 1]
        delta = lower / cuts[:, None] - (sums[-1] - lower) / (n - cuts[:, None])
        scores = cuts * (n - cuts) * np.sum(delta**2, axis=1)
        index = np.argmax(scores)
        if scores[index] > best:
            best = scores[index]
            labels = features[:, axis] >= ordered[cuts[index], axis]
    return labels


def detect_sequence_error_reads_in_control(ARGS) -> None:
    # Convert MIDSV tags to compact NM feature strings.
    midsv_control = load_midsv_on_control_allele(ARGS.tempdir, ARGS.control_name)
    reads = [(convert_nm_tag(m["MIDSV"].split(",")), m["QNAME"]) for m in midsv_control]
    check_number_of_reads(len(reads), ARGS.control_name, min_reads=2)  # The reads are divided into two groups
    nm_tags, qnames = zip(*reads)

    features = extract_n_features(nm_tags)
    errors = split_control_reads(features)
    if errors.any():
        # The upper group can have longer runs but fewer unread bases overall.
        matches = np.array([tag.count("M") for tag in nm_tags])
        if np.median(matches[errors]) > np.median(matches[~errors]):
            errors = ~errors

    qnames_without_error = [qname for qname, error in zip(qnames, errors) if not error]
    check_number_of_reads(len(qnames_without_error), ARGS.control_name, min_reads=2)

    error_fraction = np.count_nonzero(errors) / len(qnames)

    # Output QNAMEs of sequences with sequence errors and the fraction of sequence errors
    Path(ARGS.tempdir, ARGS.control_name, "sequence_error").mkdir(parents=True, exist_ok=True)

    # Output QNAMEs of sequences with sequence errors and the fraction of sequence errors
    path_qnames_without_error = Path(ARGS.tempdir, ARGS.control_name, "sequence_error", "qnames_without_error.txt")
    path_qnames_without_error.write_text("\n".join(qnames_without_error) + "\n")
    path_error_fraction = Path(ARGS.tempdir, ARGS.control_name, "sequence_error", "error_fraction.txt")
    path_error_fraction.write_text(str(error_fraction) + "\n")


def load_midsv_to_nm_tags(file_path: Path, filter_condition: Callable) -> Iterator[str]:
    """Load MIDSV records and convert them to NM feature strings."""
    midsv = fileio.read_jsonl(file_path)
    filtered_midsv = (m for m in midsv if filter_condition(m))
    return (convert_nm_tag(m["MIDSV"].split(",")) for m in filtered_midsv)


def detect_sequence_error_reads_in_sample(ARGS) -> None:
    control_key = to_allele_key("control")
    path_qnames_without_error = Path(ARGS.tempdir, ARGS.control_name, "sequence_error", "qnames_without_error.txt")
    qnames_without_error = set(path_qnames_without_error.read_text().splitlines())

    path_midsv_control = Path(
        ARGS.tempdir, ARGS.control_name, "midsv", control_key, f"{ARGS.control_name}_midsv.jsonl"
    )
    nm_tags_without_error = load_midsv_to_nm_tags(path_midsv_control, lambda m: m["QNAME"] in qnames_without_error)
    nm_tags_with_error = load_midsv_to_nm_tags(
        path_midsv_control,
        lambda m: m["QNAME"] not in qnames_without_error,
    )

    n_features_without_error = extract_n_features(nm_tags_without_error)
    n_features_with_error = extract_n_features(nm_tags_with_error)

    path_midsv_sample = Path(ARGS.tempdir, ARGS.sample_name, "midsv", control_key, f"{ARGS.sample_name}_midsv.jsonl")
    midsv_sample = load_midsv_on_control_allele(ARGS.tempdir, ARGS.sample_name)
    nm_tags_sample = (convert_nm_tag(m["MIDSV"].split(",")) for m in midsv_sample)

    n_features_sample = extract_n_features(nm_tags_sample)
    check_number_of_reads(len(n_features_sample), ARGS.sample_name, min_reads=1)
    if len(n_features_with_error) == 0 or len(n_features_without_error) == 0:
        # Sequence errors cannot be learned when all control reads are the same, such as reads without unknown bases
        labels = np.zeros(len(n_features_sample), dtype=int)
    else:
        X = np.vstack([n_features_without_error, n_features_with_error])
        y = np.array([0] * len(n_features_without_error) + [1] * len(n_features_with_error))
        labels = LogisticRegression(random_state=0).fit(X, y).predict(n_features_sample)

    midsv_sample = fileio.read_jsonl(path_midsv_sample)
    qnames_without_error = [m["QNAME"] for m, label in zip(midsv_sample, labels) if label == 0]
    check_number_of_reads(len(qnames_without_error), ARGS.sample_name, min_reads=1)

    # Output QNAMEs of sequences with sequence errors and the fraction of sequence errors
    Path(ARGS.tempdir, ARGS.sample_name, "sequence_error").mkdir(parents=True, exist_ok=True)
    path_qnames_without_error = Path(ARGS.tempdir, ARGS.sample_name, "sequence_error", "qnames_without_error.txt")
    path_qnames_without_error.write_text("\n".join(qnames_without_error) + "\n")


def detect_sequence_error_reads(ARGS, is_control: bool = False) -> None:
    if is_control:
        detect_sequence_error_reads_in_control(ARGS)
    else:
        detect_sequence_error_reads_in_sample(ARGS)


###############################################################################
# Split FASTQ by sequence error
###############################################################################


def split_fastq_by_sequence_error(ARGS, is_control: bool = False) -> None:
    if is_control:
        NAME = ARGS.control_name
    else:
        NAME = ARGS.sample_name

    path_qnames_without_error = Path(ARGS.tempdir, NAME, "sequence_error", "qnames_without_error.txt")
    qnames_without_error = set(path_qnames_without_error.read_text().splitlines())

    path_fastq = Path(ARGS.tempdir, NAME, "fastq", f"{NAME}.fastq.gz")
    path_fastq_error = Path(ARGS.tempdir, NAME, "fastq", f"{NAME}_sequence_error.fastq.gz")

    path_fastq_passed = path_fastq.with_name(f"tmp_{path_fastq.name}")

    # -----------------------------------------------------
    # Output FASTQ files
    # -----------------------------------------------------
    with gzip.open(path_fastq_passed, "wt") as f_passed, gzip.open(path_fastq_error, "wt") as f_error:
        for read in read_fastq(path_fastq):
            qname = extract_qname_from_fastq_identifier(read["identifier"])
            f = f_passed if qname in qnames_without_error else f_error
            f.write(format_fastq_record(read))
    path_fastq_passed.replace(path_fastq)


###############################################################################
# Replace MIDSV files without sequence errors
###############################################################################


def replace_midsv_without_sequence_errors(ARGS) -> None:
    path_qnames_without_error = Path(ARGS.tempdir, ARGS.sample_name, "sequence_error", "qnames_without_error.txt")
    qnames_without_error = set(path_qnames_without_error.read_text().splitlines())

    for path_midsv in Path(ARGS.tempdir, ARGS.sample_name, "midsv").glob(f"*/{ARGS.sample_name}_midsv.jsonl"):
        midsv_sample = fileio.read_jsonl(path_midsv)
        midsv_sample_filtered = [m for m in midsv_sample if m["QNAME"] in qnames_without_error]
        fileio.write_jsonl(midsv_sample_filtered, path_midsv)


###############################################################################
# Detect sequence errors using in-sample control
###############################################################################


def _detect_anomalies_with_gp(
    mutation_frequencies: list[float],
    n_train_points: int = 150,
    length_scale: float = 10.0,
    noise_level: float = 5.0,
    sigma_threshold: float = 2.0,
) -> set[int]:
    """
    Detect anomalies in a 1D time-series using Gaussian Process Regression (GPR).
    This function learns a smooth model from the first and last parts of the data,
    then flags points that deviate more than `sigma_threshold` standard deviations.
    """

    # --- Prepare training data using first and last n_train_points ---
    insample_control = np.concatenate([mutation_frequencies[:n_train_points], mutation_frequencies[-n_train_points:]])
    x_train = np.arange(len(insample_control)).reshape(-1, 1)
    y_train = insample_control.astype(float)

    # --- Define kernel (RBF + White noise, with reasonable parameter bounds) ---
    kernel = ConstantKernel(1.0, (1e-3, 1e3)) * RBF(
        length_scale=length_scale, length_scale_bounds=(2.0, 200.0)
    ) + WhiteKernel(noise_level=noise_level, noise_level_bounds=(1e-6, 10.0))

    # --- Initialize and train GP model ---
    gp = GaussianProcessRegressor(
        kernel=kernel,
        alpha=0.0,
        normalize_y=True,
        n_restarts_optimizer=5,
        random_state=0,
    )
    gp.fit(x_train, y_train)

    # --- Predict on the full time-series (using time index as input feature) ---
    x_pred = np.arange(len(mutation_frequencies)).reshape(-1, 1)
    y_mean, y_std = gp.predict(x_pred, return_std=True)

    # --- Compute anomaly thresholds and mask ---
    thr_up = y_mean + sigma_threshold * y_std
    thr_lo = y_mean - sigma_threshold * y_std
    anomaly_mask = (mutation_frequencies > thr_up) | (mutation_frequencies < thr_lo)

    return {i for i, v in enumerate(anomaly_mask) if v}


def extract_sequence_errors_using_insample_control(
    indels_normalized_sample: dict[str, list[float]], sigma_threshold: float = 2.0
) -> dict[str, set[int]]:
    """Extract sequence error loci using in-sample control with Gaussian Process Regression."""
    errors_using_insample_control: dict[str, set[int]] = {}
    for mut in {"+", "-", "*"}:
        mutation_frequencies = indels_normalized_sample[mut]
        idx_outliers = _detect_anomalies_with_gp(mutation_frequencies, sigma_threshold=sigma_threshold)
        errors_using_insample_control[mut] = idx_outliers
    return errors_using_insample_control
