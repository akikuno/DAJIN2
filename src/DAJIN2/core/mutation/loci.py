"""Finalize candidate sites after each stage has selected its own evidence."""

from pathlib import Path

import numpy as np

from DAJIN2.core.mutation.homopolymer_handler import extract_sequence_errors_in_homopolymer_loci
from DAJIN2.core.mutation.indel_merger import (
    add_knockin_loci,
    discard_errors,
    merge_index_of_consecutive_indel,
    transpose_mutation_loci,
)
from DAJIN2.core.mutation.strand_bias_handler import extract_sequence_errors_in_strand_biased_loci
from DAJIN2.utils import fileio


def finalize_loci(
    candidates: dict[str, set[int]],
    sequence: str,
    sample: dict[str, np.ndarray],
    control: dict[str, np.ndarray],
    *,
    path_midsv_sample: Path,
    path_knockin: Path,
) -> list[set[str]]:
    """Include designed sites, evaluate both error filters on the same sites, then join adjacent indels."""
    if path_knockin.exists():
        candidates = add_knockin_loci(candidates, fileio.load_pickle(path_knockin))

    homopolymer_errors = extract_sequence_errors_in_homopolymer_loci(sequence, sample, control, candidates)
    strand_errors = extract_sequence_errors_in_strand_biased_loci(
        path_midsv_sample, transpose_mutation_loci(candidates, sequence)
    )
    retained = discard_errors(discard_errors(candidates, homopolymer_errors), strand_errors)
    return transpose_mutation_loci(merge_index_of_consecutive_indel(retained), sequence)
