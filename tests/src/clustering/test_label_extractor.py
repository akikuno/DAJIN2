from __future__ import annotations

import pickle

from DAJIN2.core.clustering.label_extractor import extract_homopolymer_loci, extract_loci_different_from_control


def test_extract_loci_different_from_control(tmp_path):
    """Most of the control reads have an insertion at the junction of a deletion allele."""
    counts = {"=": [100] * 50, "+": [0] * 50, "-": [5] * 50, "*": [0] * 50}
    counts["="][30], counts["+"][30] = 30, 70
    counts["="][5], counts["*"][5] = 1, 99  # A designed substitution does not affect the surrounding loci
    path = tmp_path / "count.pickle"
    path.write_bytes(pickle.dumps(counts))
    assert extract_loci_different_from_control(path) == {5, *range(20, 41)}


def test_extract_homopolymer_loci():
    assert extract_homopolymer_loci("ACCGTTTAgggGA") == {4, 5, 6, 7, 8, 9, 10, 11, 12}
    assert extract_homopolymer_loci("ACCGTTA") == set()
