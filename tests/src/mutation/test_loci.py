from types import SimpleNamespace

import numpy as np
import pytest

from DAJIN2.core import preprocess
from DAJIN2.core.consensus import consensus_mutation_analyzer as consensus
from DAJIN2.core.mutation import loci
from DAJIN2.core.mutation.strand_bias_handler import extract_sequence_errors_in_strand_biased_loci
from DAJIN2.utils import fileio


@pytest.mark.parametrize("knockin", [False, True])
def test_filters_see_the_same_candidates_before_indels_are_joined(tmp_path, monkeypatch, knockin):
    candidates = {"+": {1, 4}, "-": {6}, "*": {7}}
    site = tmp_path / "knockin.pickle"
    if knockin:
        fileio.save_pickle({9}, site)
    sequence = "ACGTACGTAC"
    path = tmp_path / "sample.jsonl"
    sample, control = {}, {}

    def homopolymer_filter(seq, s, c, positions):
        assert seq == sequence and s is sample and c is control
        assert positions["+"] == ({1, 4, 9} if knockin else {1, 4})
        return {"+": set(), "-": {6}, "*": set()}

    def strand_filter(reads, positions):
        assert reads == path
        assert positions[2] == set()
        assert positions[6] == {"-"}
        assert positions[9] == ({"+", "-", "*"} if knockin else set())
        return {"+": set(), "-": set(), "*": {7}}

    monkeypatch.setattr(loci, "extract_sequence_errors_in_homopolymer_loci", homopolymer_filter)
    monkeypatch.setattr(loci, "extract_sequence_errors_in_strand_biased_loci", strand_filter)
    result = loci.finalize_loci(candidates, sequence, sample, control, path_midsv_sample=path, path_knockin=site)
    assert result[1:5] == [{"+"}] * 4
    assert "-" not in result[6] and "*" not in result[7]
    assert result[9] == ({"+", "-", "*"} if knockin else set())
    assert candidates == {"+": {1, 4}, "-": {6}, "*": {7}}


def test_cluster_uses_selected_control_once_and_preserves_raw_frequencies(tmp_path, monkeypatch):
    args = SimpleNamespace(fasta_alleles={"target": "ACG"}, tempdir=tmp_path, sample_name="s", control_name="c")
    path = tmp_path / "s_sample.jsonl"
    selected = tmp_path / "control.jsonl"
    fileio.write_jsonl([{"MIDSV": "=A,*CT,=G", "STRAND": strand} for strand in "+-"], path)
    fileio.write_jsonl([{"MIDSV": "-A,*CA,=G", "STRAND": strand} for strand in "+-"], selected)
    monkeypatch.setattr(consensus, "extract_path_control", lambda *args: selected)
    monkeypatch.setattr(consensus, "extract_path_n_filtered_control", lambda *args: selected)
    monkeypatch.setattr(consensus, "cache_selected_control_by_similarity", lambda *args: None)

    def detect(sample, control, thresholds, is_consensus):
        assert is_consensus and control["-"][0] == sample["-"][0] == 0
        assert thresholds == {"+": 10, "-": 10, "*": 10}
        return {"+": set(), "-": set(), "*": set()}

    monkeypatch.setattr(consensus, "calc_threshold", lambda values: float(np.mean(values)))
    monkeypatch.setattr(consensus, "extract_anomal_loci", detect)
    with monkeypatch.context() as patch:
        patch.setattr(fileio, "load_pickle", lambda path: pytest.fail(f"unexpected cache reload: {path}"))
        assert consensus.extract_cluster_loci(args, path, "target") == [set(), {"*"}, set()]
    assert fileio.load_pickle(tmp_path / "normalized_control.pickle")["-"][0] == 100
    assert fileio.load_pickle(tmp_path / "normalized_sample.pickle")["-"][0] == 0


def test_strand_filter_is_still_available_through_preprocess():
    assert preprocess.extract_sequence_errors_in_strand_biased_loci is extract_sequence_errors_in_strand_biased_loci
