import random

import numpy as np

from DAJIN2.core.consensus.consensus_mutation_analyzer import calc_threshold, extract_loci_with_third_base
from DAJIN2.utils import fileio


def test_extract_loci_with_third_base(tmp_path):
    """Substitutions shared by the sample and control, such as strain differences from the reference, are excluded."""
    path_sample, path_control = tmp_path / "sample.jsonl", tmp_path / "control.jsonl"
    fileio.write_jsonl([{"MIDSV": "*GC,*AT,=C,*GT"}] * 9 + [{"MIDSV": "*GT,-A,*CA,=N"}], path_sample)
    fileio.write_jsonl([{"MIDSV": "*GT,*AT,*CA,*GT"}] * 10, path_control)
    loci = extract_loci_with_third_base(path_sample, path_control, [100, 90, 10, 100], [100, 100, 100, 100])
    assert loci == {0}
    assert extract_loci_with_third_base(path_sample, path_control, [0, 0, 0, 0], [100, 100, 100, 100]) == set()


def test_threshold_does_not_depend_on_the_order_of_values():
    rng = random.Random(2)
    values = [int(200 * rng.random() ** 3) for _ in range(2000)]
    thresholds = set()
    for seed in range(8):
        random.Random(seed).shuffle(values)
        thresholds.add(calc_threshold(np.array(values)))
    assert len(thresholds) == 1
    assert 0 < thresholds.pop() < 200
