from DAJIN2.core.consensus.clust_formatter import downsample_by_label, remove_minor_alleles


def test_basic_downsample_by_label():
    sample = [{"LABEL": 1, "DATA": i} for i in range(1500)]
    subset = downsample_by_label(sample)
    assert len(subset) == 1000  # Default num value is 1000
    assert all(item["LABEL"] == 1 for item in subset)


def test_downsample_by_label_with_custom_num():
    sample = [{"LABEL": 1, "DATA": i} for i in range(1500)]
    subset = downsample_by_label(sample, num=500)
    assert len(subset) == 500


def test_downsample_by_label_with_multiple_labels():
    sample = [{"LABEL": 1, "DATA": i} for i in range(500)] + [{"LABEL": 2, "DATA": i} for i in range(500)]
    subset = downsample_by_label(sample)
    assert len(subset) == 1000
    assert len([item for item in subset if item["LABEL"] == 1]) == 500
    assert len([item for item in subset if item["LABEL"] == 2]) == 500


def test_downsample_by_label_with_less_than_num():
    sample = [{"LABEL": 1, "DATA": i} for i in range(400)]
    subset = downsample_by_label(sample, num=500)
    assert len(subset) == 400


def test_downsample_by_label_with_multiple_labels_with_less_than_nu():
    sample = [{"LABEL": 1, "DATA": i} for i in range(500)] + [{"LABEL": 2, "DATA": i} for i in range(500)]
    subset = downsample_by_label(sample, num=200)
    assert len(subset) == 400
    assert len([item for item in subset if item["LABEL"] == 1]) == 200
    assert len([item for item in subset if item["LABEL"] == 2]) == 200


def test_downsample_by_label_with_empty_sample():
    sample = []
    subset = downsample_by_label(sample)
    assert len(subset) == 0


def test_remove_minor_alleles_keeps_the_largest_allele_of_a_few_reads():
    sample = [{"LABEL": label, "PERCENT": percent} for label, percent in [(1, 75), (1, 75), (1, 75), (2, 25)]]
    result = remove_minor_alleles(sample)
    assert [(c["LABEL"], c["PERCENT"]) for c in result] == [(1, 100)] * 3


def test_remove_minor_alleles_removes_alleles_with_fewer_than_5_reads():
    sample = [{"LABEL": 1, "PERCENT": 60} for _ in range(6)] + [{"LABEL": 2, "PERCENT": 40} for _ in range(4)]
    assert {c["LABEL"] for c in remove_minor_alleles(sample)} == {1}
