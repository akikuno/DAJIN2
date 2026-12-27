import json

import pytest

from DAJIN2.core.clustering import score_handler


def test_call_count():
    midsv_tags_sample = [["=A", "*ag", "-gg", "=T"], ["=A", "-a", "-gg", "*ag"]]
    result = score_handler.call_count(iter(midsv_tags_sample))
    expected_result = [
        {"=A": 2},
        {"*ag": 1, "-a": 1},
        {"-gg": 2},
        {"=T": 1, "*ag": 1},
    ]
    assert result == expected_result


def test_call_percentage():
    counts = [
        {"=A": 2},
        {"*ag": 1, "-a": 1},
        {"-gg": 2},
        {"=T": 1, "*ag": 1},
    ]
    result = score_handler.call_percent(counts)
    expected_result = [
        {"=A": 100},
        {"*ag": 50, "-a": 50},
        {"-gg": 100},
        {"=T": 50, "*ag": 50},
    ]
    assert result == expected_result


def test_subtract_percentage():
    percent_sample = [{"A": 40, "T": 60}, {"C": 40, "G": 60}, {"A": 30, "T": 70}]
    percent_control = [{"A": 30, "T": 50}, {"C": 30, "G": 70}, {"A": 20, "T": 80}]
    knockin_loci = {1}
    result = score_handler.subtract_percentage(percent_sample, percent_control, knockin_loci)
    expected_result = [{"A": 10, "T": 10}, {"C": 40, "G": 60}, {"A": 10}]
    assert result == expected_result


@pytest.mark.parametrize(
    "count_sample, count_control, without_control, homopolymer, expected",
    [
        ({"@,@,@": 443, "@,-A,@": 46}, {"@,@,@": 945, "@,-A,@": 55}, False, False, set()),  # Explained by chance
        ({"@,@,@": 440, "@,-A,@": 5, "@,-A,-C": 44}, {"@,@,@": 995, "@,-A,@": 5}, False, False, {"-A"}),
        ({"@,@,@": 427, "@,-A,@": 39}, {"@,@,@": 963, "@,-A,@": 5}, True, False, set()),  # Errors around a junction
        ({"@,@,@": 11, "@,-A,@": 79, "@,-A,-C": 10}, {"@,@,@": 100}, True, False, set()),  # Shared by all the reads
        ({"@,@,@": 70, "@,-A,@": 18, "@,-A,-C": 12}, {"@,@,@": 100}, True, False, {"-A"}),
        ({"@,@,@": 146, "@,+I=G,@": 332}, {"@,@,@": 968}, True, True, set()),
        ({"@,@,@": 146, "@,*GT,@": 332}, {"@,@,@": 968}, True, True, {"*GT"}),
    ],
)
def test_extract_reliable_mutations(count_sample, count_control, without_control, homopolymer, expected):
    counts_sample = [{"@,@,@": sum(count_sample.values())}, count_sample]
    counts_control = [{"@,@,@": sum(count_control.values())}, count_control]
    loci_without_control = {1} if without_control else set()
    homopolymer_loci = {1} if homopolymer else set()
    # The number of the candidate loci is considered in the test for chance
    mutation_loci = [{"-"}, {"*", "+", "-"}] + [{"-"}] * 48
    counts_sample += [counts_sample[0]] * 48
    counts_control += [counts_control[0]] * 48
    result = score_handler.extract_reliable_mutations(
        counts_sample, counts_control, mutation_loci, loci_without_control, homopolymer_loci
    )
    assert result[1] == expected
    assert not any(result[:1] + result[2:])


def test_select_reliable_mutations():
    percents = [{"@,@,@": 60, "@,-A,@": 30, "-C,-A,@": 5, "@,*AC,@": 5}, {"@,@,@": 97}]
    assert score_handler.select_reliable_mutations(percents, [{"-A"}, set()]) == [{"@,-A,@": 30, "-C,-A,@": 5}, {}]


def test_discard_common_error():
    percent_subtracted = [{"A": 0.4, "T": 99.6}, {"C": 0.5, "G": 99.5}, {"A": 0.6, "T": 99.4}]
    result = score_handler.discard_common_error(percent_subtracted, threshold=0.5)
    expected_result = [{"T": 99.6}, {"G": 99.5}, {"A": 0.6, "T": 99.4}]
    assert result == expected_result


def test_discard_substitution_errors():
    percent = [{"@,*GA,@": 20, "@,*GT,@": 1, "@,-G,@": 1}, {"@,*GT,@": 1}, {"@,*GT,@": 1}]
    errors = {0: {"*GT"}, 1: {"*GT"}}
    result = score_handler.discard_substitution_errors(percent, errors, knockin_loci={1})
    assert result == [{"@,*GA,@": 20, "@,-G,@": 1}, {"@,*GT,@": 1}, {"@,*GT,@": 1}]


def test_discard_matches_and_ns():
    percent_discarded = [
        {"=A,=A,=A": 10, "=A,+I,=A": 20},
        {"=C,=C,=C": 15, "=C,+I,=C": 25},
        {"=A,=N,=A": 10, "=A,+I,=A": 10},
        {"=A,=A,=A": 10, "=A,=N,=A": 40},
        {},
        {"@,@,@": 97, "@,*AC,@": 3},
    ]
    result = score_handler.discard_matches_and_ns(percent_discarded)
    expected_result = [{"=A,+I,=A": 20}, {"=C,+I,=C": 25}, {"=A,+I,=A": 10}, {}, {}, {"@,*AC,@": 3}]
    assert result == expected_result


def test_make_score_ignores_matches_at_knockin_loci(tmp_path):
    """Reads without mutations must not have high scores at knock-in loci, which hide true mutations."""

    def write(name: str, reads: list[str]) -> str:
        path = tmp_path / name
        path.write_text("".join(json.dumps({"MIDSV": read}) + "\n" for read in reads))
        return path

    path_sample = write("sample.jsonl", ["=A,=C,=G,=T,=A"] * 60 + ["=A,=C,=G,*TG,=A"] * 40)
    path_control = write("control.jsonl", ["=A,-C,=G,=T,=A"] * 100)
    mutation_loci = [set(), {"*", "+", "-"}, set(), {"*"}, set()]
    score = score_handler.make_score(path_sample, path_control, mutation_loci, {1}, {})
    assert score == [{}, {}, {}, {"@,*TG,@": 40}, {}]


def write_midsv(path, reads: list[str]):
    path.write_text("".join(json.dumps({"MIDSV": read}) + "\n" for read in reads))
    return path


def test_reads_that_do_not_reach_the_locus_do_not_hide_mutations(tmp_path):
    reads = ["=A,=C,=G"] * 80 + ["=A,*CG,=G"] * 20
    path_control = write_midsv(tmp_path / "control.jsonl", ["=A,=C,=G"] * 100)
    mutation_loci = [set(), {"*"}, set()]
    for num_unread in (0, 900):
        path_sample = write_midsv(tmp_path / f"{num_unread}.jsonl", reads + ["=N,=N,=G"] * num_unread)
        score = score_handler.make_score(path_sample, path_control, mutation_loci, set(), {})
        assert score == [{}, {"@,*CG,@": 20}, {}]


def test_a_few_reads_do_not_make_a_mutation_reliable_at_knockin_loci(tmp_path):
    path_sample = write_midsv(tmp_path / "sample.jsonl", ["=A,=C,=G"] * 6 + ["=A,*CG,=G"] * 4 + ["=N,=N,=G"] * 90)
    path_control = write_midsv(tmp_path / "control.jsonl", ["=A,-C,=G"] * 100)
    assert score_handler.make_score(path_sample, path_control, [set(), {"*"}, set()], {1}, {}) == [{}, {}, {}]


def test_discarded_mutations_do_not_divide_reads_as_neighbors(tmp_path):
    """A 10% mutation at knock-in loci is discarded, so that reads with it are scored as those without it."""
    reads = ["=T,=A,=C,=G"] * 60 + ["=T,*AG,=C,=G"] * 30 + ["=T,*AG,-C,=G"] * 10
    path_sample = write_midsv(tmp_path / "sample.jsonl", reads)
    path_control = write_midsv(tmp_path / "control.jsonl", ["=T,-A,-C,=G"] * 100)
    mutation_loci = [set(), {"*", "+", "-"}, {"*", "+", "-"}, set()]
    score = score_handler.make_score(path_sample, path_control, mutation_loci, {1, 2}, {})
    assert score == [{}, {"@,*AG,@": 40}, {}, {}]
    annotated = list(score_handler.annotate_score(path_sample, score, mutation_loci))
    assert annotated == [[0, 0, 0, 0]] * 60 + [[0, 40, 0, 0]] * 40


###############################################################################
# Handling insertions
###############################################################################


def test_errors_identical_to_a_part_of_a_true_mutation_are_discarded():
    # A 1-base deletion is as frequent as in the control, whereas a longer deletion at the same locus is a mutation
    counts_sample = [{"@,-A,-C": 50, "@,-A,@": 13, "@,-A,-G": 6, "@,@,@": 931}]
    counts_control = [{"@,-A,@": 8, "@,@,@": 992}]
    percents = [{"@,-A,-C": 5.0, "@,-A,@": 1.3, "@,-A,-G": 0.6}]

    discarded = score_handler.discard_errors_at_mutated_loci(percents, counts_sample, counts_control, [{"-"}], set())
    assert discarded == [{"@,-A,-C": 5.0, "@,-A,-G": 0.6}]

    # Errors cannot be estimated from the control at the locus
    discarded = score_handler.discard_errors_at_mutated_loci(percents, counts_sample, counts_control, [{"-"}], {0})
    assert discarded == percents


def test_group_consecutive_insertions():
    mutation_loci = [set(), set("+"), set("*"), set("+"), set("+"), set("+"), set(), set("+")]
    result = score_handler.group_consecutive_insertions(mutation_loci)
    assert result == [(1,), (3, 4, 5), (7,)]


def test_find_max_insertion_score_in_group():
    percent_discarded = [
        {"=A,=A,=A": 10, "=A,+I,=A": 20},
        {"=C,=C,=C": 15, "=C,+I,=C": 25},
        {"=A,=A,=A": 10, "=A,+I,=A": 10},
        {"=A,=A,=A": 10, "=A,+I,=A": 40},
    ]
    index_group = (2, 3)
    result = score_handler.find_max_insertion_score_in_group(percent_discarded, index_group)
    expected_result = 40
    assert result == expected_result


def test_update_insertion_scores_in_group_to_max():
    percent_discarded = [
        {"=A,=A,=A": 10, "=A,+I,=A": 20},
        {"=C,=C,=C": 15, "=C,+I,=C": 25},
        {"=A,=A,=A": 10, "=A,+I,=A": 10},
        {"=A,=A,=A": 10, "=A,+I,=A": 40},
    ]
    index_group = (2, 3)
    max_score = 40
    result = score_handler.update_insertion_scores_in_group_to_max(percent_discarded, index_group, max_score)
    expected_result = [
        {"=A,=A,=A": 10, "=A,+I,=A": 20},
        {"=C,=C,=C": 15, "=C,+I,=C": 25},
        {"=A,=A,=A": 10, "=A,+I,=A": 40},
        {"=A,=A,=A": 10, "=A,+I,=A": 40},
    ]
    assert result == expected_result


def test_update_insertion_score():
    percent_discarded = [
        {"=A,=A,=A": 10, "=A,+I,=A": 20},
        {"=C,=C,=C": 15, "=C,+I,=C": 25},
        {"=A,=A,=A": 10, "=A,+I,=A": 10},
        {"=A,=A,=A": 10, "=A,+I,=A": 40},
    ]
    mutation_loci = [set("+"), set(), set("+"), set("+")]
    result = score_handler.update_insertion_score(percent_discarded, mutation_loci)
    expected_result = [
        {"=A,=A,=A": 10, "=A,+I,=A": 20},
        {"=C,=C,=C": 15, "=C,+I,=C": 25},
        {"=A,=A,=A": 10, "=A,+I,=A": 40},
        {"=A,=A,=A": 10, "=A,+I,=A": 40},
    ]
    assert result == expected_result


###############################################################################
# annotate_score
###############################################################################
