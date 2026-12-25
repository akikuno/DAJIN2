from DAJIN2.core.classification.allele_merger import merge_minor_alleles, split_undetermined_reads


def test_merge_minor_alleles_keeps_the_last_allele():
    """Fewer reads than the threshold must not remove every allele."""
    scores = []
    for i in range(4):
        scores.append({"QNAME": f"read{i}", "SCORE": 0 if i < 3 else -1, "ALLELE": "a"})
        scores.append({"QNAME": f"read{i}", "SCORE": 0 if i == 3 else -1, "ALLELE": "b"})

    result = merge_minor_alleles(scores, threshold=5)

    assert [(score["QNAME"], score["ALLELE"]) for score in result] == [(f"read{i}", "a") for i in range(4)]


def test_merge_minor_alleles_reassigns_reads_to_the_next_best_allele():
    """Two similar minor alleles become a single major allele when one of them is removed."""
    scores = []
    for i in range(6):
        best, second = ("a", "b") if i < 2 else ("b", "a")
        scores += [
            {"QNAME": f"read{i}", "SCORE": 0, "ALLELE": best},
            {"QNAME": f"read{i}", "SCORE": -1, "ALLELE": second},
        ]
        scores += [{"QNAME": f"control{i}", "SCORE": 0, "ALLELE": "control"}]

    result = merge_minor_alleles(scores, threshold=5)

    assert {score["ALLELE"] for score in result} == {"b", "control"}
    assert len({score["QNAME"] for score in result}) == 12


def test_merge_minor_alleles_does_not_relabel_midsv_of_another_allele():
    """The MIDSV of an allele must not be relabeled as another allele, because their lengths differ."""
    scores = [{"QNAME": f"major{i}", "MIDSV": "=A,=C", "SCORE": 2, "ALLELE": "major"} for i in range(5)]
    scores.append({"QNAME": "only_minor", "MIDSV": "=A", "SCORE": 1, "ALLELE": "minor"})

    result = merge_minor_alleles(scores, threshold=5)

    assert all(record["MIDSV"] == "=A,=C" for record in result if record["ALLELE"] == "major")


def test_merge_minor_alleles_keeps_reads_from_minor_alleles():
    scores = [
        {"QNAME": "read3", "MIDSV": "=A", "SCORE": 0, "ALLELE": "minor"},
        {"QNAME": "read1", "MIDSV": "=A", "SCORE": 0, "ALLELE": "major"},
        {"QNAME": "read2", "MIDSV": "=A", "SCORE": 0, "ALLELE": "major"},
        {"QNAME": "read3", "MIDSV": "=A", "SCORE": -1, "ALLELE": "major"},
        {"QNAME": "read1", "MIDSV": "=A", "SCORE": -1, "ALLELE": "minor"},
        {"QNAME": "read2", "MIDSV": "=A", "SCORE": -1, "ALLELE": "minor"},
    ]

    result = merge_minor_alleles(scores, threshold=2)
    read3_scores = [score for score in result if score["QNAME"] == "read3"]

    assert read3_scores == [{"QNAME": "read3", "MIDSV": "=A", "SCORE": -1, "ALLELE": "major"}]
    assert scores[0]["ALLELE"] == "minor"
    assert scores[0]["SCORE"] == 0


def test_merge_minor_alleles_does_not_confuse_partially_matching_names():
    def score(qname, control, flox, deletion):
        scores = {"control": control, "control_flox": flox, "deletion": deletion}
        return [{"QNAME": qname, "SCORE": value, "ALLELE": allele} for allele, value in scores.items()]

    scores = []
    for i in range(6):
        scores += score(f"control{i}", 10, 5, 0) + score(f"deletion{i}", 0, 0, 10)
    scores += score("deletion6", 0, 0, 10) + score("minor", 9, 10, 0)

    result = [s for s in merge_minor_alleles(scores, threshold=5) if s["QNAME"] == "minor"]

    assert max(result, key=lambda s: s["SCORE"]) == {"QNAME": "minor", "SCORE": 9, "ALLELE": "control"}


def _scores(qname: str, **scores: int) -> list[dict]:
    return [{"QNAME": qname, "SCORE": score, "ALLELE": allele} for allele, score in scores.items()]


def _count_reads(scores: list[dict]) -> tuple[dict[str, int], int]:
    determined, undetermined = split_undetermined_reads(merge_minor_alleles(scores, threshold=5))
    best = {}
    for score in determined:
        if score["QNAME"] not in best or best[score["QNAME"]]["SCORE"] < score["SCORE"]:
            best[score["QNAME"]] = score
    alleles = [score["ALLELE"] for score in best.values()]
    return {allele: alleles.count(allele) for allele in sorted(set(alleles))}, sum(undetermined.values())


def test_undetermined_reads_do_not_depend_on_the_order_of_alleles():
    reads = [("a", {"a": 10, "b": 9})] * 6 + [("b", {"a": 9, "b": 10})] * 6 + [("tie", {"a": 9, "b": 9})] * 4
    for order in ("ab", "ba"):
        scores = [s for i, (name, r) in enumerate(reads) for s in _scores(f"{name}{i}", **{a: r[a] for a in order})]
        assert _count_reads(scores) == ({"a": 6, "b": 6}, 4)


def test_ties_with_an_allele_without_its_own_reads_are_assigned_to_the_other():
    reads = [{"a": 10, "b": 9}] * 6 + [{"a": 9, "b": 9}] * 20
    for order in ("ab", "ba"):
        scores = [s for i, r in enumerate(reads) for s in _scores(f"read{i}", **{a: r[a] for a in order})]
        assert _count_reads(scores) == ({"a": 26}, 0)


def test_control_is_kept_when_all_reads_are_ties():
    for order in (("control", "target"), ("target", "control")):
        scores = [s for i in range(10) for s in _scores(f"read{i}", **dict.fromkeys(order, 9))]
        assert _count_reads(scores) == ({"control": 10}, 0)


def test_reads_are_not_lost_when_all_of_them_are_ties():
    for order in ("ab", "ba"):
        scores = [s for i in range(10) for s in _scores(f"read{i}", **dict.fromkeys(order, 9))]
        assert _count_reads(scores) == ({"a": 10}, 0)


def test_undetermined_reads_are_counted_for_each_combination_of_alleles():
    best_alleles = [["a"], ["b", "a"], ["a", "b"], ["c", "b"], ["a", "b", "c"]]
    scores = [
        {"QNAME": f"read{i}", "ALLELE": allele, "SCORE": 10}
        for i, alleles in enumerate(best_alleles)
        for allele in alleles
    ]
    determined, undetermined = split_undetermined_reads(scores)
    assert [score["QNAME"] for score in determined] == ["read0"]
    assert undetermined == {("a", "b"): 2, ("b", "c"): 1, ("a", "b", "c"): 1}


def test_similar_alleles_without_their_own_reads_do_not_depend_on_the_order():
    """Reads equally similar to two designed alleles are assigned to the control in any order of the alleles."""
    for order in (("control", "a", "b"), ("control", "b", "a"), ("a", "b", "control")):
        reads = [{"control": 8, "a": 9, "b": 9}] * 20
        scores = [s for i, r in enumerate(reads) for s in _scores(f"read{i}", **{a: r[a] for a in order})]
        assert _count_reads(scores) == ({"control": 20}, 0)
