from DAJIN2.core.classification.allele_merger import merge_minor_alleles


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
