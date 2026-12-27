from DAJIN2.core.clustering.projected_patterns import projected_labels


def reads(tag, n):
    return [{"STRAND": "+-"[i % 2], "MIDSV": tag} for i in range(n)]


SCORES = [{"@,*AC,@": 60}, {}, {"@,*GT,@": 80}]
RATES = {"*AC": 0.003, "*GT": 0.003, "*CA": 0.003, "*TG": 0.003}


def test_repeated_substitutions_and_offsite_noise():
    major = reads("*AC,=T,*GT", 1000)
    minor = reads("=A,=T,*GT", 50) + reads("=A,*TA,*GT", 50)
    third = reads("*AC,=T,=G", 20)
    sample = major + minor + third
    labels = projected_labels(sample, SCORES, "ATG", RATES)
    assert labels == [0] * 1000 + [1] * 100 + [2] * 20
    assert projected_labels(sample[::-1], SCORES, "ATG", RATES) == labels[::-1]


def test_error_cloud_does_not_seed_new_clusters():
    sample = reads("*AC,=T,*GT", 10000) + reads("=A,=T,*GT", 30) + reads("*AC,=T,=G", 30)
    assert projected_labels(sample, SCORES, "ATG", RATES) is None


def test_insufficient_and_ambiguous_evidence():
    sample = reads("*AC,=T,*GT", 100) + reads("=A,=T,*GT", 100)
    assert projected_labels(sample, SCORES, "ATG", {}) is None
    assert projected_labels(sample, [{"@,+I=A,@": 50}, {}, SCORES[-1]], "ATG", RATES) is None
    assert projected_labels(sample + reads("N,=T,N", 100), SCORES, "ATG", RATES) is None
