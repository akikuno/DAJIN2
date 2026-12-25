"""The allele sequence must be restored by applying the VCF records to the chromosome."""

from __future__ import annotations

import random

import pytest

from DAJIN2.core.report import vcf_exporter
from DAJIN2.utils.allele_handler import to_allele_key
from DAJIN2.utils.dna_handler import revcomp

REGION_START = 500  # 0-based


def _random_sequence(rng: random.Random, length: int) -> str:
    return "".join(rng.choices("ACGT", k=length))


def _apply_vcf(chromosome: str, records: list[dict[str, str]]) -> str:
    """Apply the records to the chromosome. Bases inserted at a breakpoint of an inversion are outside the inversion."""
    edits, inversions = [], {}
    for record in records:
        start, reference, alternate, info = int(record["POS"]) - 1, record["REF"], record["ALT"], record["INFO"]
        assert chromosome[start : start + len(reference)] == reference
        kind = info.get("TYPE") or info["SVTYPE"]
        sequence = info.get("SEQ", "")
        if alternate.startswith("<"):
            start += 1
            end = int(info["END"])
            assert end - start == (0 if alternate == "<INS>" else len(sequence))
        elif kind == "INS":
            start += alternate == reference + sequence
            end = start
        else:
            assert "END" not in info or int(info["END"]) == start + len(reference)
            end = start + (len(sequence) or len(reference))
            assert kind != "DEL" or alternate == reference[len(sequence) :]
        if kind == "INV":
            assert alternate == "<INV>" or alternate == revcomp(sequence) + reference[len(sequence) :]
            inversions[start] = end
        else:
            edits.append((start, end, {"INS": sequence, "DEL": ""}.get(kind, alternate)))

    def build(start: int, end: int, is_inside: bool) -> str:
        sequence = ""
        position = start
        while position <= end:
            is_edge = is_inside and position in (start, end)
            sequence += "".join(alt for s, e, alt in edits if s == e == position and not is_edge)
            if position == end:
                break
            replacements = [(e, alt) for s, e, alt in edits if s == position < e]
            if not is_inside and position in inversions:
                sequence += revcomp(build(position, inversions[position], True))
                position = inversions[position]
            elif replacements:
                assert len(replacements) == 1
                sequence += replacements[0][1]
                position = replacements[0][0]
            else:
                sequence += chromosome[position]
                position += 1
        return sequence

    return build(0, len(chromosome), False)


def _apply_explicit_alleles(chromosome: str, records: list[dict[str, str]]) -> str:
    """Apply only POS, REF, ALT, and END. Records that overlap are not allowed, as in `bcftools consensus`."""
    sequence, position = "", 0
    for record in records:
        start, reference, alternate = int(record["POS"]) - 1, record["REF"], record["ALT"]
        end = start + len(reference)
        if alternate == "<DEL>":
            alternate, end = reference, int(record["INFO"]["END"])
        assert set(alternate) <= set("ACGT")
        assert start >= position
        assert chromosome[start : start + len(reference)] == reference
        sequence += chromosome[position:start] + alternate
        position = end
    return sequence + chromosome[position:]


def _export(
    tmp_path, control: str, midsv_tags: list[str], strand: str, allele_name: str = "knockin"
) -> list[dict[str, str]]:
    path_fasta = tmp_path / "sample" / "fasta" / f"{to_allele_key('control')}.fasta"
    path_fasta.parent.mkdir(parents=True)
    path_fasta.write_text(f">control\n{control}\n")
    coordinates = {"chrom": "chr1", "start": REGION_START, "end": REGION_START + len(control), "strand": strand}
    vcf_exporter.export_to_vcf(tmp_path, "sample", coordinates, {f"allele01|{allele_name}|intact|100%": midsv_tags})
    path_vcf = next((tmp_path / "report" / "VCF" / "sample").glob("*.vcf"))
    lines = path_vcf.read_text().splitlines()
    columns = next(line for line in lines if line.startswith("#CHROM"))[1:].split("\t")
    records = [dict(zip(columns, line.split("\t"))) for line in lines if not line.startswith("#")]
    for record in records:
        record["INFO"] = dict(field.split("=", 1) for field in record["INFO"].split(";"))
    assert len({record["ID"] for record in records}) == len(records)
    return records


def _make_allele(control: str, kind: str, start: int, rng: random.Random) -> str:
    if kind == "insertion":
        return control[:start] + _random_sequence(rng, 1500) + control[start:]
    if kind == "short_insertion":
        return control[:start] + _random_sequence(rng, 12) + control[start:]
    if kind == "duplication":
        return control[: start + 900] + control[start:]
    if kind == "deletion":
        return control[:start] + control[start + 1500 :]
    if kind == "inversion":
        return control[:start] + revcomp(control[start : start + 1000]) + control[start + 1000 :]
    if kind == "replacement":
        return control[:start] + _random_sequence(rng, 700) + control[start + 300 :]
    raise ValueError(kind)


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("start", [0, 20, 40, 1200])
@pytest.mark.parametrize(
    "kind", ["insertion", "short_insertion", "duplication", "deletion", "inversion", "replacement"]
)
def test_allele_is_restored_from_vcf(tmp_path, kind, start, strand):
    rng = random.Random(f"{kind}{start}")
    control = _random_sequence(rng, 3000)
    allele = _make_allele(control, kind, start, rng)
    if kind != "inversion":
        # Add small mutations apart from the structural variant
        allele = allele[:-100] + "ACG" + allele[-100:-50] + allele[-45:]

    records = _export(tmp_path, control, [f"={base}" for base in allele], strand)

    left, right = _random_sequence(rng, REGION_START), _random_sequence(rng, 300)
    orient = revcomp if strand == "-" else str
    assert _apply_vcf(left + orient(control) + right, records) == left + orient(allele) + right


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize(
    "midsv_tags, allele",
    [
        ("-A,-C,*GT,=T,=A,=C", "TTAC"),
        ("=A,=C,=G,*TA,-A,-C", "ACGA"),
        ("+T|+T|*AG,=C,=G,=T,=A,=C", "TTGCGTAC"),
        ("=A,+G|*CT,=G,=T,=A,=C", "AGTGTAC"),
        ("=A,=C,+T|+T|-G,-T,*AG,=C", "ACTTGC"),
        ("*AT,+A|=C,=G,=T,=A,=C", "TACGTAC"),
        ("=A,=C,=G,=T,=A,+C|*CA", "ACGTACA"),
        ("=A,+g|=a,=c,=g,=A,=C", "AGACGAC"),
        ("=A,=C,=G,+a|=g,=t,=a", "ACGAGTA"),
        ("+a|=a,=c,=g,=T,=A,=C", "AACGTAC"),
        ("=a,*cg,=g,=T,=A,=C", "AGGTAC"),
        ("=g,=t,+A|*GC,=T,=A,=C", "GTACTAC"),
        ("=g,=t,+A|=G,=T,=A,=C", "GTAGTAC"),
        ("=g,=t,-G,=T,=A,=C", "GTTAC"),
        ("=A,=C,=G,-T,=g,=t", "ACGGT"),
        ("-A,=C,-a,=c,=A,=C", "CCAC"),
    ],
)
def test_adjacent_mutations_are_restored_from_vcf(tmp_path, midsv_tags, allele, strand):
    control = "ACGTAC"
    orient = revcomp if strand == "-" else str
    left, right = "G" * REGION_START, "T" * 10

    records = _export(tmp_path, control, midsv_tags.split(","), strand, allele_name="deletion01")

    assert _apply_vcf(left + orient(control) + right, records) == left + orient(allele) + right


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize(
    "midsv_tags, allele",
    [
        ("=A,+G|*CT,=G,=T", "AGTGT"),
        ("=A,*CT,+G|=G,=T", "ATGGT"),
        ("=A,*CT,-G,=T", "ATT"),
        ("+T|=A,+G|=C,=G,=T", "TAGCGT"),
        ("-A,=C,+T|=G,=T", "CTGT"),
        ("-A,=C,-G,=T", "CT"),
        ("-A,=C,*GT,=T", "CTT"),
        ("=A,=C,=G,=T,+A|", "ACGTA"),
        ("+A|" * 51 + "*AG,=C,=G,=T", "A" * 51 + "GCGT"),
        ("=A,+G|*CT," + "+A|" * 51 + "-G,=T", "AGT" + "A" * 51 + "T"),
    ],
)
def test_records_do_not_share_bases(tmp_path, midsv_tags, allele, strand):
    orient = revcomp if strand == "-" else str
    left, right = "G" * REGION_START, "T" * 10

    records = _export(tmp_path, "ACGT", midsv_tags.split(","), strand, allele_name="deletion01")

    assert _apply_explicit_alleles(left + orient("ACGT") + right, records) == left + orient(allele) + right
    assert all("SVLEN" not in record["INFO"] for record in records if not record["ALT"].startswith("<"))


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("side", ["left", "right", "both"])
@pytest.mark.parametrize("length", [49, 50, 51, 100])
def test_substitution_next_to_a_deletion_is_not_ignored(tmp_path, length, side, strand):
    control = "ACC" + "G" * length + "TTA"
    tags = [f"={base}" for base in control]
    tags[3 : 3 + length] = ["-G"] * length
    left_base, right_base = "C", "T"
    if side in ("left", "both"):
        tags[2], left_base = "*CA", "A"
    if side in ("right", "both"):
        tags[3 + length], right_base = "*TC", "C"
    allele = f"AC{left_base}{right_base}TA"
    orient = revcomp if strand == "-" else str
    left, right = "G" * REGION_START, "T" * 10

    records = _export(tmp_path, control, tags, strand, allele_name="deletion01")

    assert _apply_explicit_alleles(left + orient(control) + right, records) == left + orient(allele) + right


def test_large_deletion_remains_symbolic_when_the_preceding_base_is_not_changed(tmp_path):
    control = "ACC" + "G" * 60 + "TTA"
    tags = ["=A", "=C", "=C", *["-G"] * 60, "*TC", "=T", "=A"]
    records = _export(tmp_path, control, tags, "+", allele_name="deletion01")
    assert [(record["ALT"], record["INFO"]["TYPE"]) for record in records] == [("<DEL>", "DEL"), ("C", "SUB")]


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("allele", ["NTCGT", "ACGAN", "NTACGT", "ACGTTN", "NGT", "ACN"])
def test_ref_is_the_base_of_control_next_to_unknown_bases(tmp_path, allele, strand):
    orient = revcomp if strand == "-" else str
    chromosome = "G" * REGION_START + orient("ACGT") + "T" * 10
    records = _export(tmp_path, "ACGT", [f"={base}" for base in allele], strand)
    for record in records:
        assert chromosome[int(record["POS"]) - 1 :].startswith(record["REF"])
    if len(allele) == 5:
        restored = _apply_explicit_alleles(chromosome, records)
        expected = allele.replace("N", "A" if allele.startswith("N") else "T")
        assert restored == "G" * REGION_START + orient(expected) + "T" * 10


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("is_start_unknown", [True, False])
@pytest.mark.parametrize("kind", ["deletion", "long_deletion", "substitution", "insertion", "none"])
def test_mutation_next_to_unknown_bases_at_an_end(tmp_path, kind, is_start_unknown, strand):
    control = _random_sequence(random.Random(kind), 300)
    allele = {
        "deletion": control[:3] + control[8:],
        "long_deletion": control[:3] + control[63:],
        "substitution": control[:3] + {"A": "C"}.get(control[3], "A") + control[4:],
        "insertion": control[:3] + "ACGTTGCAACGT" + control[3:],
        "none": control,
    }[kind]
    consensus = "NNN" + allele[3:]
    if not is_start_unknown:
        control, allele, consensus = control[::-1], allele[::-1], consensus[::-1]
    orient = revcomp if strand == "-" else str
    left, right = "G" * REGION_START, "T" * 10

    records = _export(tmp_path, control, [f"={base}" for base in consensus], strand)

    assert _apply_vcf(left + orient(control) + right, records) == left + orient(allele) + right
    expected = {
        "deletion": ["DEL"],
        "long_deletion": ["DEL"],
        "substitution": ["SUB"],
        "insertion": ["INS"],
        "none": [],
    }
    assert [record["INFO"]["TYPE"] for record in records] == expected[kind]


def test_record_without_changes_is_not_written(tmp_path):
    assert _export(tmp_path, "ACGT", "+A|*AC,-C,=G,=T".split(","), "+", allele_name="deletion01") == []


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("unknown_end", ["start", "end"])
def test_insertion_at_an_end_is_restored_when_the_other_end_is_unknown(tmp_path, unknown_end, strand):
    control = _random_sequence(random.Random(1), 1000)
    if unknown_end == "start":
        consensus, allele = "N" + control[1:] + "A" * 51, control + "A" * 51
    else:
        consensus, allele = "A" * 51 + control[:-1] + "N", "A" * 51 + control

    records = _export(tmp_path, control, [f"={base}" for base in consensus], strand)

    orient = revcomp if strand == "-" else str
    left, right = "G" * REGION_START, "T" * 10
    assert _apply_vcf(left + orient(control) + right, records) == left + orient(allele) + right


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("inserted", ["ACG", "A" * 51])
@pytest.mark.parametrize("kind", ["none", "substitution", "deletion", "last_base"])
def test_insertion_after_the_last_base_is_restored_from_vcf(tmp_path, kind, inserted, strand):
    rng = random.Random(f"{kind}{inserted}")
    control = _random_sequence(rng, 1000)
    allele = {
        "none": control,
        "substitution": control[:400] + {"A": "C"}.get(control[400], "A") + control[401:],
        "deletion": control[:400] + control[700:],
        "last_base": control[:-1] + {"A": "C"}.get(control[-1], "A"),
    }[kind] + inserted

    records = _export(tmp_path, control, [f"={base}" for base in allele], strand)

    left, right = _random_sequence(rng, REGION_START), _random_sequence(rng, 300)
    orient = revcomp if strand == "-" else str
    assert _apply_vcf(left + orient(control) + right, records) == left + orient(allele) + right


@pytest.mark.parametrize("strand, midsv_tags", [("+", "-A,=C,=G,=T"), ("-", "=A,=C,=G,-T"), ("+", "=a,=c,=G,=T")])
def test_end_is_the_last_base_of_explicit_reference(tmp_path, strand, midsv_tags):
    (record,) = _export(tmp_path, "ACGT", midsv_tags.split(","), strand, allele_name="deletion01")
    assert int(record["INFO"]["END"]) == int(record["POS"]) + len(record["REF"]) - 1


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("length", [50, 51])
def test_substitutions_after_a_large_insertion_are_not_ignored(tmp_path, length, strand):
    orient = revcomp if strand == "-" else str
    left, right = "G" * REGION_START, "T" * 10
    midsv_tags = ["*CG", "+A|" * length + "*AC", "+T|*GT", "-T"]

    records = _export(tmp_path, "CAGT", midsv_tags, strand, allele_name="insertion01")

    expected = left + orient("G" + "A" * length + "CTT") + right
    assert _apply_vcf(left + orient("CAGT") + right, records) == expected


def _make_random_tags(rng: random.Random, is_dense: bool = False) -> tuple[str, list[str], str]:
    """Make tags on the control with an optional inversion, whose bases are described on the inversion allele."""
    length = rng.randrange(3, 9) if is_dense else rng.choice([rng.randrange(6, 40), rng.randrange(60, 130)])
    insertion_rate, weights = (0.5, [2, 4, 1]) if is_dense else (0.15, [8, 1, 2])
    long_deletion = range(0)
    if length > 60 and rng.random() < 0.7:
        long_deletion_start = rng.randrange(length - 50)
        long_deletion = range(long_deletion_start, long_deletion_start + rng.choice([50, 51, 55]))
    control = _random_sequence(rng, length)
    start, end = sorted(rng.sample(range(length + 1), 2)) if rng.random() < 0.5 else (0, 0)
    described = control[:start] + revcomp(control[start:end]) + control[end:]
    tags, allele = [], ""
    for i, base in enumerate(described):
        inserted = _random_sequence(rng, rng.choice([1, 2, 60])) if rng.random() < insertion_rate else ""
        operation = "-" if i in long_deletion else rng.choices("=*-", weights=weights)[0]
        inserted = "" if i in long_deletion else inserted
        alternate = rng.choice([x for x in "ACGT" if x != base])
        tag = f"*{base}{alternate}" if operation == "*" else f"{operation}{base}"
        tag = "|".join([*[f"+{x}" for x in inserted], tag])
        tags.append(tag.lower() if start <= i < end else tag)
        allele += inserted + {"=": base, "*": alternate, "-": ""}[operation]
    return control, tags, allele


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("is_dense", [False, True])
@pytest.mark.parametrize("seed", range(100))
def test_random_mutations_are_restored_from_vcf(tmp_path, seed, is_dense, strand):
    control, tags, allele = _make_random_tags(random.Random(seed), is_dense)
    if all(tag.startswith("-") for tag in tags):
        pytest.skip("The whole region is deleted")
    orient = revcomp if strand == "-" else str
    left, right = "G" * REGION_START, "T" * 10

    records = _export(tmp_path, control, tags, strand, allele_name="inversion01")

    assert _apply_vcf(left + orient(control) + right, records) == left + orient(allele) + right
    if not any(record["ALT"] in ("<INS>", "<INV>") for record in records):
        assert _apply_explicit_alleles(left + orient(control) + right, records) == left + orient(allele) + right
