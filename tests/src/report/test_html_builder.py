from __future__ import annotations

import pytest

from src.DAJIN2.core.report import html_builder


@pytest.mark.parametrize(
    "midsv_sv_allele, expected",
    [
        (["=A", "=c", "=g", "=A"], [(1, 2)]),
        (["=A", "=c", "=g", "=A", "=c", "=A"], [(1, 2), (4, 4)]),
        (["=A", "=T", "=G", "=C"], []),  # No lowercase
        (["=c", "=g", "=a", "=T"], [(0, 2)]),  # Uppercase after all lowercase
        (["=A", "=c", "=G", "=T", "=c", "=g"], [(1, 1), (4, 5)]),  # Multiple ranges
        ([], []),  # Empty list
        (["=c"], [(0, 0)]),  # Single lowercase
        (["=A"], []),  # Single uppercase
        (["=A", "+G|+G|=c", "=g", "=A"], [(1, 2)]),  # Insertion before the inversion
    ],
)
def test_get_inversion_range(midsv_sv_allele, expected):
    assert html_builder.get_inversion_range(midsv_sv_allele) == expected


@pytest.mark.parametrize(
    "highlight_sv_allele, expected",
    [
        (
            ["<span>=A</span>", "<span>-C", "=C", "</span>"],
            ["<span>", "=A", "</span>", "<span>", "-C", "=C", "</span>"],
        ),
        (["=A", "<b>B</b>", "C"], ["=A", "<b>", "B", "</b>", "C"]),
        (["<div><span>A</span></div>"], ["<div>", "<span>", "A", "</span>", "</div>"]),
        (["=A", "=T"], ["=A", "=T"]),  # Keep as-is when no tags
        (["<p>Hello <b>World</b>!</p>"], ["<p>", "Hello ", "<b>", "World", "</b>", "!", "</p>"]),
        ([], []),  # Empty list
        (["<span>"], ["<span>"]),  # Start tag only
        (["</span>"], ["</span>"]),  # End tag only
    ],
)
def test_split_html_tags(highlight_sv_allele, expected):
    assert html_builder.split_html_tags(highlight_sv_allele) == expected


###############################################################################
# append_sv_allele
###############################################################################


@pytest.mark.parametrize(
    "midsv_sv_allele, midsv_consensus, expected",
    [
        (["=A", "=c", "=g", "=A"], ["=A", "=C", "=G", "=A"], ["=A", "<span class='Inv'>=C", "=G</span>", "=A"]),
        (
            ["=A", "=c", "=g", "=A", "=c", "=A"],
            ["=A", "=C", "=G", "=A", "-C", "=A"],
            ["=A", "<span class='Inv'>=C", "=G</span>", "=A", "<span class='Inv'>-C</span>", "=A"],
        ),
    ],
)
def test_append_inversion_allele(midsv_sv_allele, midsv_consensus, expected):
    assert html_builder.append_inversion_allele(midsv_sv_allele, midsv_consensus) == expected


###############################################################################
# embed_mutations_to_html
###############################################################################


@pytest.mark.parametrize(
    "highlight_sv_allele, expected",
    [
        # Insertion
        (["=A", "+C|+C|=A", "=A"], ["<p class='p_seq'>", "A", "<span class='Ins'>CC</span>A", "A", "</p>"]),
        # Substitution
        (
            ["=A", "*CG", "=A", "*CG", "*CT", "=A"],
            ["<p class='p_seq'>", "A", "<span class='Sub'>G</span>", "A", "<span class='Sub'>GT</span>", "A", "</p>"],
        ),
        # Deletion
        (["=A", "-G", "-T", "=A"], ["<p class='p_seq'>", "A", "<span class='Del'>GT</span>", "A", "</p>"]),
        # Inversion
        (
            ["=A", "<span class='Inv'>", "=c", "=g", "</span>", "=A", "<span class='Inv'>", "=c", "</span>", "=A"],
            [
                "<p class='p_seq'>",
                "A",
                "<span class='Inv'>",
                "CG",
                "</span>",
                "A",
                "<span class='Inv'>",
                "C",
                "</span>",
                "A",
                "</p>",
            ],
        ),
        # Inversion with deletion
        (
            ["=A", "<span class='Inv'>", "=c", "-g", "</span>", "=A"],
            ["<p class='p_seq'>", "A", "<span class='Inv'>", "C<span class='Del'>G</span>", "</span>", "A", "</p>"],
        ),
        # Inversion with insertion
        (
            ["=A", "<span class='Inv'>", "=c", "+g|+g|=c", "</span>", "=A"],
            ["<p class='p_seq'>", "A", "<span class='Inv'>", "C<span class='Ins'>GG</span>C", "</span>", "A", "</p>"],
        ),
        # Inversion with substitution
        (
            ["=A", "<span class='Inv'>", "=c", "*gc", "</span>", "=A"],
            ["<p class='p_seq'>", "A", "<span class='Inv'>", "C<span class='Sub'>C</span>", "</span>", "A", "</p>"],
        ),
        # Insertion followed by deletion
        (
            ["=A", "+C|+C|-G", "-T", "=A"],
            [
                "<p class='p_seq'>",
                "A",
                "<span class='Ins'>CC</span><span class='Del'>G</span>",
                "<span class='Del'>T</span>",
                "A",
                "</p>",
            ],
        ),
        # Insertion followed by substitution
        (
            ["=A", "+C|+C|*GT", "=A"],
            ["<p class='p_seq'>", "A", "<span class='Ins'>CC</span><span class='Sub'>T</span>", "A", "</p>"],
        ),
        # Inversion with insertion followed by deletion
        (
            ["=A", "<span class='Inv'>", "=c", "+g|+g|-c", "</span>", "=A"],
            [
                "<p class='p_seq'>",
                "A",
                "<span class='Inv'>",
                "C<span class='Ins'>GG</span><span class='Del'>C</span>",
                "</span>",
                "A",
                "</p>",
            ],
        ),
        # No mutation, just sequence
        (["=A", "=T", "=G", "=C"], ["<p class='p_seq'>", "A", "T", "G", "C", "</p>"]),
        # Empty list
        ([], ["<p class='p_seq'>", "</p>"]),
        # Combination of insertion, deletion, and substitution
        (
            ["=A", "+C|+G|=A", "-T", "*CG", "=A"],
            [
                "<p class='p_seq'>",
                "A",
                "<span class='Ins'>CG</span>A",
                "<span class='Del'>T</span>",
                "<span class='Sub'>G</span>",
                "A",
                "</p>",
            ],
        ),
    ],
)
def test_embed_mutations_to_html(highlight_sv_allele, expected):
    assert html_builder.embed_mutations_to_html(highlight_sv_allele) == expected


###############################################################################
# Inserted sequences
###############################################################################

LOXP = "ATAACTTCGTATAATGTATGCTATACGAAGTTAT"
LEFT, RIGHT = "GCTAGGCATCCAGTACCGTA", "CCGTTAGCAAGTCGGATCTG"


def _get_sequence_in_html(output: str) -> str:
    return output.split("<p class='p_seq'>")[1].split("</p>")[0]


def test_inserted_sequences_of_designed_alleles_are_underlined():
    allele = LEFT + LOXP + RIGHT
    tags = ["=" + base for base in allele]
    tags[25] = "*TG"
    output = html_builder.to_html(["=" + base for base in allele], tags, "flox", False, "", LEFT + RIGHT)
    expected = f"{LEFT}<span class='InsRegion'>{LOXP[:5]}<span class='Sub'>G</span>{LOXP[6:]}</span>{RIGHT}"
    assert _get_sequence_in_html(output) == expected


def test_short_insertions_and_substitutions_of_designed_alleles_are_not_underlined():
    allele = LEFT[:5] + "T" + LEFT[6:] + "GAT" + RIGHT
    tags = ["=" + base for base in allele]
    assert _get_sequence_in_html(html_builder.to_html(tags, tags, "target", False, "", LEFT + RIGHT)) == allele


@pytest.mark.parametrize(
    "inserted, expected",
    [
        (LOXP, LOXP),
        (LOXP[:5] + "G" + LOXP[6:], f"{LOXP[:5]}<span class='Sub'>G</span>{LOXP[6:]}"),
        (LOXP[:8] + LOXP[9:], f"{LOXP[:8]}<span class='Del'>{LOXP[8]}</span>{LOXP[9:]}"),
        (LOXP + "GG", f"{LOXP}<span class='Ins'>GG</span>"),
    ],
)
def test_mutations_in_predicted_insertions_are_shown(inserted, expected):
    def to_tags(sequence: str) -> list[str]:
        tags = ["=" + base for base in LEFT + RIGHT]
        tags[len(LEFT)] = "|".join([*(f"+{base}" for base in sequence), "=" + RIGHT[0]])
        return tags

    output = html_builder.to_html(to_tags(LOXP), to_tags(inserted), "insertion01_DAJIN2predicted", True, "", "")
    assert _get_sequence_in_html(output) == f"{LEFT}<span class='InsRegion'>{expected}</span>{RIGHT}"
