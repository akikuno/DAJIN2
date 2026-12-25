from __future__ import annotations

import html
import re

from rapidfuzz.distance import Levenshtein

from DAJIN2.core.report.reliability_evaluator import extract_mutated_regions
from DAJIN2.utils.midsv_handler import is_inversion_tag

MIN_INSERTED_BASES = 10

###############################################################################
# HTML Builder
###############################################################################

HTML_HEADER = """<!DOCTYPE html>
<html lang="en">

<head>
    <meta charset="utf-8">
    <title>__TITLE__</title>
    <style>
        body {
            width: 95%;
            margin: 0 auto;
            box-sizing: border-box;
            font-family: Consolas, 'Courier New', monospace;
            color: #333;
        }

        h1 {
            padding: 0.1em 0;
            border-top: solid 3px #333;
            border-bottom: solid 3px #333;
        }

        .p_seq {
            color: #585858;
            word-wrap: break-word;
            letter-spacing: 0.15em;
        }

        .p_legend {
            word-wrap: break-word;
        }

        .p_legend span {
            margin: 5px;
        }

        .p_legend br {
            line-height: 2em;
        }

        .Ins {
            font-weight: bold;
            border: 0.1em solid;
            background-color: #ee827c;
        }

        .Del {
            font-weight: bold;
            border: 0.1em solid;
            background-color: #a0d8ef;
        }

        .Sub {
            font-weight: bold;
            border: 0.1em solid;
            background-color: #98d98e;
        }

        .Unknown {
            font-weight: bold;
            border: 0.1em solid;
            background-color: #c0c6c9;
        }

        .Inv {
            font-weight: bold;
            text-decoration: underline;
            text-decoration-color: #7F4DFF;
            text-decoration-thickness: 3px;
            text-underline-offset: auto;
        }

        .InsRegion {
            font-weight: bold;
            text-decoration: underline;
            text-decoration-color: #ee827c;
            text-decoration-thickness: 3px;
            text-underline-offset: auto;
        }
    </style>
</head>

<body>
"""

HTML_LEGEND = """
<p class="p_legend">
    <span class="Ins">Insertion</span>
    <span class="Del">Deletion</span>
    <span class="Sub">Substitution</span>
    <span class="Unknown">Unknown</span>
    <span class="Inv">Inversion</span>
    <span class="InsRegion">Inserted sequence of the allele</span>
</p>
<hr>
"""

HTML_FOOTER = """
</body>
</html>
"""


###############################################################################
# Highlight SV regions
###############################################################################


def get_inversion_range(midsv_sv_allele) -> list[tuple[int, int]]:
    inversion_range = []
    prev_inversion = False
    inversion_start = -1
    for i, tag_sv in enumerate(midsv_sv_allele):
        if is_inversion_tag(tag_sv) and prev_inversion is False:
            inversion_start = i
            prev_inversion = True
        elif not is_inversion_tag(tag_sv) and prev_inversion is True:
            inversion_range.append((inversion_start, i - 1))
            inversion_start = -1
            prev_inversion = False

        # Last tag is inversion
        if i == len(midsv_sv_allele) - 1 and prev_inversion is True:
            inversion_range.append((inversion_start, i))

    return inversion_range


def add_sv_class(cons_midsv_tag, sv_range, class_name: str) -> list[str]:
    sv_range = iter(sv_range)
    highlight_sv_allele = []

    sv_start = -1
    sv_end = -1
    for i, tag_sample in enumerate(cons_midsv_tag):
        if sv_start == -1 or i == sv_end + 1:
            try:
                sv_start, sv_end = next(sv_range)
            except StopIteration:
                pass
        if i == sv_start == sv_end:
            highlight_sv_allele.append(f"<span class='{class_name}'>{tag_sample}</span>")
        elif i == sv_start:
            highlight_sv_allele.append(f"<span class='{class_name}'>{tag_sample}")
        elif i == sv_end:
            highlight_sv_allele.append(f"{tag_sample}</span>")
        else:
            highlight_sv_allele.append(tag_sample)

    return highlight_sv_allele


def append_inversion_allele(midsv_sv_allele, cons_midsv_tag) -> list[str]:
    inversion_range = get_inversion_range(midsv_sv_allele)
    return add_sv_class(cons_midsv_tag, inversion_range, "Inv")


def get_insertion_range(sequence_control: str, sequence_allele: str) -> list[tuple[int, int]]:
    """Return the ranges (start, end) of the allele that the control does not have. The ends are inclusive."""
    return [
        (start, end - 1)
        for start_control, end_control, start, end in extract_mutated_regions(sequence_control, sequence_allele)
        if (end - start) - (end_control - start_control) >= MIN_INSERTED_BASES
    ]


def split_insertion_tag(tag: str) -> tuple[str, str]:
    """Return the inserted sequence and the tag that follows it (e.g. `+A|+C|=G` -> `AC`, `=G`)."""
    *insertions, last_tag = tag.split("|")
    return "".join(insertion[-1] for insertion in insertions), last_tag


def highlight_inserted_sequence(reference: str, sequence: str) -> list[str]:
    """Underline the inserted sequence, and describe its differences from that of the allele as MIDSV tags."""
    tags = []
    for x in Levenshtein.opcodes(reference, sequence):
        bases, bases_sample = reference[x.src_start : x.src_end], sequence[x.dest_start : x.dest_end]
        if x.tag == "insert":
            # No bases can follow the inserted ones at the end of the sequence
            tags += ["<span class='Ins'>", *(f"={base}" for base in bases_sample), "</span>"]
        elif x.tag == "delete":
            tags.extend(f"-{base}" for base in bases)
        elif x.tag == "replace":
            tags.extend(f"*{base}{base_sample}" for base, base_sample in zip(bases, bases_sample))
        else:
            tags.extend(f"={base}" for base in bases)
    return ["<span class='InsRegion'>", *tags, "</span>"]


def append_insertion_allele(midsv_sv_allele: list[str], cons_midsv_tag: list[str]) -> list[str]:
    """Highlight the insertions of the alleles predicted by DAJIN2, which are annotated on the control (`+C|+C|=A`)."""
    highlight_sv_allele = []
    for tag_sv, tag_sample in zip(midsv_sv_allele, cons_midsv_tag):
        if tag_sv.count("|") >= MIN_INSERTED_BASES and tag_sample.startswith("+"):
            reference, _ = split_insertion_tag(tag_sv)
            sequence, last_tag = split_insertion_tag(tag_sample)
            highlight_sv_allele += [*highlight_inserted_sequence(reference, sequence), last_tag]
        else:
            highlight_sv_allele.append(tag_sample)
    return highlight_sv_allele


def split_html_tags(highlight_sv_allele: list[str]) -> list[str]:
    """
    Splits a list of strings by HTML tags.

    Example:
        ["<span>=A</span>", "<span>-C", "=C", "</span>"]
        -> ["<span>", "=A", "</span>", "<span>", "-C", "=C", "</span>"]
    """
    pattern = r"(<[^>]+>)"  # Regular expression to capture HTML tags
    return [part for text in highlight_sv_allele for part in re.split(pattern, text) if part]


###############################################################################
# Embed mutations to HTML
###############################################################################


def _color_base_after_insertion(tag: str) -> str:
    """Color the reference base that follows an insertion, which can itself be deleted or substituted."""
    tag = tag.upper()  # The base is lowercase when an inversion follows the insertion
    if tag.startswith("-"):
        return f"<span class='Del'>{tag[-1]}</span>"
    if tag.startswith("*"):
        return f"<span class='Sub'>{tag[-1]}</span>"
    return tag[-1]


def embed_mutations_to_html(highlight_sv_allele: list[str]) -> list[str]:
    idx = 0
    html_parts = ["<p class='p_seq'>"]

    while idx < len(highlight_sv_allele):
        tag_sample = highlight_sv_allele[idx]

        if tag_sample.startswith("<"):  # HTML tag
            html_parts.append(tag_sample)
            idx += 1
            continue

        # Insertion
        if tag_sample.startswith("+"):
            insertions, last_tag = tag_sample.split("|")[:-1], tag_sample.split("|")[-1]
            insertions = "".join(ins[-1] for ins in insertions)
            html_parts.append(
                "<span class='Ins'>" + "".join(insertions) + "</span>" + _color_base_after_insertion(last_tag)
            )
            idx += 1
            continue

        # Substitution
        if tag_sample.startswith("*"):
            substitutions = []
            while idx < len(highlight_sv_allele) and highlight_sv_allele[idx].startswith("*"):
                substitutions.append(highlight_sv_allele[idx][-1])
                idx += 1
            html_parts.append("<span class='Sub'>" + "".join(substitutions) + "</span>")
            continue

        # Deletion
        if tag_sample.startswith("-"):
            deletions = []
            while idx < len(highlight_sv_allele) and highlight_sv_allele[idx].startswith("-"):
                deletions.append(highlight_sv_allele[idx][-1])
                idx += 1
            html_parts.append("<span class='Del'>" + "".join(deletions) + "</span>")
            continue

        # Inversion: Just convert to upper case
        if tag_sample.islower() and not tag_sample.startswith("<"):  # avoid HTML span tag
            inversions = []
            while (
                idx < len(highlight_sv_allele)
                and highlight_sv_allele[idx].islower()
                and not highlight_sv_allele[idx].startswith("<")
            ):
                tag_inversion = highlight_sv_allele[idx].upper()
                if tag_inversion.startswith("*"):  # Substitution
                    inversions.append("<span class='Sub'>" + tag_inversion[-1] + "</span>")
                elif tag_inversion.startswith("-"):  # Deletion
                    inversions.append("<span class='Del'>" + tag_inversion[-1] + "</span>")
                elif tag_inversion.startswith("+"):  # Insertion
                    tag_insertion, tag_last = tag_inversion.split("|")[:-1], tag_inversion.split("|")[-1]
                    insertion = "".join(ins[-1] for ins in tag_insertion)
                    inversions.append(
                        "<span class='Ins'>" + "".join(insertion) + "</span>" + _color_base_after_insertion(tag_last)
                    )
                else:
                    inversions.append(tag_inversion[-1])
                idx += 1
            html_parts.append("".join(inversions))
            continue

        # Othres
        html_parts.append(tag_sample[-1])
        idx += 1

    html_parts.append("</p>")

    return html_parts


###############################################################################
# main
###############################################################################


def to_html(
    midsv_sv_allele: list[str],
    cons_midsv_tag: list[str],
    allele: str,
    is_sv_allele: bool,
    description: str = "",
    sequence_control: str = "",
) -> str:
    """Output HTML string showing a sequence with mutations colored"""
    description = html.escape(description)
    description_str = f"<h1>{description}</h1>" if description else ""
    if allele.startswith("inversion") and is_sv_allele:
        highlight_sv_allele = append_inversion_allele(midsv_sv_allele, cons_midsv_tag)
    elif allele.startswith("insertion") and is_sv_allele:
        highlight_sv_allele = append_insertion_allele(midsv_sv_allele, cons_midsv_tag)
    elif not is_sv_allele and sequence_control:
        sequence_allele = "".join(tag[-1] for tag in midsv_sv_allele).upper()
        insertion_range = get_insertion_range(sequence_control.upper(), sequence_allele)
        highlight_sv_allele = add_sv_class(cons_midsv_tag, insertion_range, "InsRegion")
    else:
        highlight_sv_allele = cons_midsv_tag

    highlight_sv_allele = split_html_tags(highlight_sv_allele)

    html_parts = embed_mutations_to_html(highlight_sv_allele)
    html_parts_str = "".join(html_parts)

    return "\n".join(
        [
            HTML_HEADER.replace("__TITLE__", description or "DAJIN2"),
            description_str,
            HTML_LEGEND,
            html_parts_str,
            HTML_FOOTER,
        ]
    )
