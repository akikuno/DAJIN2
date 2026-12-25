from __future__ import annotations

from itertools import groupby
from pathlib import Path
from tempfile import NamedTemporaryFile

import midsv
from midsv.formatter import revcomp as revcomp_midsv

from DAJIN2.core.preprocess.alignment import mapping
from DAJIN2.utils import fileio
from DAJIN2.utils.allele_handler import to_allele_key
from DAJIN2.utils.dna_handler import revcomp
from DAJIN2.utils.midsv_handler import convert_midsvs_to_sequence
from DAJIN2.utils.report_name_handler import build_report_filename

LARGE_SV_THRESHOLD = 50
VCF_HEADER_LINES = (
    '##ALT=<ID=DEL,Description="Deletion relative to the reference">',
    '##ALT=<ID=INS,Description="Insertion of novel sequence relative to the reference">',
    '##ALT=<ID=INV,Description="Inversion of reference sequence">',
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
    '##INFO=<ID=TYPE,Number=1,Type=String,Description="Type of variant (SUB, INS, DEL, or DELINS)">',
    '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Difference in length between REF and ALT alleles">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant described in this record">',
    '##INFO=<ID=SEQ,Number=1,Type=String,Description="Deleted, inserted, or inverted sequence">',
    '##INFO=<ID=QNAME,Number=1,Type=String,Description="Name of the allele">',
)
VALID_DNA_BASES = frozenset("ACGTN")
INFO_FIELD_PRIORITY = ("SVTYPE", "TYPE", "SVLEN", "SEQ", "QNAME")
MAPPY_PRESETS = ("map-ont", "map-hifi", "sr")
INSERTION_RIGHT_ANCHOR_POS_INFO = "_INSERTION_RIGHT_ANCHOR_POS"
INSERTION_RIGHT_ANCHOR_REF_INFO = "_INSERTION_RIGHT_ANCHOR_REF"
SYMBOLIC_RIGHT_ANCHOR_REF_INFO = "_SYMBOLIC_RIGHT_ANCHOR_REF"
INCLUDES_FOLLOWING_BASE_INFO = "_INCLUDES_FOLLOWING_BASE"


def _build_vcf_record(
    chromosome_name: str,
    position: int,
    record_id: str,
    reference_bases: str,
    alternate_bases: str,
    info_fields: dict[str, str | int],
) -> dict[str, object]:
    """Create one internal VCF record object."""
    return {
        "CHROM": chromosome_name,
        "POS": position,
        "ID": record_id,
        "REF": reference_bases,
        "ALT": alternate_bases,
        "INFO": info_fields,
    }


def _escape_vcf_value(value: str) -> str:
    """Percent-encode the characters that have a special meaning in the ID and INFO fields."""
    return "".join(f"%{ord(char):02X}" if char in "%;=,: \t\r\n" else char for char in value)


def _format_info(info_fields: dict[str, str | int]) -> str:
    """Serialize INFO fields in a stable order for VCF output."""
    public_info_fields = {key: value for key, value in info_fields.items() if not key.startswith("_")}
    if not public_info_fields:
        return "."

    ordered_pairs: list[tuple[str, str | int]] = []
    emitted_keys: set[str] = set()

    for key in INFO_FIELD_PRIORITY:
        if key in public_info_fields:
            ordered_pairs.append((key, public_info_fields[key]))
            emitted_keys.add(key)

    for key in sorted(key for key in public_info_fields if key not in emitted_keys):
        ordered_pairs.append((key, public_info_fields[key]))

    serialized_pairs: list[str] = []
    for key, value in ordered_pairs:
        if isinstance(value, str):
            value = _escape_vcf_value(value)
        serialized_pairs.append(f"{key}={value}")

    return ";".join(serialized_pairs)


def _reference_base(midsv_token: str) -> str:
    """Return the reference base implied by a MIDSV token."""
    token_for_reference = midsv_token
    if midsv_token.startswith("+"):
        anchor_token = next(
            (part for part in reversed(midsv_token.split("|")) if not part.startswith("+")),
            "",
        )
        token_for_reference = anchor_token or "=N"

    if len(token_for_reference) < 2:
        return "N"

    return token_for_reference[1].upper()


def _normalize_variant_sequence(sequence: str) -> str:
    """Strip non-DNA symbols from a sequence before VCF conversion."""
    return "".join(base for base in str(sequence).upper() if base in VALID_DNA_BASES)


def _revcomp_variant_sequence(sequence: str) -> str:
    """Reverse complement a sequence after removing MIDSV operators."""
    sanitized_sequence = _normalize_variant_sequence(sequence)
    return revcomp(sanitized_sequence) if sanitized_sequence else ""


def _is_inversion_token(midsv_token: str) -> bool:
    """Detect whether a MIDSV token contains inversion bases."""
    return any(character.islower() for character in midsv_token if character.isalpha())


def _is_unknown_token(midsv_token: str) -> bool:
    """Detect '=N' MIDSV placeholder tokens that represent unknown bases."""
    return midsv_token.upper() == "=N"


def _build_inversion_record(
    chromosome_name: str,
    start_position: int,
    inversion_bases: list[str],
    allele_record_id: str,
) -> dict[str, object] | None:
    """Build a symbolic inversion record from buffered inversion bases."""
    if start_position is None:
        return None

    reference_sequence = "".join(inversion_bases).upper() or "N"
    info_fields: dict[str, str | int] = {
        "SVTYPE": "INV",
        "SEQ": reference_sequence,
        "QNAME": allele_record_id,
        "END": start_position + len(inversion_bases) - 1,
    }
    return _build_vcf_record(
        chromosome_name,
        start_position,
        allele_record_id,
        reference_sequence[0],
        "<INV>",
        info_fields,
    )


def _build_unknown_run_record(
    chromosome_name: str,
    start_position: int,
    run_length: int,
    allele_record_id: str,
) -> dict[str, object] | None:
    """Represent a run of '=N' MIDSV tags as a symbolic deletion-like record."""
    if start_position is None:
        return None

    reference_sequence = "N" * run_length
    info_fields: dict[str, str | int] = {
        "SVTYPE": "DEL",
        "TYPE": "DEL",
        "SVLEN": -run_length,
        "SEQ": reference_sequence,
        "QNAME": allele_record_id,
        "END": start_position + run_length - 1,
    }
    return _build_vcf_record(
        chromosome_name,
        start_position,
        allele_record_id,
        reference_sequence[0],
        "<DEL>",
        info_fields,
    )


def _collect_indel(
    midsv_tokens: list[str], start_index: int, is_inverted: list[bool]
) -> tuple[str, str, int, str | None]:
    """
    Merge consecutive insertions and deletions into one event.

    Events are not merged across a breakpoint of an inversion because the strands of the inserted bases differ.
    The bases inserted at a breakpoint are outside the inversion.

    Returns the deleted bases, the inserted bases, the index of the next token, and the anchor of the last insertion
    when it is not deleted.
    """
    deleted_bases = ""
    inserted_bases = ""
    index = start_index
    while index < len(midsv_tokens):
        is_breakpoint = index > 0 and is_inverted[index - 1] is not is_inverted[index]
        if is_breakpoint and index > start_index and not is_inverted[index]:
            return deleted_bases, inserted_bases, index, None
        *insertions, anchor = midsv_tokens[index].split("|")
        inserted_bases += "".join(insertion[1:] for insertion in insertions)
        if not anchor.startswith("-") or (is_breakpoint and is_inverted[index] and (deleted_bases or insertions)):
            return deleted_bases, inserted_bases, index, anchor if insertions else None
        deleted_bases += anchor[1:]
        index += 1
    return deleted_bases, inserted_bases, index, None


def _collect_replacement(
    midsv_tokens: list[str], start_index: int, is_inverted: list[bool], max_length: int
) -> tuple[str, str, int, str | None] | None:
    """
    Merge substitutions and the insertions and deletions next to them into one replacement.

    Otherwise, the records share a base on either strand, and tools such as `bcftools consensus` ignore one of them.
    Large insertions and deletions that are described with symbolic alleles are not merged.

    Returns the replaced bases, the alternate bases, the index of the next token, and the anchor of the last insertion
    when it is not replaced. Returns None when there is nothing to be merged.
    """
    reference_bases = alternate_bases = ""
    has_substitution = has_indel = False
    next_anchor = None
    index = start_index
    while index < len(midsv_tokens) and is_inverted[index] is is_inverted[start_index]:
        token = midsv_tokens[index] if next_anchor is None else next_anchor
        if token.startswith("*"):
            reference_bases += token[1]
            alternate_bases += token[2]
            has_substitution = True
            next_anchor = None
            index += 1
            continue
        is_start_of_inversion = is_inverted[index] and (index == 0 or not is_inverted[index - 1])
        if not token.startswith(("+", "-")) or (token.startswith("+") and is_start_of_inversion):
            break  # The bases inserted at the start of an inversion are outside the inversion
        deleted_bases, inserted_bases, next_index, anchor = _collect_indel(midsv_tokens, index, is_inverted)
        is_large = max(len(deleted_bases), len(inserted_bases)) > max_length
        if is_large and not (deleted_bases and inserted_bases) and (deleted_bases or index > 0):
            break
        reference_bases += deleted_bases
        alternate_bases += inserted_bases
        has_indel = True
        index, next_anchor = next_index, anchor
    if not has_substitution or not has_indel:
        return None
    return reference_bases, alternate_bases, index, next_anchor


def _build_insertion_record(
    chromosome_name: str,
    position: int,
    allele_record_id: str,
    preceding_base: str | None,
    following_base: str,
    inserted_sequence: str,
    large_sv_threshold: int,
) -> dict[str, object]:
    """Build a record of the bases inserted before `position`."""
    info_fields: dict[str, str | int] = {
        "TYPE": "INS",
        "SVLEN": len(inserted_sequence),
        "SEQ": inserted_sequence,
        "QNAME": allele_record_id,
        INSERTION_RIGHT_ANCHOR_POS_INFO: position,
        INSERTION_RIGHT_ANCHOR_REF_INFO: following_base,
    }
    if preceding_base is None:
        # The first base has no preceding base, so the following base is used as the VCF specification requires
        reference_base, alternate_bases = following_base, inserted_sequence + following_base
        info_fields[INCLUDES_FOLLOWING_BASE_INFO] = 1
    else:
        position -= 1
        reference_base, alternate_bases = preceding_base, preceding_base + inserted_sequence
        if len(inserted_sequence) > large_sv_threshold:
            alternate_bases = "<INS>"
            info_fields |= {"SVTYPE": "INS", "END": position}
    return _build_vcf_record(chromosome_name, position, allele_record_id, reference_base, alternate_bases, info_fields)


def _anchor_symbolic_records(records: list[dict[str, object]], reference_bases: list[str], start_offset: int) -> None:
    """
    Anchor <DEL> and <INV> records to the base preceding the event, as the VCF specification requires.

    The base following the event is also stored because it becomes the preceding base on the opposite strand.
    """

    def get_base(position: int) -> str:
        index = position - start_offset - 1
        return reference_bases[index] if 0 <= index < len(reference_bases) else ""

    for record in records:
        if record["ALT"] not in {"<DEL>", "<INV>"}:
            continue
        record["POS"] -= 1
        record["REF"] = get_base(record["POS"])
        record["INFO"][SYMBOLIC_RIGHT_ANCHOR_REF_INFO] = get_base(record["INFO"]["END"] + 1)


def _collect_inversion_records(
    midsv_tags: list[str], chrom: str, start_offset: int, allele_id: str
) -> list[dict[str, object]]:
    """Merge consecutive inverted bases into symbolic inversion records."""
    records = []
    position = start_offset + 1
    for is_inversion, tags in groupby(midsv_tags, key=_is_inversion_token):
        reference_bases = [_reference_base(tag) for tag in tags]
        if is_inversion:
            records.append(_build_inversion_record(chrom, position, reference_bases, allele_id))
        position += len(reference_bases)
    return records


def _describe_without_preceding_base(record: dict[str, object]) -> None:
    """
    Describe a deletion or inversion explicitly when its preceding base is outside the analyzed region.

    A deletion includes the following base instead, as the VCF specification requires for events at the first base.
    """
    if record["ALT"] not in {"<DEL>", "<INV>"} or record["REF"]:
        return
    info_fields = record["INFO"]
    sequence = str(info_fields["SEQ"])
    if record["ALT"] == "<INV>":  # Neither allele is empty, so the following base is not necessary
        record.update({"POS": record["POS"] + 1, "REF": sequence, "ALT": revcomp(sequence)})
        return
    following_base = alternate_bases = str(info_fields.get(SYMBOLIC_RIGHT_ANCHOR_REF_INFO, ""))
    if not alternate_bases:  # The whole region is deleted
        record["REF"] = "N"
        return
    record.update({"POS": record["POS"] + 1, "REF": sequence + following_base, "ALT": alternate_bases})
    info_fields["END"] = record["POS"] + len(record["REF"]) - 1
    if following_base:
        info_fields[INCLUDES_FOLLOWING_BASE_INFO] = 1


def _get_explicit_alleles(record: dict[str, object]) -> tuple[str, str] | None:
    """Return REF and ALT without symbolic alleles, or None for an insertion, inversion, or unknown bases."""
    reference, alternate = str(record["REF"]), str(record["ALT"])
    if not alternate.startswith("<"):
        return reference, alternate
    sequence = str(record["INFO"].get("SEQ", ""))
    if alternate == "<DEL>" and "N" not in sequence:
        return reference + sequence, reference
    return None


def _merge_records(first: dict[str, object], alleles: tuple[str, str]) -> None:
    """Merge the following alleles, whose first base is the last base of `first`, into `first`."""
    reference, alternate = alleles
    first["REF"] = str(first["REF"])[:-1] + reference
    first["ALT"] = str(first["ALT"])[:-1] + alternate
    first["INFO"] = {
        "TYPE": "DELINS",
        "SVLEN": len(first["ALT"]) - len(first["REF"]),
        "QNAME": first["INFO"]["QNAME"],
        "END": int(first["POS"]) + len(first["REF"]) - 1,
    }


def _merge_record_at_following_base(records: list[dict[str, object]]) -> list[dict[str, object]]:
    """
    Merge the record that starts at the base included in an event at the first base.

    Otherwise, two records would describe the same base differently.
    """
    merged_records = []
    for first in records:
        if INCLUDES_FOLLOWING_BASE_INFO not in first["INFO"]:
            continue
        position = int(first["POS"]) + len(str(first["REF"])) - 1
        records_at_position = [record for record in records if record is not first and record["POS"] == position]
        is_followed_by_inversion = any(record["ALT"] == "<INV>" for record in records_at_position)
        for record in records_at_position:
            alleles = _get_explicit_alleles(record)
            if not alleles or (record["ALT"] == "<DEL>" and is_followed_by_inversion):  # It is inside the inversion
                continue
            _merge_records(first, alleles)
            merged_records.append(record)
            break
    return [record for record in records if not any(record is merged for merged in merged_records)]


def _merge_deletion_after_changed_base(records: list[dict[str, object]]) -> list[dict[str, object]]:
    """
    Describe a deletion explicitly when its preceding base is changed by another record.

    Otherwise, both records contain the preceding base, and `bcftools consensus` ignores one of them.
    """
    breakpoints = {position for r in records if r["ALT"] == "<INV>" for position in (r["POS"], r["INFO"]["END"])}
    changed = {
        int(record["POS"]) + len(str(record["REF"])) - 1: record
        for record in records
        if not str(record["ALT"]).startswith("<") and record["INFO"].get("TYPE") in {"SUB", "DELINS"}
    }
    merged_records = []
    for deletion in records:
        if deletion["ALT"] != "<DEL>" or deletion["POS"] in breakpoints or deletion["POS"] not in changed:
            continue
        alleles = _get_explicit_alleles(deletion)
        if alleles:
            reference, _ = alleles
            preceding = changed[deletion["POS"]]
            _merge_records(preceding, (reference, str(preceding["ALT"])[-1:]))
            merged_records.append(deletion)
    return [record for record in records if not any(record is merged for merged in merged_records)]


def _midsv_to_vcf_records(
    midsv_tags: list[str],
    chrom: str,
    start_offset: int,
    allele_id: str,
    large_sv_threshold: int,
    control_sequence: str | None = None,
) -> list[dict[str, object]]:
    """
    Convert MIDSV tokens into local-coordinate VCF records.

    The bases of `control_sequence` are used for REF next to unknown bases, which are described as "=N" in MIDSV.
    """
    records = _collect_inversion_records(midsv_tags, chrom, start_offset, allele_id)
    is_inverted = [_is_inversion_token(tag) for tag in midsv_tags]
    # An anchor of an insertion replaces the insertion after it is written, so the original tags are recorded here
    is_substitution = [tag.startswith("*") for tag in midsv_tags]
    # Mutations inside an inversion are reported at their positions on the control
    midsv_tags = [tag.upper() for tag in midsv_tags]
    reference_bases = [_reference_base(tag) for tag in midsv_tags if not tag.endswith("|")]
    if control_sequence and len(control_sequence) == len(reference_bases):
        reference_bases = [
            control_base if base == "N" else base
            for base, control_base in zip(reference_bases, control_sequence.upper())
        ]
    local_position = start_offset + 1
    left_anchor_base: str | None = None
    unknown_run_start_position: int | None = None
    unknown_run_length = 0

    def flush_unknown_run_record() -> None:
        """Emit the buffered unknown-base run, if present."""
        nonlocal unknown_run_start_position, unknown_run_length
        unknown_run_record = _build_unknown_run_record(
            chrom,
            unknown_run_start_position,
            unknown_run_length,
            allele_id,
        )
        # Unknown bases at either end were simply not sequenced, which is not evidence of a deletion.
        is_unsequenced_end = unknown_run_start_position == start_offset + 1 or local_position > start_offset + len(
            midsv_tags
        )
        if unknown_run_record is not None and not is_unsequenced_end:
            records.append(unknown_run_record)
        unknown_run_start_position = None
        unknown_run_length = 0

    # Walk through MIDSV tokens from left to right while tracking the current
    # local reference position and any event that spans multiple tokens.
    token_index = 0
    while token_index < len(midsv_tags):
        current_token = midsv_tags[token_index]

        # Unknown-base runs are also merged into one symbolic event.
        if _is_unknown_token(current_token):
            if unknown_run_start_position is None:
                unknown_run_start_position = local_position
            unknown_run_length += 1
            left_anchor_base = reference_bases[token_index]
            local_position += 1
            token_index += 1
            continue
        flush_unknown_run_record()

        # A run of substitutions that was not merged at its first base is not examined again.
        # Substitutions after a large insertion are examined because the previous examination stopped at the insertion.
        is_examined = (
            token_index > 0
            and is_substitution[token_index]
            and midsv_tags[token_index - 1].startswith("*")
            and is_inverted[token_index - 1] is is_inverted[token_index]
        )
        replacement = (
            None if is_examined else _collect_replacement(midsv_tags, token_index, is_inverted, large_sv_threshold)
        )
        if replacement:
            replaced_bases, alternate_bases, token_index, next_anchor = replacement
            records.append(
                _build_vcf_record(
                    chrom,
                    local_position,
                    allele_id,
                    replaced_bases,
                    alternate_bases,
                    {
                        "TYPE": "DELINS",
                        "SVLEN": len(alternate_bases) - len(replaced_bases),
                        "QNAME": allele_id,
                        "END": local_position + len(replaced_bases) - 1,
                    },
                )
            )
            left_anchor_base = replaced_bases[-1]
            local_position += len(replaced_bases)
            if next_anchor is not None:
                midsv_tags[token_index] = next_anchor
            continue

        # Pure matches only advance the reference cursor and refresh the last
        # known anchor base for downstream insertions.
        if current_token.startswith("="):
            left_anchor_base = _reference_base(current_token)
            local_position += 1
            token_index += 1
            continue

        # Substitutions become one single-base VCF record at the current
        # reference position.
        if current_token.startswith("*"):
            reference_base = _reference_base(current_token)
            alternate_base = current_token[2:].upper() if len(current_token) >= 3 else reference_base
            substitution_info: dict[str, str | int] = {"TYPE": "SUB", "QNAME": allele_id}
            records.append(
                _build_vcf_record(
                    chrom,
                    local_position,
                    allele_id,
                    reference_base,
                    alternate_base,
                    substitution_info,
                )
            )
            left_anchor_base = reference_base
            local_position += 1
            token_index += 1
            continue

        # Consecutive insertions and deletions are collapsed into one event.
        if current_token.startswith(("-", "+")):
            deleted_sequence, inserted_sequence, next_index, next_anchor = _collect_indel(
                midsv_tags, token_index, is_inverted
            )
            end_position = local_position + len(deleted_sequence) - 1
            if deleted_sequence and inserted_sequence:
                records.append(
                    _build_vcf_record(
                        chrom,
                        local_position,
                        allele_id,
                        deleted_sequence,
                        inserted_sequence,
                        {
                            "TYPE": "DELINS",
                            "SVLEN": len(inserted_sequence) - len(deleted_sequence),
                            "QNAME": allele_id,
                            "END": end_position,
                        },
                    )
                )
            elif deleted_sequence:
                records.append(
                    _build_vcf_record(
                        chrom,
                        local_position,
                        allele_id,
                        deleted_sequence[0],
                        "<DEL>",
                        {
                            "SVTYPE": "DEL",
                            "TYPE": "DEL",
                            "SVLEN": -len(deleted_sequence),
                            "SEQ": deleted_sequence,
                            "QNAME": allele_id,
                            "END": end_position,
                        },
                    )
                )
            else:
                records.append(
                    _build_insertion_record(
                        chrom,
                        local_position,
                        allele_id,
                        None if local_position == start_offset + 1 else left_anchor_base,
                        reference_bases[next_index] if next_anchor else "",
                        inserted_sequence,
                        large_sv_threshold,
                    )
                )
            if deleted_sequence:
                left_anchor_base = deleted_sequence[-1]
            local_position += len(deleted_sequence)
            token_index = next_index
            if next_anchor is not None:
                midsv_tags[token_index] = next_anchor
            continue

        # Any other token shape is treated conservatively as one consumed
        # reference base so the parser stays synchronized.
        left_anchor_base = _reference_base(current_token)
        local_position += 1
        token_index += 1

    # Flush buffered multi-token events that reach the end of the sequence.
    flush_unknown_run_record()

    _anchor_symbolic_records(records, reference_bases, start_offset)
    return records


def _should_align_to_control(allele_name: str) -> bool:
    """Return whether an allele should be re-aligned against control."""
    return allele_name.lower() != "control"


def _extract_allele_name(consensus_key: str) -> str:
    """Extract the allele name portion from a consensus header."""
    key_parts = consensus_key.split("|")
    if len(key_parts) >= 2:
        return key_parts[1]
    return consensus_key


def _load_control_sequence(tempdir: Path, sample_name: str) -> str | None:
    """Load the control FASTA sequence used for VCF alignment."""
    path_control_fasta = Path(tempdir, sample_name, "fasta", f"{to_allele_key('control')}.fasta")
    if not path_control_fasta.exists():
        return None

    for fasta_record in fileio.read_fasta(path_control_fasta):
        return fasta_record["sequence"]
    return None


def _write_temp_fasta(sequence: str, record_name: str) -> Path:
    """Write a temporary FASTA file and return its path."""
    with NamedTemporaryFile("w", delete=False, suffix=".fasta") as temporary_fasta:
        temporary_fasta.write(f">{record_name}\n")
        for start_index in range(0, len(sequence), 80):
            temporary_fasta.write(sequence[start_index : start_index + 80] + "\n")
        return Path(temporary_fasta.name)


def _filter_primary_sam_lines(sam_lines: list[str]) -> list[str]:
    """Remove supplementary alignments before MIDSV conversion."""
    filtered_lines: list[str] = []
    for sam_line in sam_lines:
        normalized_line = sam_line if sam_line.endswith("\n") else f"{sam_line}\n"
        if normalized_line.startswith("@"):
            filtered_lines.append(normalized_line)
            continue

        sam_fields = normalized_line.rstrip("\n").split("\t")
        if len(sam_fields) > 1:
            try:
                alignment_flag = int(sam_fields[1])
            except ValueError:
                alignment_flag = 0
            if alignment_flag & 2048:
                continue

        filtered_lines.append(normalized_line)

    return filtered_lines


def _count_changed_bases(midsv_tags: list[str]) -> int:
    """Count the bases that are inserted, deleted, substituted, inverted, or unknown."""
    num_changed_bases = 0
    for tag in midsv_tags:
        num_changed_bases += tag.count("|")
        anchor = tag.split("|")[-1]
        num_changed_bases += not anchor.startswith("=") or _is_inversion_token(anchor) or _is_unknown_token(anchor)
    return num_changed_bases


def _build_terminal_insertion(inserted_sequence: str) -> str:
    """Describe the bases inserted after the last base of control as a token without an anchor (e.g. "+A|+C|")."""
    return "".join(f"+{base}|" for base in inserted_sequence)


def _append_terminal_insertion(midsv_tags: list[str], query_sequence: str) -> list[str]:
    """Add the bases after the last base of control, which the aligner clips. The first bases can be unknown."""
    restored_sequence = convert_midsvs_to_sequence(midsv_tags).upper().lstrip("N")
    query_sequence = query_sequence.lstrip("N")
    if len(restored_sequence) < len(query_sequence) and query_sequence.startswith(restored_sequence):
        return [*midsv_tags, _build_terminal_insertion(query_sequence[len(restored_sequence) :])]
    return midsv_tags


def _describe_as_single_replacement(control_sequence: str, query_sequence: str) -> list[str]:
    """
    Describe the query as control in which one region, between the common start and end, is replaced.

    Unknown bases at the ends of the query remain unknown.
    """
    known_sequence = query_sequence.strip("N")
    num_start = len(query_sequence) - len(query_sequence.lstrip("N"))
    num_end = len(query_sequence) - len(query_sequence.rstrip("N"))
    if not known_sequence or num_start + num_end >= len(control_sequence):
        return []
    if num_start or num_end:
        known_control = control_sequence[num_start : len(control_sequence) - num_end]
        midsv_tags = _describe_as_single_replacement(known_control, known_sequence)
        if num_end and midsv_tags[-1].endswith("|"):
            midsv_tags[-1] += "=N"
            num_end -= 1
        return ["=N"] * num_start + midsv_tags + ["=N"] * num_end

    max_length = min(len(control_sequence), len(query_sequence))
    start = 0
    while start < max_length and control_sequence[start] == query_sequence[start]:
        start += 1
    num_suffix = 0
    while num_suffix < max_length - start and control_sequence[-1 - num_suffix] == query_sequence[-1 - num_suffix]:
        num_suffix += 1
    end = len(control_sequence) - num_suffix
    inserted_sequence = query_sequence[start : len(query_sequence) - num_suffix]
    midsv_tags = [f"={base}" for base in control_sequence]
    if end - start == len(inserted_sequence) == 1:
        midsv_tags[start] = f"*{control_sequence[start]}{inserted_sequence}"
        return midsv_tags
    midsv_tags[start:end] = [f"-{base}" for base in control_sequence[start:end]]
    if inserted_sequence and num_suffix:
        midsv_tags[end] = "|".join([*[f"+{base}" for base in inserted_sequence], midsv_tags[end]])
    elif inserted_sequence:
        midsv_tags.append(_build_terminal_insertion(inserted_sequence))
    return midsv_tags


def _select_best_midsv_tags(candidates: list[list[str]], query_sequence: str) -> list[str]:
    """Select the simplest description among those from which the query sequence can be restored exactly."""

    def score(midsv_tags: list[str]) -> tuple[bool, int, int]:
        restored_sequence = convert_midsvs_to_sequence(midsv_tags).upper().strip("N")
        expected_sequence = query_sequence.strip("N")
        return (
            restored_sequence != expected_sequence,
            abs(len(restored_sequence) - len(expected_sequence)),
            _count_changed_bases(midsv_tags),
        )

    return min(candidates, key=score, default=[])


def _replace_unaligned_bases_with_deletions(
    midsv_tags: list[str], control_sequence: str, query_sequence: str
) -> list[str]:
    """
    Convert control bases without an aligned counterpart to deletions.

    Only as many bases as the consensus has unknown bases at each end remain unknown, because they were not sequenced.
    """
    known_indices = [i for i, tag in enumerate(midsv_tags) if not _is_unknown_token(tag)]
    if not known_indices:
        return midsv_tags
    query_sequence = query_sequence.upper()
    num_start = len(query_sequence) - len(query_sequence.lstrip("N"))
    num_end = len(query_sequence) - len(query_sequence.rstrip("N"))
    start = min(known_indices[0], num_start)
    end = max(known_indices[-1] + 1, len(midsv_tags) - num_end)
    return [
        f"-{base}" if start <= i < end and _is_unknown_token(tag) else tag
        for i, (tag, base) in enumerate(zip(midsv_tags, control_sequence.upper()))
    ]


def _align_sequence_to_control(control_sequence: str, query_sequence: str) -> list[str]:
    """Align a consensus sequence to control and return MIDSV tokens."""
    if control_sequence.upper() == query_sequence.upper():
        return [f"={base}" for base in control_sequence.upper()]

    control_sequence, query_sequence = control_sequence.upper(), query_sequence.upper()
    candidates = []
    paths_temporary = []
    try:
        path_reference_fasta = _write_temp_fasta(control_sequence, "control")
        paths_temporary.append(path_reference_fasta)
        path_query_fasta = _write_temp_fasta(query_sequence, "query")
        paths_temporary.append(path_query_fasta)
        for preset in MAPPY_PRESETS:
            sam_lines = _filter_primary_sam_lines(
                list(mapping.to_sam(path_reference_fasta, path_query_fasta, preset=preset))
            )
            if all(line.startswith("@") for line in sam_lines):
                continue
            with NamedTemporaryFile("w", delete=False, suffix=".sam") as temporary_sam:
                path_alignment_sam = Path(temporary_sam.name)
                paths_temporary.append(path_alignment_sam)
                temporary_sam.writelines(sam_lines)
            for midsv_alignment in midsv.transform(path_sam=path_alignment_sam, qscore=False)[:1]:
                midsv_tags = midsv_alignment["MIDSV"].split(",")
                candidates.append(
                    _replace_unaligned_bases_with_deletions(midsv_tags, control_sequence, query_sequence)
                )
    finally:
        for temporary_path in paths_temporary:
            temporary_path.unlink(missing_ok=True)

    # The aligner can miss a part of the query, such as a long insertion
    if not query_sequence.endswith("N"):
        candidates = [_append_terminal_insertion(midsv_tags, query_sequence) for midsv_tags in candidates]
    replacement = _describe_as_single_replacement(control_sequence, query_sequence)
    if replacement:
        candidates.append(replacement)

    return _select_best_midsv_tags(candidates, query_sequence)


def _convert_record_on_negative_strand(
    record: dict[str, object],
    info_fields: dict[str, str | int],
    region_end: int,
) -> dict[str, object]:
    """Convert one local-coordinate record to genomic coordinates on the minus strand."""
    variant_kind = str(info_fields.get("TYPE") or info_fields.get("SVTYPE") or "")
    local_position = int(record["POS"])
    local_end_position = int(info_fields.get("END", local_position))
    converted_record = dict(record)
    sequence_in_info = str(info_fields.get("SEQ", ""))

    if variant_kind == "INS":
        right_anchor_position = int(info_fields.get(INSERTION_RIGHT_ANCHOR_POS_INFO, local_position))
        right_anchor_base = str(info_fields.get(INSERTION_RIGHT_ANCHOR_REF_INFO, record["REF"]))
        inserted_sequence = _revcomp_variant_sequence(sequence_in_info)
        if not right_anchor_base:
            # The insertion precedes the first base of the region on the plus strand, so the first base is included
            reference_base = _revcomp_variant_sequence(str(record["REF"]))
            for key in ("SVTYPE", "END"):
                info_fields.pop(key, None)
            info_fields |= {"SEQ": inserted_sequence, INCLUDES_FOLLOWING_BASE_INFO: 1}
            converted_record.update(
                {
                    "POS": region_end - local_position + 1,
                    "REF": reference_base,
                    "ALT": inserted_sequence + reference_base,
                }
            )
            return converted_record
        info_fields.pop(INCLUDES_FOLLOWING_BASE_INFO, None)
        genomic_position = region_end - right_anchor_position + 1
        if "END" in info_fields:
            info_fields["END"] = genomic_position
        reference_base = _revcomp_variant_sequence(right_anchor_base) or "N"
        alternate_bases = "<INS>" if str(record["ALT"]) == "<INS>" else reference_base + inserted_sequence
        if inserted_sequence:
            info_fields["SEQ"] = inserted_sequence
        converted_record.update({"POS": genomic_position, "REF": reference_base, "ALT": alternate_bases})
        return converted_record

    if variant_kind in {"DEL", "INV"}:
        # The base following the event on the minus strand precedes it on the plus strand.
        right_anchor_base = str(info_fields.get(SYMBOLIC_RIGHT_ANCHOR_REF_INFO, "N"))
        info_fields[SYMBOLIC_RIGHT_ANCHOR_REF_INFO] = _revcomp_variant_sequence(str(record["REF"]))
        info_fields["SEQ"] = _revcomp_variant_sequence(sequence_in_info)
        info_fields["END"] = region_end - local_position
        converted_record.update(
            {
                "POS": region_end - local_end_position,
                "REF": _revcomp_variant_sequence(right_anchor_base),
            }
        )
        return converted_record

    if variant_kind in {"SUB", "DELINS"}:
        genomic_position = region_end - (local_position + len(str(record["REF"])) - 1) + 1
        if "END" in info_fields:
            info_fields["END"] = region_end - local_position + 1
        converted_record.update(
            {
                "POS": genomic_position,
                "REF": _revcomp_variant_sequence(str(record["REF"])) or "N",
                "ALT": _revcomp_variant_sequence(str(record["ALT"])) or "N",
            }
        )
        return converted_record

    genomic_position = region_end - local_position + 1
    converted_record["POS"] = genomic_position
    if isinstance(record.get("REF"), str):
        converted_record["REF"] = _revcomp_variant_sequence(str(record["REF"])) or "N"
    if isinstance(record.get("ALT"), str) and not str(record["ALT"]).startswith("<"):
        converted_record["ALT"] = _revcomp_variant_sequence(str(record["ALT"])) or "N"
    return converted_record


def _convert_records_to_genomic_coordinates(
    records: list[dict[str, object]],
    genome_coordinates: dict[str, object] | None,
) -> list[dict[str, object]]:
    """Translate local VCF records into genomic coordinates."""
    if not records or genome_coordinates is None:
        return records

    chromosome_name = str(genome_coordinates.get("chrom") or "control")
    region_start = int(genome_coordinates.get("start", 0))  # 0-based (BED)
    region_end = int(genome_coordinates.get("end", region_start))
    strand = str(genome_coordinates.get("strand") or "+")

    genomic_records: list[dict[str, object]] = []
    for record in records:
        info_fields = dict(record.get("INFO", {})) if isinstance(record.get("INFO", {}), dict) else {}
        genomic_record = dict(record)
        genomic_record["CHROM"] = chromosome_name

        if strand != "-":
            genomic_record["POS"] = region_start + int(record["POS"])
            if "END" in info_fields:
                info_fields["END"] = region_start + int(info_fields["END"])
        else:
            genomic_record = _convert_record_on_negative_strand(genomic_record, info_fields, region_end)
            genomic_record["CHROM"] = chromosome_name

        genomic_record["INFO"] = info_fields
        genomic_records.append(genomic_record)

    genomic_records.sort(key=lambda record: (str(record["CHROM"]), int(record["POS"]), str(record["ID"])))
    return genomic_records


def _ensure_deletion_end(record: dict[str, object]) -> None:
    """Populate END for deletion records when it can be derived from SVLEN."""
    info_fields = record.get("INFO", {})
    if not isinstance(info_fields, dict) or "END" in info_fields:
        return

    variant_kind = info_fields.get("SVTYPE") or info_fields.get("TYPE")
    if variant_kind != "DEL":
        return

    sv_length = info_fields.get("SVLEN")
    try:
        deletion_length = abs(int(sv_length))
    except (TypeError, ValueError):
        return

    info_fields["END"] = int(record["POS"]) + deletion_length


def _write_vcf(path_output: Path, records: list[dict[str, object]], contig_line: str) -> None:
    """Write internal VCF records to a VCF file."""
    sortable_records: list[dict[str, object]] = []
    for output_order, record in enumerate(records):
        record_with_order = dict(record)
        record_with_order["_order"] = output_order
        sortable_records.append(record_with_order)

    sortable_records.sort(key=lambda record: (str(record["CHROM"]), int(record["POS"]), int(record["_order"])))

    path_output.parent.mkdir(parents=True, exist_ok=True)
    with open(path_output, "w", newline="\n", encoding="utf-8") as output_handle:
        output_handle.write("##fileformat=VCFv4.3\n")
        output_handle.write("\n".join([*VCF_HEADER_LINES, contig_line]) + "\n")
        output_handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

        for record_number, record in enumerate(sortable_records, 1):
            _ensure_deletion_end(record)
            info_fields = record.get("INFO", {})
            serialized_info = _format_info(info_fields) if isinstance(info_fields, dict) else "."
            record_id = record.get("ID", ".")
            if isinstance(record_id, str):
                record_id = _escape_vcf_value(record_id)
                if len(sortable_records) > 1:  # An identifier must not be shared by multiple records
                    record_id = f"{record_id}_{record_number}"
            output_handle.write(
                f"{record['CHROM']}\t{record['POS']}\t{record_id}\t{record['REF']}\t"
                f"{record['ALT']}\t.\tPASS\t{serialized_info}\n"
            )


def _is_described_on_control(midsv_tags: list[str], control_sequence: str) -> bool:
    """
    Return whether the tags correspond one-to-one to the control bases.

    This is the case for alleles predicted by DAJIN2, because structural variants are annotated on the control.
    Inverted bases are described on the inversion allele, so they are not compared.
    """
    return len(midsv_tags) == len(control_sequence) and all(
        _is_inversion_token(tag) or _is_unknown_token(tag) or _reference_base(tag) == base
        for tag, base in zip(midsv_tags, control_sequence.upper())
    )


def _replace_inversion_with_explicit_alleles(
    midsv_tags: list[str], start: int, end: int, control_sequence: str
) -> None:
    """Describe midsv_tags[start:end] as the deletion of the control bases and the insertion of the allele."""
    allele = convert_midsvs_to_sequence([tag.upper() for tag in midsv_tags[start:end]])
    midsv_tags[start:end] = [f"-{base}" for base in control_sequence[start:end].upper()]
    if not allele:
        return
    if end == len(midsv_tags):
        midsv_tags.append(_build_terminal_insertion(allele))
    else:
        midsv_tags[end] = "|".join([*[f"+{base}" for base in allele], midsv_tags[end]])


def _describe_inversion_on_control(midsv_tags: list[str], control_sequence: str) -> list[str]:
    """Convert inverted bases, which are described on the inversion allele, to the description on the control."""
    midsv_tags = list(midsv_tags)
    start = 0
    while start < len(midsv_tags):
        if not _is_inversion_token(midsv_tags[start]):
            start += 1
            continue
        end = start
        while end < len(midsv_tags) and _is_inversion_token(midsv_tags[end]):
            end += 1
        tags_in_inversion = midsv_tags[start:end]
        # The bases inserted before the first inverted base are outside the inversion
        *insertions, tags_in_inversion[0] = tags_in_inversion[0].split("|")
        inverted_tags = [
            f"={base.lower()}" if _is_unknown_token(tag) else tag
            for tag, base in zip(revcomp_midsv(",".join(tags_in_inversion)).split(","), control_sequence[start:end])
        ]
        is_mutated = bool(insertions) or any(not tag.startswith("=") for tag in inverted_tags)
        # An insertion or deletion next to an explicit inversion would share a base with it
        is_next_to_indel = end < len(midsv_tags) and midsv_tags[end][0] in "+-"
        is_next_to_deletion = start > 0 and midsv_tags[start - 1].split("|")[-1].startswith("-")
        if any(
            all(tag.startswith("-") for tag in outer_tags) and (is_mutated or outer_tags or is_next_to_mutation)
            for outer_tags, is_next_to_mutation in (
                (midsv_tags[:start], is_next_to_indel),
                (midsv_tags[end:], is_next_to_deletion),
            )
        ):
            # An inversion at an end can be described only with explicit alleles, which must include all mutations
            _replace_inversion_with_explicit_alleles(midsv_tags, start, end, control_sequence)
        else:
            inverted_tags[0] = "|".join([*[tag.upper() for tag in insertions], inverted_tags[0]])
            midsv_tags[start:end] = inverted_tags
        start = end
    return midsv_tags


def _resolve_vcf_midsv_tags(
    consensus_key: str,
    consensus_midsv_tags: list[str],
    control_sequence: str | None,
) -> list[str]:
    """Choose the MIDSV tokens that should be used for VCF export."""
    allele_name = _extract_allele_name(consensus_key)
    if control_sequence and _is_described_on_control(consensus_midsv_tags, control_sequence):
        return _describe_inversion_on_control(consensus_midsv_tags, control_sequence)

    if not _should_align_to_control(allele_name) or not control_sequence:
        return consensus_midsv_tags

    consensus_sequence = convert_midsvs_to_sequence(consensus_midsv_tags).upper()
    aligned_midsv_tags = _align_sequence_to_control(control_sequence, consensus_sequence)
    return aligned_midsv_tags or consensus_midsv_tags


def export_to_vcf(
    tempdir: Path,
    sample_name: str,
    genome_coordinates: dict | None,
    cons_midsv_tags: dict[str, list[str]],
) -> None:
    """Export consensus MIDSV calls as per-allele VCF files."""
    normalized_genome_coordinates = genome_coordinates or {}
    chromosome_name = str(normalized_genome_coordinates.get("chrom") or "control")
    control_sequence = _load_control_sequence(tempdir, sample_name)
    contig_length = normalized_genome_coordinates.get("chrom_size")
    if not normalized_genome_coordinates.get("chrom") and control_sequence:
        contig_length = len(control_sequence)
    contig_line = f"##contig=<ID={chromosome_name}{f',length={contig_length}' if contig_length else ''}>"

    for consensus_key, consensus_midsv_tags in cons_midsv_tags.items():
        record_id = consensus_key.replace("|", "_")
        midsv_tags_for_vcf = _resolve_vcf_midsv_tags(consensus_key, consensus_midsv_tags, control_sequence)
        local_records = _midsv_to_vcf_records(
            midsv_tags_for_vcf,
            chromosome_name,
            0,
            record_id,
            LARGE_SV_THRESHOLD,
            control_sequence,
        )
        genomic_records = _convert_records_to_genomic_coordinates(local_records, normalized_genome_coordinates)
        for record in genomic_records:
            _describe_without_preceding_base(record)
        genomic_records = _merge_record_at_following_base(genomic_records)
        genomic_records = _merge_deletion_after_changed_base(genomic_records)
        genomic_records = [record for record in genomic_records if record["REF"] != record["ALT"]]
        for record in genomic_records:
            if not str(record["ALT"]).startswith("<"):
                # It is redundant, and htslib 1.22 reads REF beyond its end when SVLEN is given to explicit alleles
                record["INFO"].pop("SVLEN", None)
        output_filename = build_report_filename(consensus_key, ".vcf", sample_name=sample_name)
        path_output = Path(tempdir, "report", "VCF", sample_name, output_filename)
        _write_vcf(path_output, genomic_records, contig_line)
