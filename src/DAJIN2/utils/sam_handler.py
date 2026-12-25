from __future__ import annotations

import re
from collections import defaultdict
from itertools import groupby

from DAJIN2.utils.dna_handler import revcomp


def split_cigar(CIGAR: str) -> list[str]:
    cigar = re.split(r"([MIDNSH=X])", CIGAR)
    return [cigar[i] + cigar[j] for i, j in zip(range(0, len(cigar), 2), range(1, len(cigar), 2))]


def calculate_alignment_length(CIGAR: str) -> int:
    return sum(int(c[:-1]) for c in split_cigar(CIGAR) if c[-1] in "MDN=X")


def is_header(s: list[str]) -> bool:
    return s[0].startswith("@")


def is_mapped(s: list[str]) -> bool:
    return not s[0].startswith("@") and s[9] != "*"


###########################################################
# remove_overlapped_reads
###########################################################


def is_overlapping(prev_alignment: list[str], next_alignment: list[str]) -> bool:
    prev_start = int(prev_alignment[3])
    prev_alignment_len = calculate_alignment_length(prev_alignment[5])
    prev_end = prev_start + prev_alignment_len
    next_start = int(next_alignment[3])
    return prev_end >= next_start


def remove_overlapped_reads(sam: list[list[str]]) -> list[list[str]]:
    sam_headers = [s for s in sam if is_header(s)]
    sam_contents = [s for s in sam if is_mapped(s)]

    sam_contents.sort(key=lambda x: (x[0], int(x[3])))
    sam_trimmed = sam_headers.copy()

    for _, group in groupby(sam_contents, key=lambda x: x[0]):
        alignments = list(group)

        if len(alignments) == 1:
            sam_trimmed.append(alignments[0])
            continue

        if not any(is_overlapping(alignments[idx], alignments[idx + 1]) for idx in range(len(alignments) - 1)):
            sam_trimmed += alignments

    return sam_trimmed


###########################################################
# remove_microholomogy
###########################################################


def trim_softclip(cigar: str, sequence: str) -> str:
    if sequence == "*":  # In the case of FASTA format, the qual (= sequence) will be "*".
        return "*"
    cigar_split = split_cigar(cigar)
    if cigar_split[0].endswith("S"):
        sequence = sequence[int(cigar_split[0][:-1]) :]
    if cigar_split[-1].endswith("S"):
        sequence = sequence[: -int(cigar_split[-1][:-1])]
    return sequence


def check_microhomology(curr_seq_trimmed: str, next_seq_trimmed: str) -> int:
    len_microhomology = 0
    for i in range(1, min(len(curr_seq_trimmed), len(next_seq_trimmed))):
        if curr_seq_trimmed[-i:] == next_seq_trimmed[:i]:
            len_microhomology = i
    return len_microhomology


def calculate_read_intervals(cigars: list[str]) -> list[tuple[int, int] | None]:
    """
    Return the start and end (half-open) of the aligned bases of each alignment on the read.

    An alignment of the whole read has no clips. The positions are unknown when the clips are omitted, which means
    that no alignment has clips or that the read lengths differ between the alignments.
    """
    intervals, read_lengths = [], set()
    for cigar in cigars:
        operations = [(int(c[:-1]), c[-1]) for c in split_cigar(cigar)]
        start = 0
        for length, operation in operations:
            if operation not in "SH":
                break
            start += length
        intervals.append((start, start + sum(length for length, operation in operations if operation in "MI=X")))
        read_lengths.add(sum(length for length, operation in operations if operation in "MI=XSH"))
    if len(read_lengths) > 1 or not any(clip in cigar for cigar in cigars for clip in "SH"):
        return [None] * len(cigars)
    return intervals


def count_shared_bases(
    curr_align: list[str],
    next_align: list[str],
    curr_interval: tuple[int, int] | None,
    next_interval: tuple[int, int] | None,
) -> int:
    """
    Count the read bases at the end of the current alignment that are also at the start of the next alignment.

    The positions on the read are compared, because bases on both sides of a junction can match by chance.
    The alignments are compared by sequence only when their positions on the read are unknown.
    """
    if curr_interval is None or next_interval is None:
        curr_sequence = trim_softclip(curr_align[5], curr_align[9])
        next_sequence = trim_softclip(next_align[5], next_align[9])
        return check_microhomology(curr_sequence, next_sequence)

    if (int(curr_align[1]) ^ int(next_align[1])) & 16:
        return 0

    (curr_start, curr_end), (next_start, next_end) = curr_interval, next_interval
    if curr_start >= next_start or curr_end >= next_end:
        return 0
    return max(0, curr_end - next_start)


def count_mutations_in_microhomology(cigar_split: list, len_microhomology: int) -> int:
    """Count the number of mutations within the microhomology based on a CIGAR list."""
    total_num = 0
    count_mutation = 0
    for cigar in cigar_split:
        num, op = int(cigar[:-1]), cigar[-1]
        total_num += num
        # Stop counting when total_num reaches the length of microhomology
        if total_num >= len_microhomology:
            break
        # Increment mutation count for non-match operations
        if op != "M":
            count_mutation += num
    return count_mutation


def trim_cigar_on_microhomology(cigar_split: list, len_microhomology: int) -> tuple[list[str], int]:
    """
    Remove the first `len_microhomology` read bases from a CIGAR list.

    Returns the remaining CIGAR list and the number of reference bases that were removed.
    """
    num_query = 0
    num_reference = 0
    for idx, cigar in enumerate(cigar_split):
        num, op = int(cigar[:-1]), cigar[-1]
        # An alignment must not start with a deletion, so deletions next to the trimmed bases are also removed
        if num_query == len_microhomology and op not in "DN":
            return cigar_split[idx:], num_reference
        num_trimmed = num if op in "DN" else min(num, len_microhomology - num_query)
        if op in "MDN=X":
            num_reference += num_trimmed
        if op in "MI=X":
            num_query += num_trimmed
        if num_trimmed < num:
            return [f"{num - num_trimmed}{op}", *cigar_split[idx + 1 :]], num_reference
    return [], num_reference


def trim(alignments: list[list[str]]) -> list[list[str]]:
    # The clips are removed from trimmed alignments, so the positions on the read are obtained in advance
    intervals = calculate_read_intervals([alignment[5] for alignment in alignments])
    idx = 0
    while idx < len(alignments) - 1:
        curr_align, next_align = alignments[idx], alignments[idx + 1]
        curr_seq_trimmed = trim_softclip(curr_align[5], curr_align[9])
        next_seq_trimmed = trim_softclip(next_align[5], next_align[9])
        # Check the length of microhomology
        len_microhomology = count_shared_bases(curr_align, next_align, intervals[idx], intervals[idx + 1])
        # Continue if no microhomology exists
        if len_microhomology == 0:
            idx += 1
            continue
        curr_cigar_splitted = [c for c in split_cigar(curr_align[5]) if not re.search(r"[SH]$", c)]
        next_cigar_splitted = [c for c in split_cigar(next_align[5]) if not re.search(r"[SH]$", c)]
        mutations_in_curr = count_mutations_in_microhomology(curr_cigar_splitted[::-1], len_microhomology)
        mutations_in_next = count_mutations_in_microhomology(next_cigar_splitted, len_microhomology)
        # Remove the microhomology from the more mismatched alignment
        if mutations_in_next >= mutations_in_curr:
            # Trim the start of the next alignment
            next_qual_trimmed = trim_softclip(next_align[5], next_align[10])
            cigar_trimmed, num_reference = trim_cigar_on_microhomology(next_cigar_splitted, len_microhomology)
            next_align[3] = str(int(next_align[3]) + num_reference)
            next_align[5] = "".join(cigar_trimmed)
            next_align[9] = next_seq_trimmed[len_microhomology:]
            next_align[10] = next_qual_trimmed[len_microhomology:] if next_qual_trimmed != "*" else "*"
            if intervals[idx + 1]:
                start, end = intervals[idx + 1]
                intervals[idx + 1] = (start + len_microhomology, end)
        else:
            # Trim the end of the current alignment, whose start position does not change
            curr_qual_trimmed = trim_softclip(curr_align[5], curr_align[10])
            cigar_trimmed, _ = trim_cigar_on_microhomology(curr_cigar_splitted[::-1], len_microhomology)
            curr_align[5] = "".join(cigar_trimmed[::-1])
            curr_align[9] = curr_seq_trimmed[:-len_microhomology]
            curr_align[10] = curr_qual_trimmed[:-len_microhomology] if curr_qual_trimmed != "*" else "*"
        idx += 1


def remove_microhomology(sam: list[list[str]]) -> list[list[str]]:
    sam_headers = [s for s in sam if is_header(s)]
    sam_contents = [s for s in sam if is_mapped(s)]

    sam_contents.sort(key=lambda x: (x[0], int(x[3])))
    sam_trimmed = sam_headers.copy()

    for _, group in groupby(sam_contents, key=lambda x: x[0]):
        alignments = list(group)
        if len(alignments) == 1:
            sam_trimmed.append(alignments[0])
            continue
        trim(alignments)
        sam_trimmed.extend(alignments)
    return sam_trimmed


###########################################################
# mark_supplementary_alignments
###########################################################

FLAG_SECONDARY = 0x100
FLAG_SUPPLEMENTARY = 0x800


def _count_aligned_bases(record: list[str]) -> int:
    return sum(int(c[:-1]) for c in split_cigar(record[5]) if c[-1] in "M=X")


def mark_supplementary_alignments(sam_contents: list[list[str]]) -> list[list[str]]:
    """
    Flag every alignment of a read except the longest one as supplementary.

    The SAM specification requires that each read has exactly one primary line, while the aligner reports
    all parts of a split alignment as primary.
    """
    alignments_by_qname = defaultdict(list)
    for record in sam_contents:
        alignments_by_qname[record[0]].append(record)

    for alignments in alignments_by_qname.values():
        primary = max(alignments, key=_count_aligned_bases)
        for record in alignments:
            flag = int(record[1]) & ~(FLAG_SECONDARY | FLAG_SUPPLEMENTARY)
            record[1] = str(flag if record is primary else flag | FLAG_SUPPLEMENTARY)
    return sam_contents


###########################################################
# revcomp_sam
###########################################################


def reverse_flag(flag: int) -> int:
    """Reverse the flag of a SAM entry."""
    return flag | 16 if flag & 16 == 0 else flag & ~16


def revcomp_sam(sam_contents: list[list[str]], genome_end: int) -> list[str]:
    """Reverse and complement SAM entries."""
    sam_reversed = []
    for sam_content in sam_contents:
        sam_update = sam_content.copy()
        sam_update[1] = str(reverse_flag(int(sam_content[1])))
        sam_cigar = "".join(split_cigar(sam_content[5])[::-1])
        sam_update[5] = sam_cigar
        sam_start = int(sam_content[3])
        sam_length = calculate_alignment_length(sam_cigar)
        sam_update[3] = str(genome_end - (sam_start + sam_length) + 2)
        sam_update[9] = revcomp(sam_content[9])
        sam_update[10] = sam_content[10][::-1]
        sam_reversed.append(sam_update)
    return sam_reversed
