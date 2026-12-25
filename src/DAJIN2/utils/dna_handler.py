from __future__ import annotations

COMPLEMENT = str.maketrans("ACGTRYKMBVDHacgtrykmbvdh", "TGCAYRMKVBHDtgcayrmkvbhd")


def revcomp(sequence: str) -> str:
    """Reverse complement a DNA sequence. S, W, and N are the complements of themselves."""
    return sequence.translate(COMPLEMENT)[::-1]
