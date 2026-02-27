"""Export sequences to FASTA format."""

from __future__ import annotations

import io
import logging
from typing import List

logger = logging.getLogger(__name__)


def to_fasta(
    sequences: List[str],
    prefix: str = "seq",
    line_width: int = 80,
) -> str:
    """Convert a list of sequences to FASTA-formatted text.

    Args:
        sequences: List of nucleotide strings.
        prefix: Header prefix; sequences are numbered sequentially.
        line_width: Maximum characters per sequence line (0 = no wrapping).

    Returns:
        A single string containing the full FASTA content.
    """
    buf = io.StringIO()
    for idx, seq in enumerate(sequences, start=1):
        buf.write(f">{prefix}_{idx}\n")
        if line_width > 0:
            for i in range(0, len(seq), line_width):
                buf.write(seq[i : i + line_width])
                buf.write("\n")
        else:
            buf.write(seq)
            buf.write("\n")
    return buf.getvalue()
