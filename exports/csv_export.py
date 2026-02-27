"""Export sequences to CSV format."""

from __future__ import annotations

import csv
import io
import logging
from typing import List

from combinatorics.constraints import gc_content

logger = logging.getLogger(__name__)


def to_csv(sequences: List[str], include_stats: bool = True) -> str:
    """Convert a list of sequences to CSV text.

    Args:
        sequences: List of nucleotide strings.
        include_stats: If ``True``, add columns for length and GC content.

    Returns:
        CSV-formatted string.
    """
    buf = io.StringIO()
    writer = csv.writer(buf)

    if include_stats:
        writer.writerow(["index", "sequence", "length", "gc_content"])
        for idx, seq in enumerate(sequences, start=1):
            writer.writerow([idx, seq, len(seq), f"{gc_content(seq):.4f}"])
    else:
        writer.writerow(["index", "sequence"])
        for idx, seq in enumerate(sequences, start=1):
            writer.writerow([idx, seq])

    return buf.getvalue()
