"""Utility helpers for the combinatorics engine."""

from __future__ import annotations

import math
from typing import Dict, FrozenSet, List


def estimate_total_combinations(
    allowed_map: Dict[int, FrozenSet[str]],
) -> int:
    """Estimate the total number of sequences from a per-position map.

    Args:
        allowed_map: Position -> set of allowed bases.

    Returns:
        Product of cardinalities at every position.
    """
    total = 1
    for bases in allowed_map.values():
        total *= len(bases)
    return total


def variable_positions(
    allowed_map: Dict[int, FrozenSet[str]],
) -> List[int]:
    """Return sorted list of positions that have more than one allowed base.

    Args:
        allowed_map: Position -> set of allowed bases.
    """
    return sorted(pos for pos, bases in allowed_map.items() if len(bases) > 1)


def gc_content_fast(sequence: str) -> float:
    """Fast GC content calculation (avoids per-char branching).

    Args:
        sequence: Upper-case nucleotide string.

    Returns:
        GC fraction (0.0–1.0).
    """
    if not sequence:
        return 0.0
    gc = sequence.count("G") + sequence.count("C")
    return gc / len(sequence)
