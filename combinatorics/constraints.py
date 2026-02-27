"""Constraint functions applied to generated sequences."""

from __future__ import annotations

import logging
import re
from typing import List, Optional

logger = logging.getLogger(__name__)


def gc_content(sequence: str) -> float:
    """Calculate GC content of a nucleotide sequence.

    Args:
        sequence: Nucleotide string (upper or lower case).

    Returns:
        Fraction of G/C bases (0.0–1.0).  Returns 0.0 for empty strings.
    """
    if not sequence:
        return 0.0
    upper = sequence.upper()
    gc = sum(1 for ch in upper if ch in ("G", "C"))
    return gc / len(upper)


def passes_gc_constraint(
    sequence: str,
    min_gc: float = 0.0,
    max_gc: float = 1.0,
) -> bool:
    """Check whether a sequence's GC content is within the allowed range.

    Args:
        sequence: Nucleotide string.
        min_gc: Minimum GC fraction (inclusive).
        max_gc: Maximum GC fraction (inclusive).

    Returns:
        ``True`` if the sequence satisfies the constraint.
    """
    gc = gc_content(sequence)
    return min_gc <= gc <= max_gc


def contains_motif(sequence: str, motif: str) -> bool:
    """Return ``True`` if *motif* is found in *sequence* (case-insensitive).

    Args:
        sequence: Nucleotide string.
        motif: Substring to search for.
    """
    return motif.upper() in sequence.upper()


def passes_exclude_motifs(
    sequence: str,
    exclude: Optional[List[str]] = None,
) -> bool:
    """Return ``True`` if *sequence* does NOT contain any excluded motifs.

    Args:
        sequence: Nucleotide string.
        exclude: List of motif substrings that must be absent.
    """
    if not exclude:
        return True
    return all(not contains_motif(sequence, m) for m in exclude)


def passes_require_motifs(
    sequence: str,
    require: Optional[List[str]] = None,
) -> bool:
    """Return ``True`` if *sequence* contains ALL required motifs.

    Args:
        sequence: Nucleotide string.
        require: List of motif substrings that must be present.
    """
    if not require:
        return True
    return all(contains_motif(sequence, m) for m in require)


def count_substitutions(original: str, variant: str) -> int:
    """Count the number of positions that differ between two sequences.

    Both sequences must be the same length.

    Args:
        original: Reference sequence.
        variant: Variant sequence.

    Returns:
        Number of mismatched positions.

    Raises:
        ValueError: If sequences differ in length.
    """
    if len(original) != len(variant):
        raise ValueError("Sequences must be the same length.")
    return sum(1 for a, b in zip(original.upper(), variant.upper()) if a != b)


def passes_max_substitutions(
    original: str,
    variant: str,
    max_subs: int,
) -> bool:
    """Return ``True`` if the variant has at most *max_subs* differences.

    Args:
        original: Reference sequence.
        variant: Variant sequence.
        max_subs: Maximum allowed substitutions.
    """
    return count_substitutions(original, variant) <= max_subs


def apply_all_constraints(
    sequence: str,
    original: Optional[str] = None,
    min_gc: float = 0.0,
    max_gc: float = 1.0,
    exclude_motifs: Optional[List[str]] = None,
    require_motifs: Optional[List[str]] = None,
    max_substitutions: Optional[int] = None,
) -> bool:
    """Apply all active constraints to a single sequence.

    Args:
        sequence: The candidate sequence.
        original: The original template (needed for substitution counting).
        min_gc: Minimum GC fraction.
        max_gc: Maximum GC fraction.
        exclude_motifs: Motifs that must NOT appear.
        require_motifs: Motifs that MUST appear.
        max_substitutions: Max allowed differences from *original*.

    Returns:
        ``True`` if the sequence passes every active constraint.
    """
    if not passes_gc_constraint(sequence, min_gc, max_gc):
        return False
    if not passes_exclude_motifs(sequence, exclude_motifs):
        return False
    if not passes_require_motifs(sequence, require_motifs):
        return False
    if max_substitutions is not None and original is not None:
        if not passes_max_substitutions(original, sequence, max_substitutions):
            return False
    return True
