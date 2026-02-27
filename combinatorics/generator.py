"""High-throughput combinatorial sequence generator.

Uses iterators to avoid building massive lists in memory and supports
random sampling without full enumeration.
"""

from __future__ import annotations

import itertools
import logging
import random
from typing import Dict, FrozenSet, Iterator, List, Optional

from combinatorics.constraints import apply_all_constraints
from combinatorics.utils import estimate_total_combinations
from models.sequence_model import SequenceTemplate

logger = logging.getLogger(__name__)

# Safety threshold: warn / refuse full expansion above this count
MAX_SAFE_EXPANSION = 10_000_000


def _build_sequence(
    base: str,
    positions: List[int],
    combo: tuple,
) -> str:
    """Replace positions in *base* with the nucleotides in *combo*.

    Args:
        base: The original template string (upper-case).
        positions: Sorted variable position indices.
        combo: Tuple of replacement characters aligned with *positions*.

    Returns:
        The assembled sequence string.
    """
    chars = list(base)
    for pos, char in zip(positions, combo):
        chars[pos] = char
    return "".join(chars)


def generate_all(
    template: SequenceTemplate,
    *,
    min_gc: float = 0.0,
    max_gc: float = 1.0,
    exclude_motifs: Optional[List[str]] = None,
    require_motifs: Optional[List[str]] = None,
    max_substitutions: Optional[int] = None,
) -> Iterator[str]:
    """Lazily yield every valid combinatorial variant of *template*.

    This function uses :pyfunc:`itertools.product` so sequences are
    produced one at a time without pre-allocating a full list.

    Args:
        template: The sequence template with rules.
        min_gc: Minimum GC content constraint.
        max_gc: Maximum GC content constraint.
        exclude_motifs: Motifs that must not appear.
        require_motifs: Motifs that must appear.
        max_substitutions: Max substitutions from the original template.

    Yields:
        Valid nucleotide sequences.
    """
    allowed_map = template.effective_allowed()
    total = estimate_total_combinations(allowed_map)
    logger.info("Estimated total combinations: %s", f"{total:,}")

    if total > MAX_SAFE_EXPANSION:
        logger.warning(
            "Combinatorial space (%s) exceeds safety threshold (%s). "
            "Consider using random_sample() instead.",
            f"{total:,}",
            f"{MAX_SAFE_EXPANSION:,}",
        )

    positions = sorted(allowed_map.keys())
    options = [sorted(allowed_map[p]) for p in positions]
    base = template.sequence.upper()
    original = base

    for combo in itertools.product(*options):
        seq = _build_sequence(base, positions, combo)
        if apply_all_constraints(
            seq,
            original=original,
            min_gc=min_gc,
            max_gc=max_gc,
            exclude_motifs=exclude_motifs,
            require_motifs=require_motifs,
            max_substitutions=max_substitutions,
        ):
            yield seq


def random_sample(
    template: SequenceTemplate,
    n: int,
    *,
    min_gc: float = 0.0,
    max_gc: float = 1.0,
    exclude_motifs: Optional[List[str]] = None,
    require_motifs: Optional[List[str]] = None,
    max_substitutions: Optional[int] = None,
    max_attempts_factor: int = 10,
    seed: Optional[int] = None,
) -> List[str]:
    """Return up to *n* unique random sequences from the combinatorial space.

    Does **not** enumerate the full space.  Instead it samples random
    combinations and filters.  A ``max_attempts_factor`` controls how
    many random draws are attempted before giving up (default 10×n).

    Args:
        template: The sequence template.
        n: Desired number of sequences.
        min_gc: Minimum GC content.
        max_gc: Maximum GC content.
        exclude_motifs: Motifs to exclude.
        require_motifs: Motifs required.
        max_substitutions: Max differences from original.
        max_attempts_factor: Multiplier for max attempts (attempts = n * factor).
        seed: Optional RNG seed for reproducibility.

    Returns:
        A list of unique valid sequences (may be shorter than *n*).
    """
    if seed is not None:
        random.seed(seed)

    allowed_map = template.effective_allowed()
    positions = sorted(allowed_map.keys())
    options = [sorted(allowed_map[p]) for p in positions]
    base = template.sequence.upper()
    original = base

    seen: set[str] = set()
    results: List[str] = []
    max_attempts = n * max_attempts_factor

    for _ in range(max_attempts):
        if len(results) >= n:
            break
        combo = tuple(random.choice(opts) for opts in options)
        seq = _build_sequence(base, positions, combo)
        if seq in seen:
            continue
        seen.add(seq)
        if apply_all_constraints(
            seq,
            original=original,
            min_gc=min_gc,
            max_gc=max_gc,
            exclude_motifs=exclude_motifs,
            require_motifs=require_motifs,
            max_substitutions=max_substitutions,
        ):
            results.append(seq)

    return results
