"""Variation rules: helpers for building and composing combinatorial rules."""

from __future__ import annotations

import logging
from typing import Dict, FrozenSet, List

from models.sequence_model import (
    IUPAC_DNA,
    IUPAC_RNA,
    SequenceMode,
    SequenceTemplate,
    VariationRule,
)

logger = logging.getLogger(__name__)


def expand_iupac_symbol(
    symbol: str,
    mode: SequenceMode = SequenceMode.DNA,
) -> FrozenSet[str]:
    """Expand an IUPAC ambiguity code into its constituent bases.

    Args:
        symbol: Single-character IUPAC code (e.g. ``'N'``, ``'R'``).
        mode: DNA or RNA.

    Returns:
        A frozenset of the allowed nucleotides.

    Raises:
        ValueError: If the symbol is not recognised.
    """
    iupac = IUPAC_DNA if mode == SequenceMode.DNA else IUPAC_RNA
    upper = symbol.upper()
    if upper not in iupac:
        raise ValueError(f"Unknown IUPAC symbol: {symbol!r}")
    return iupac[upper]


def build_rules_from_template(
    template: SequenceTemplate,
) -> Dict[int, FrozenSet[str]]:
    """Return effective per-position allowed bases from a template.

    This is a convenience wrapper around
    :pymethod:`SequenceTemplate.effective_allowed`.

    Args:
        template: The sequence template.

    Returns:
        Mapping of position -> allowed bases.
    """
    return template.effective_allowed()


def merge_rules(rules: List[VariationRule]) -> Dict[int, FrozenSet[str]]:
    """Merge multiple ``VariationRule`` objects into a single mapping.

    When the same position appears in more than one rule the **last**
    rule wins (override semantics).

    Args:
        rules: Ordered list of rules.

    Returns:
        Position -> allowed bases mapping.
    """
    merged: Dict[int, FrozenSet[str]] = {}
    for rule in rules:
        for pos in rule.positions:
            merged[pos] = rule.allowed[pos]
    return merged
