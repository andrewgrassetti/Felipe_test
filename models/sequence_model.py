"""Data models for nucleotide sequence templates and variation rules."""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from enum import Enum
from typing import Dict, FrozenSet, List, Optional, Set, Tuple

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# IUPAC degeneracy codes
# ---------------------------------------------------------------------------

DNA_BASES: FrozenSet[str] = frozenset("ATGC")
RNA_BASES: FrozenSet[str] = frozenset("AUGC")

IUPAC_DNA: Dict[str, FrozenSet[str]] = {
    "A": frozenset("A"),
    "T": frozenset("T"),
    "G": frozenset("G"),
    "C": frozenset("C"),
    "R": frozenset("AG"),
    "Y": frozenset("CT"),
    "S": frozenset("GC"),
    "W": frozenset("AT"),
    "K": frozenset("GT"),
    "M": frozenset("AC"),
    "B": frozenset("CGT"),
    "D": frozenset("AGT"),
    "H": frozenset("ACT"),
    "V": frozenset("ACG"),
    "N": frozenset("ATGC"),
}

IUPAC_RNA: Dict[str, FrozenSet[str]] = {
    "A": frozenset("A"),
    "U": frozenset("U"),
    "G": frozenset("G"),
    "C": frozenset("C"),
    "R": frozenset("AG"),
    "Y": frozenset("CU"),
    "S": frozenset("GC"),
    "W": frozenset("AU"),
    "K": frozenset("GU"),
    "M": frozenset("AC"),
    "B": frozenset("CGU"),
    "D": frozenset("AGU"),
    "H": frozenset("ACU"),
    "V": frozenset("ACG"),
    "N": frozenset("AUGC"),
}


class SequenceMode(str, Enum):
    """Nucleic acid type."""

    DNA = "DNA"
    RNA = "RNA"


@dataclass
class VariationRule:
    """Defines allowed nucleotides at one or more positions.

    Attributes:
        positions: Sorted tuple of 0-based indices to vary.
        allowed: Mapping from position index to the set of allowed bases.
    """

    positions: Tuple[int, ...]
    allowed: Dict[int, FrozenSet[str]]

    # ------------------------------------------------------------------
    # Construction helpers
    # ------------------------------------------------------------------

    @classmethod
    def from_range(
        cls,
        start: int,
        end: int,
        bases: FrozenSet[str],
    ) -> "VariationRule":
        """Create a rule that applies the *same* allowed set to a range.

        Args:
            start: Inclusive start index (0-based).
            end: Inclusive end index (0-based).
            bases: Allowed nucleotides at every position in the range.

        Returns:
            A new ``VariationRule``.
        """
        positions = tuple(range(start, end + 1))
        allowed = {pos: bases for pos in positions}
        return cls(positions=positions, allowed=allowed)

    @classmethod
    def from_position(
        cls,
        position: int,
        bases: FrozenSet[str],
    ) -> "VariationRule":
        """Create a rule for a single position.

        Args:
            position: 0-based index.
            bases: Allowed nucleotides.

        Returns:
            A new ``VariationRule``.
        """
        return cls(positions=(position,), allowed={position: bases})

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------

    def degeneracy(self) -> int:
        """Return the total number of combinations this rule contributes."""
        count = 1
        for pos in self.positions:
            count *= len(self.allowed[pos])
        return count


@dataclass
class SequenceTemplate:
    """Represents a base sequence with optional symbolic placeholders.

    Attributes:
        sequence: The raw template string (may include IUPAC codes).
        mode: DNA or RNA.
        rules: Explicit variation rules applied on top of the template.
        fixed_positions: Positions that must remain unchanged.
    """

    sequence: str
    mode: SequenceMode = SequenceMode.DNA
    rules: List[VariationRule] = field(default_factory=list)
    fixed_positions: Set[int] = field(default_factory=set)

    # ------------------------------------------------------------------
    # Derived helpers
    # ------------------------------------------------------------------

    @property
    def length(self) -> int:
        """Sequence length."""
        return len(self.sequence)

    @property
    def iupac_map(self) -> Dict[str, FrozenSet[str]]:
        """Return the appropriate IUPAC mapping for the current mode."""
        return IUPAC_DNA if self.mode == SequenceMode.DNA else IUPAC_RNA

    def find_unknown_characters(self) -> List[Tuple[int, str]]:
        """Return a list of ``(position, character)`` pairs for characters
        in the template that are not recognised IUPAC codes.

        Returns:
            Pairs of 0-based index and the unknown character.
        """
        iupac = self.iupac_map
        return [
            (idx, char)
            for idx, char in enumerate(self.sequence.upper())
            if char not in iupac and idx not in self.fixed_positions
        ]

    def effective_allowed(self) -> Dict[int, FrozenSet[str]]:
        """Compute the effective allowed bases at every position.

        Merges IUPAC degeneracy from the template string with explicit
        ``VariationRule`` objects, respecting ``fixed_positions``.

        Returns:
            Mapping from position index to a frozenset of allowed bases.
        """
        iupac = self.iupac_map
        result: Dict[int, FrozenSet[str]] = {}

        for idx, char in enumerate(self.sequence.upper()):
            if idx in self.fixed_positions:
                result[idx] = frozenset(char)
            elif char in iupac:
                result[idx] = iupac[char]
            else:
                logger.warning(
                    "Unknown character '%s' at position %d; treating as fixed.",
                    char,
                    idx,
                )
                result[idx] = frozenset(char)

        # Layer explicit rules (override template degeneracy)
        for rule in self.rules:
            for pos in rule.positions:
                if pos in self.fixed_positions:
                    continue
                if 0 <= pos < self.length:
                    result[pos] = rule.allowed[pos]

        return result
