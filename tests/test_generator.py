"""Tests for the combinatorial sequence generator."""

from __future__ import annotations

import sys
import os

# Ensure repo root is on the path so imports resolve correctly.
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

from combinatorics.generator import generate_all, random_sample
from combinatorics.rules import expand_iupac_symbol
from combinatorics.utils import estimate_total_combinations
from models.sequence_model import (
    SequenceMode,
    SequenceTemplate,
    VariationRule,
)


# ------------------------------------------------------------------
# IUPAC expansion
# ------------------------------------------------------------------

class TestIUPACExpansion:
    """Tests for IUPAC degeneracy symbol expansion."""

    def test_expand_n_dna(self) -> None:
        result = expand_iupac_symbol("N", SequenceMode.DNA)
        assert result == frozenset("ATGC")

    def test_expand_r_dna(self) -> None:
        result = expand_iupac_symbol("R", SequenceMode.DNA)
        assert result == frozenset("AG")

    def test_expand_y_dna(self) -> None:
        result = expand_iupac_symbol("Y", SequenceMode.DNA)
        assert result == frozenset("CT")

    def test_expand_n_rna(self) -> None:
        result = expand_iupac_symbol("N", SequenceMode.RNA)
        assert result == frozenset("AUGC")

    def test_expand_unknown_raises(self) -> None:
        with pytest.raises(ValueError):
            expand_iupac_symbol("Z")


# ------------------------------------------------------------------
# Position-based variation
# ------------------------------------------------------------------

class TestPositionVariation:
    """Tests for position-based combinatorial variation."""

    def test_single_position_variation(self) -> None:
        """Vary a single position -> 4 sequences for N."""
        tmpl = SequenceTemplate(sequence="AANGA")
        seqs = list(generate_all(tmpl))
        # Position 2 is N -> 4 variants; rest are fixed
        assert len(seqs) == 4
        assert all(len(s) == 5 for s in seqs)
        assert all(s[0] == "A" and s[1] == "A" and s[3] == "G" and s[4] == "A" for s in seqs)

    def test_two_degenerate_positions(self) -> None:
        """Two N positions -> 16 sequences."""
        tmpl = SequenceTemplate(sequence="ANA")
        # Position 1 = N (4), positions 0 and 2 are A (1 each)
        seqs = list(generate_all(tmpl))
        assert len(seqs) == 4

        tmpl2 = SequenceTemplate(sequence="NAN")
        seqs2 = list(generate_all(tmpl2))
        assert len(seqs2) == 16  # 4 * 4

    def test_explicit_rule_overrides_template(self) -> None:
        """An explicit VariationRule overrides the template character."""
        rule = VariationRule.from_position(0, frozenset("AG"))
        tmpl = SequenceTemplate(sequence="CATG", rules=[rule])
        seqs = list(generate_all(tmpl))
        # Position 0 now has 2 options instead of 1
        assert len(seqs) == 2
        starts = {s[0] for s in seqs}
        assert starts == {"A", "G"}

    def test_range_rule(self) -> None:
        """Range rule applies to multiple positions."""
        rule = VariationRule.from_range(1, 2, frozenset("AC"))
        tmpl = SequenceTemplate(sequence="GATG", rules=[rule])
        seqs = list(generate_all(tmpl))
        # Positions 1-2 each have 2 options -> 4 combos
        assert len(seqs) == 4

    def test_fixed_positions_respected(self) -> None:
        """Fixed positions override even N in template."""
        tmpl = SequenceTemplate(
            sequence="NNN",
            fixed_positions={0, 2},
        )
        seqs = list(generate_all(tmpl))
        # Only position 1 varies (4), positions 0 and 2 are fixed to 'N'
        assert len(seqs) == 4


# ------------------------------------------------------------------
# Estimate total combinations
# ------------------------------------------------------------------

class TestEstimate:
    """Tests for combination count estimation."""

    def test_estimate_simple(self) -> None:
        tmpl = SequenceTemplate(sequence="NNN")
        allowed = tmpl.effective_allowed()
        assert estimate_total_combinations(allowed) == 64  # 4^3

    def test_estimate_mixed(self) -> None:
        tmpl = SequenceTemplate(sequence="ANR")
        allowed = tmpl.effective_allowed()
        # A=1, N=4, R=2 -> 8
        assert estimate_total_combinations(allowed) == 8


# ------------------------------------------------------------------
# Sampling
# ------------------------------------------------------------------

class TestSampling:
    """Tests for random sampling."""

    def test_sample_returns_unique(self) -> None:
        tmpl = SequenceTemplate(sequence="NNNN")
        results = random_sample(tmpl, n=10, seed=42)
        assert len(results) == len(set(results))

    def test_sample_respects_n(self) -> None:
        tmpl = SequenceTemplate(sequence="NNNN")  # 256 total
        results = random_sample(tmpl, n=5, seed=42)
        assert len(results) == 5

    def test_sample_with_constraints(self) -> None:
        tmpl = SequenceTemplate(sequence="NNNN")
        results = random_sample(
            tmpl,
            n=50,
            min_gc=0.5,
            max_gc=0.5,
            seed=42,
        )
        # All returned sequences must have exactly 50% GC
        for seq in results:
            gc = sum(1 for c in seq if c in "GC") / len(seq)
            assert gc == pytest.approx(0.5)


# ------------------------------------------------------------------
# RNA mode
# ------------------------------------------------------------------

class TestRNAMode:
    """Tests for RNA mode."""

    def test_rna_uses_u(self) -> None:
        tmpl = SequenceTemplate(sequence="ANU", mode=SequenceMode.RNA)
        seqs = list(generate_all(tmpl))
        assert len(seqs) == 4
        # All should contain U where appropriate, never T
        bases_at_1 = {s[1] for s in seqs}
        assert bases_at_1 == {"A", "U", "G", "C"}
