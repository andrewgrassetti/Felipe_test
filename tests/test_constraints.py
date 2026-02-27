"""Tests for the constraint functions."""

from __future__ import annotations

import sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

from combinatorics.constraints import (
    apply_all_constraints,
    contains_motif,
    count_substitutions,
    gc_content,
    passes_exclude_motifs,
    passes_gc_constraint,
    passes_max_substitutions,
    passes_require_motifs,
)


# ------------------------------------------------------------------
# GC content
# ------------------------------------------------------------------

class TestGCContent:
    """Tests for GC content calculation and constraints."""

    def test_gc_all_gc(self) -> None:
        assert gc_content("GGCC") == pytest.approx(1.0)

    def test_gc_no_gc(self) -> None:
        assert gc_content("AATT") == pytest.approx(0.0)

    def test_gc_half(self) -> None:
        assert gc_content("ATGC") == pytest.approx(0.5)

    def test_gc_empty(self) -> None:
        assert gc_content("") == pytest.approx(0.0)

    def test_passes_gc_constraint_within(self) -> None:
        assert passes_gc_constraint("ATGC", 0.4, 0.6) is True

    def test_passes_gc_constraint_outside(self) -> None:
        assert passes_gc_constraint("GGGG", 0.0, 0.5) is False


# ------------------------------------------------------------------
# Motif matching
# ------------------------------------------------------------------

class TestMotifs:
    """Tests for motif inclusion / exclusion constraints."""

    def test_contains_motif_present(self) -> None:
        assert contains_motif("ATGCATGC", "GCA") is True

    def test_contains_motif_absent(self) -> None:
        assert contains_motif("AAAA", "GC") is False

    def test_exclude_motifs(self) -> None:
        assert passes_exclude_motifs("ATGC", ["GGG"]) is True
        assert passes_exclude_motifs("ATGGGC", ["GGG"]) is False

    def test_require_motifs(self) -> None:
        assert passes_require_motifs("ATGC", ["ATG"]) is True
        assert passes_require_motifs("AAAA", ["ATG"]) is False

    def test_no_motifs_passes(self) -> None:
        assert passes_exclude_motifs("ATGC", None) is True
        assert passes_require_motifs("ATGC", None) is True


# ------------------------------------------------------------------
# Substitutions
# ------------------------------------------------------------------

class TestSubstitutions:
    """Tests for substitution counting."""

    def test_count_zero(self) -> None:
        assert count_substitutions("ATGC", "ATGC") == 0

    def test_count_all(self) -> None:
        assert count_substitutions("AAAA", "TTTT") == 4

    def test_passes_max(self) -> None:
        assert passes_max_substitutions("ATGC", "ATGC", 0) is True
        assert passes_max_substitutions("ATGC", "ATGG", 1) is True
        assert passes_max_substitutions("ATGC", "TTTT", 2) is False

    def test_length_mismatch_raises(self) -> None:
        with pytest.raises(ValueError):
            count_substitutions("AT", "ATG")


# ------------------------------------------------------------------
# Composite constraint
# ------------------------------------------------------------------

class TestComposite:
    """Tests for the combined constraint checker."""

    def test_all_pass(self) -> None:
        assert apply_all_constraints(
            "ATGC",
            min_gc=0.4,
            max_gc=0.6,
            exclude_motifs=["GGG"],
            require_motifs=["ATG"],
        ) is True

    def test_gc_fail(self) -> None:
        assert apply_all_constraints("GGGG", min_gc=0.0, max_gc=0.5) is False

    def test_exclude_fail(self) -> None:
        assert apply_all_constraints("AGGGC", exclude_motifs=["GGG"]) is False

    def test_require_fail(self) -> None:
        assert apply_all_constraints("AAAA", require_motifs=["GC"]) is False
