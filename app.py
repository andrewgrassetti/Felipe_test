"""NucleoCombi – Streamlit application for combinatorial nucleotide sequence design.

All business logic is delegated to the ``combinatorics`` and ``models``
packages.  This module is responsible only for the user interface.
"""

from __future__ import annotations

import logging
import sys
import os

# Ensure repo root is importable when Streamlit runs from the project dir.
sys.path.insert(0, os.path.dirname(__file__))

import streamlit as st

from combinatorics.constraints import gc_content
from combinatorics.generator import generate_all, random_sample, MAX_SAFE_EXPANSION
from combinatorics.utils import estimate_total_combinations, variable_positions
from exports.csv_export import to_csv
from exports.fasta_export import to_fasta
from models.sequence_model import (
    SequenceMode,
    SequenceTemplate,
    VariationRule,
)

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

# ──────────────────────────────────────────────────────────────────────
# Page config
# ──────────────────────────────────────────────────────────────────────
st.set_page_config(
    page_title="NucleoCombi",
    page_icon="🧬",
    layout="wide",
)

# ──────────────────────────────────────────────────────────────────────
# Sidebar – global inputs
# ──────────────────────────────────────────────────────────────────────
st.sidebar.title("🧬 NucleoCombi")
st.sidebar.markdown("Combinatorial nucleotide sequence designer")

mode_label = st.sidebar.radio("Sequence type", ["DNA", "RNA"], horizontal=True)
seq_mode = SequenceMode.DNA if mode_label == "DNA" else SequenceMode.RNA

base_seq = st.sidebar.text_input(
    "Base sequence template",
    value="ATGNNRATGC",
    help=(
        "Enter a nucleotide sequence. Use IUPAC ambiguity codes "
        "(N = any, R = A/G, Y = C/T, etc.) to mark variable positions."
    ),
).upper().strip()

st.sidebar.markdown("---")
st.sidebar.subheader("Global constraints")

min_gc, max_gc = st.sidebar.slider(
    "GC content range",
    0.0,
    1.0,
    (0.0, 1.0),
    step=0.05,
)

exclude_raw = st.sidebar.text_input(
    "Exclude motifs (comma-separated)",
    help="Sequences containing any of these sub-strings will be removed.",
)
exclude_motifs = [m.strip().upper() for m in exclude_raw.split(",") if m.strip()] or None

require_raw = st.sidebar.text_input(
    "Require motifs (comma-separated)",
    help="Only sequences containing ALL of these sub-strings will be kept.",
)
require_motifs = [m.strip().upper() for m in require_raw.split(",") if m.strip()] or None

max_subs = st.sidebar.number_input(
    "Max substitutions from template",
    min_value=0,
    value=0,
    help="0 = no limit applied.",
)
max_substitutions = max_subs if max_subs > 0 else None

# ──────────────────────────────────────────────────────────────────────
# Build template
# ──────────────────────────────────────────────────────────────────────
if not base_seq:
    st.warning("Please enter a base sequence in the sidebar.")
    st.stop()

# Initialise session-state list for dynamic rules
if "rules" not in st.session_state:
    st.session_state["rules"] = []

template = SequenceTemplate(
    sequence=base_seq,
    mode=seq_mode,
    rules=list(st.session_state["rules"]),
)

# ──────────────────────────────────────────────────────────────────────
# Main panel
# ──────────────────────────────────────────────────────────────────────
st.title("Combinatorial Sequence Designer")

# ── Variation Rule Builder ───────────────────────────────────────────
with st.expander("🔧 Variation Rule Builder", expanded=True):
    st.markdown(
        "Add explicit rules to override or extend the template's "
        "degeneracy at specific positions."
    )

    col_start, col_end, col_bases, col_add = st.columns([1, 1, 2, 1])
    with col_start:
        rule_start = st.number_input("Start pos (0-based)", min_value=0, max_value=max(len(base_seq) - 1, 0), value=0, key="rule_start")
    with col_end:
        rule_end = st.number_input("End pos (inclusive)", min_value=0, max_value=max(len(base_seq) - 1, 0), value=0, key="rule_end")
    with col_bases:
        valid_bases = "ATGC" if seq_mode == SequenceMode.DNA else "AUGC"
        chosen_bases = st.multiselect("Allowed bases", list(valid_bases), default=list(valid_bases), key="rule_bases")
    with col_add:
        st.write("")  # spacing
        if st.button("➕ Add rule"):
            if chosen_bases and rule_start <= rule_end < len(base_seq):
                new_rule = VariationRule.from_range(
                    rule_start, rule_end, frozenset(chosen_bases)
                )
                st.session_state["rules"].append(new_rule)
                st.rerun()
            else:
                st.error("Invalid rule: check positions and bases.")

    if st.session_state["rules"]:
        st.markdown("**Active rules:**")
        for i, r in enumerate(st.session_state["rules"]):
            bases_str = ",".join(sorted(set().union(*r.allowed.values())))
            st.text(f"  Rule {i + 1}: positions {r.positions[0]}–{r.positions[-1]}  →  [{bases_str}]")
        if st.button("🗑️ Clear all rules"):
            st.session_state["rules"] = []
            st.rerun()

# Rebuild template with current rules
template = SequenceTemplate(
    sequence=base_seq,
    mode=seq_mode,
    rules=list(st.session_state["rules"]),
)

# ── Unknown character warnings ───────────────────────────────────────
unknown_chars = template.find_unknown_characters()
if unknown_chars:
    details = ", ".join(
        f"**'{char}'** at position {pos}" for pos, char in unknown_chars
    )
    st.warning(
        f"⚠️ Unknown character(s) found in the template: {details}. "
        "These are not valid IUPAC nucleotide codes and will be treated "
        "as **fixed** (non-variable) at their respective positions. "
        "Valid IUPAC codes are: **A, T, G, C, R, Y, S, W, K, M, B, D, "
        "H, V, N** (DNA) or **A, U, G, C, R, Y, S, W, K, M, B, D, H, "
        "V, N** (RNA)."
    )

# ── Real-time stats ──────────────────────────────────────────────────
allowed_map = template.effective_allowed()
total_est = estimate_total_combinations(allowed_map)
var_pos = variable_positions(allowed_map)

col_a, col_b, col_c = st.columns(3)
col_a.metric("Template length", len(base_seq))
col_b.metric("Variable positions", len(var_pos))
col_c.metric("Estimated combinations", f"{total_est:,}")

if total_est > MAX_SAFE_EXPANSION:
    st.warning(
        f"⚠️ The combinatorial space ({total_est:,}) exceeds the safety "
        f"threshold ({MAX_SAFE_EXPANSION:,}).  Use **random sampling** to "
        "avoid memory issues."
    )

# ── Variable positions detail ────────────────────────────────────────
with st.expander("📍 Variable positions detail", expanded=False):
    st.markdown(
        "A **variable position** is any position in the template that "
        "can take more than one nucleotide value.  Variable positions "
        "arise from two sources:\n\n"
        "1. **IUPAC ambiguity codes** in the template (e.g. `N` = any "
        "base, `R` = A or G, `Y` = C or T, etc.).\n"
        "2. **Explicit variation rules** added via the Rule Builder "
        "above, which override the template character at the specified "
        "positions.\n\n"
        "To **add** variable positions, use IUPAC codes in your "
        "template or add rules in the Rule Builder.  To **remove** "
        "variability, replace the IUPAC code with a single base "
        "(A/T/G/C) or remove the corresponding rule."
    )
    if var_pos:
        rows = []
        for pos in var_pos:
            bases = sorted(allowed_map[pos])
            template_char = base_seq[pos] if pos < len(base_seq) else "?"
            rows.append(
                f"| {pos} | `{template_char}` | {', '.join(bases)} | {len(bases)} |"
            )
        table = (
            "| Position (0-based) | Template char | Allowed bases | # Options |\n"
            "|--------------------|---------------|---------------|-----------|\n"
            + "\n".join(rows)
        )
        st.markdown(table)
    else:
        st.info("No variable positions — every position resolves to a single base.")

# ── Generation controls ─────────────────────────────────────────────
st.markdown("---")
gen_mode = st.radio(
    "Generation mode",
    ["Full enumeration", "Random sample"],
    horizontal=True,
)

sample_n = 100
if gen_mode == "Random sample":
    sample_n = st.number_input("Number of samples", min_value=1, value=100)

preview_n = st.slider("Preview first N sequences", 5, 500, 20)

# ── Generate button ──────────────────────────────────────────────────
if st.button("🚀 Generate sequences"):
    with st.spinner("Generating…"):
        if gen_mode == "Full enumeration":
            if total_est > MAX_SAFE_EXPANSION:
                st.error("Combinatorial space too large for full enumeration. Use random sampling.")
                st.stop()
            sequences = list(generate_all(
                template,
                min_gc=min_gc,
                max_gc=max_gc,
                exclude_motifs=exclude_motifs,
                require_motifs=require_motifs,
                max_substitutions=max_substitutions,
            ))
        else:
            sequences = random_sample(
                template,
                n=int(sample_n),
                min_gc=min_gc,
                max_gc=max_gc,
                exclude_motifs=exclude_motifs,
                require_motifs=require_motifs,
                max_substitutions=max_substitutions,
            )

    st.session_state["sequences"] = sequences
    st.success(f"Generated {len(sequences):,} sequences.")

# ── Results display ──────────────────────────────────────────────────
if "sequences" in st.session_state and st.session_state["sequences"]:
    sequences = st.session_state["sequences"]

    with st.expander("📊 Summary statistics", expanded=True):
        gc_values = [gc_content(s) for s in sequences]
        lengths = [len(s) for s in sequences]
        col1, col2, col3 = st.columns(3)
        col1.metric("Total sequences", f"{len(sequences):,}")
        col2.metric("Unique sequences", f"{len(set(sequences)):,}")
        col3.metric("Sequence length", lengths[0] if lengths else 0)

        if gc_values:
            avg_gc = sum(gc_values) / len(gc_values)
            min_gc_v = min(gc_values)
            max_gc_v = max(gc_values)
            c1, c2, c3 = st.columns(3)
            c1.metric("Avg GC", f"{avg_gc:.2%}")
            c2.metric("Min GC", f"{min_gc_v:.2%}")
            c3.metric("Max GC", f"{max_gc_v:.2%}")

    with st.expander("🔍 Preview", expanded=True):
        st.code("\n".join(sequences[:preview_n]), language="text")

    with st.expander("💾 Export"):
        col_csv, col_fasta = st.columns(2)
        with col_csv:
            csv_data = to_csv(sequences)
            st.download_button(
                "⬇️ Download CSV",
                data=csv_data,
                file_name="sequences.csv",
                mime="text/csv",
            )
        with col_fasta:
            fasta_data = to_fasta(sequences)
            st.download_button(
                "⬇️ Download FASTA",
                data=fasta_data,
                file_name="sequences.fasta",
                mime="text/plain",
            )
