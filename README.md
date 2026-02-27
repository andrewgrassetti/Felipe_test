# NucleoCombi 🧬

A user-friendly graphical application for **combinatorial nucleotide sequence design**, built with [Streamlit](https://streamlit.io/).

NucleoCombi lets you define sequence templates, specify variation rules, apply constraints, and export high-throughput combinatorial libraries — all from an intuitive web UI.

---

## Features

- **Sequence templates** with IUPAC ambiguity codes (N, R, Y, S, W, K, M, B, D, H, V)
- **DNA / RNA** mode toggle
- **Position-based variation rules** — override or extend degeneracy at any position range
- **Constraints** — GC content range, exclude/require motifs, max substitutions
- **Real-time** combination count estimate
- **Full enumeration** or **random sampling** (safe for large spaces)
- **Export** to CSV and FASTA
- **Summary statistics** — total sequences, unique count, GC distribution

---

## Repository Structure

```
.
├── app.py                  # Streamlit UI (no business logic)
├── requirements.txt
├── README.md
│
├── combinatorics/
│   ├── __init__.py
│   ├── generator.py        # Core combinatorial generator (iterators)
│   ├── constraints.py      # GC, motif, substitution constraints
│   ├── rules.py            # Rule building & IUPAC expansion
│   └── utils.py            # Estimation & helpers
│
├── models/
│   ├── __init__.py
│   └── sequence_model.py   # SequenceTemplate, VariationRule dataclasses
│
├── exports/
│   ├── __init__.py
│   ├── csv_export.py       # CSV export
│   └── fasta_export.py     # FASTA export
│
└── tests/
    ├── __init__.py
    ├── test_generator.py   # Generator & rule tests
    └── test_constraints.py # Constraint tests
```

---

## Installation

```bash
# Clone the repository
git clone https://github.com/andrewgrassetti/Felipe_test.git
cd Felipe_test

# (Optional) create a virtual environment
python -m venv venv && source venv/bin/activate

# Install dependencies
pip install -r requirements.txt
```

---

## Usage

### Launch the Streamlit app

```bash
streamlit run app.py
```

The application opens in your browser at `http://localhost:8501`.

### Sidebar

1. Choose **DNA** or **RNA** mode.
2. Enter a **base sequence template** using IUPAC codes (e.g. `ATGNNRATGC`).
3. Set **global constraints**: GC range, excluded motifs, required motifs, max substitutions.

### Main Panel

1. Use the **Variation Rule Builder** to add position-specific rules.
2. Review the real-time **combination estimate**.
3. Choose **Full enumeration** or **Random sample**.
4. Click **Generate sequences**.
5. Inspect **Summary statistics** and **Preview**.
6. **Export** to CSV or FASTA.

---

## Example Workflow

1. Set template to `ATGNNNGATC` (3 degenerate positions → 64 combinations).
2. Constrain GC content to 40–60 %.
3. Exclude the motif `GGG`.
4. Click **Generate** → receive filtered library.
5. Download as FASTA for downstream analysis.

---

## Running Tests

```bash
python -m pytest tests/ -v
```

---

## Architecture & Extensibility

The codebase is designed for clean separation of concerns:

| Layer | Responsibility |
|-------|---------------|
| `models/` | Data structures (dataclasses, enums) |
| `combinatorics/` | Pure-logic engine (rules, constraints, generation) |
| `exports/` | Output formatting (CSV, FASTA) |
| `app.py` | UI only — delegates all logic to the engine |

The architecture is prepared for future extensions such as:

- Codon-level manipulation
- Amino acid translation
- Mutation libraries (k-mutants)
- Parallelised generation
- Plug-in constraint modules

---

## Screenshots

*Screenshots will be added after deployment.*

---

## License

This project is provided as-is for research and educational purposes.