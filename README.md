# Mutation Landscape & Oncoprint

[![Python](https://img.shields.io/badge/python-3.10%2B-blue.svg)](#)
[![Deps](https://img.shields.io/badge/deps-numpy%20%7C%20pandas%20%7C%20matplotlib-informational)](#)
[![Tests](https://github.com/orlacchioresearch/mutation-landscape-oncoprint/actions/workflows/tests.yml/badge.svg)](https://github.com/orlacchioresearch/mutation-landscape-oncoprint/actions/workflows/tests.yml)

Summarize a cohort's somatic mutations, test gene-pair **co-occurrence /
mutual exclusivity**, and draw an **oncoprint** — implemented from scratch in
NumPy/pandas on a synthetic, NSCLC-flavored cohort.

> **Scope.** All data is synthetic and clearly labelled as such. A portfolio /
> demonstration project, not a clinical interpretation pipeline. Real work would
> use MAF-level data and tools such as `maftools` / cBioPortal.

## What it does

**Cohort summary (`src/mutations.py`)** Per-gene mutation frequency, per-sample mutation burden (a panel-TMB
surrogate), and the overall variant-type mix from a gene-by-sample matrix.

**Co-occurrence / exclusivity (`src/cooccurrence.py`)** Every gene pair's mutated/wild-type 2×2 table is tested with **Fisher's exact
test** (odds ratio > 1 = co-occurrence, < 1 = mutual exclusivity), with
Benjamini-Hochberg FDR across all pairs. Fisher and BH are implemented from
scratch in `src/enrichment_stats.py` (no SciPy).

**Oncoprint (`src/oncoprint.py`)** Genes ordered by frequency, samples ordered by a **memo-sort** (the cBioPortal
waterfall ordering) so the staircase pattern emerges, tiles colored by variant
type.

## Quickstart

```bash
python -m venv .venv && source .venv/bin/activate    # Windows: .venv\Scripts\activate
pip install -r requirements.txt

python data/generate_mutations.py    # (re)build the synthetic cohort
python -m src.mutation_analysis       # or: python src/mutation_analysis.py
                                      # -> results/ + figures/oncoprint.png

pip install -r requirements-dev.txt && python -m pytest -q   # run the tests
```

## Example results (bundled synthetic data)

A 100-sample, 12-gene cohort generated with mutually exclusive drivers
(KRAS/EGFR/ALK/BRAF) and KRAS-associated STK11/KEAP1 co-mutation:

| Gene  | Frequency |
| ----- | --------- |
| TP53  | 44%       |
| KRAS  | 29%       |
| KEAP1 | 19%       |
| STK11 | 17%       |
| EGFR  | 15%       |

The co-occurrence test recovers the planted **KRAS + STK11** association
(odds ratio ≈ 6.6, p ≈ 9 × 10⁻⁴, q ≈ 0.06) — exactly the kind of KRAS/STK11
co-mutation seen in real NSCLC.

## Figures

![Oncoprint](figures/oncoprint.png)

## Repository structure

```text
├── README.md
├── requirements.txt / requirements-dev.txt   <- pinned dependencies
├── data/
│   ├── mutation_matrix.csv                    <- gene-by-sample variant matrix
│   └── generate_mutations.py                  <- deterministic cohort generator
├── src/
│   ├── mutations.py                            <- frequencies, burden, type mix
│   ├── cooccurrence.py                          <- pairwise Fisher + BH
│   ├── enrichment_stats.py                      <- Fisher exact / BH (no SciPy)
│   ├── oncoprint.py                             <- memo-sort + oncoprint figure
│   └── mutation_analysis.py                     <- end-to-end pipeline + main()
├── tests/                                      <- pytest unit + integration tests
├── figures/                                    <- generated oncoprint
└── results/                                    <- generated summary tables
```

## Notes & limitations

- Co-occurrence testing is exploratory and multiplicity-heavy; the BH q-values
  matter, and small cohorts have limited power for exclusivity calls.
- One alteration per gene per sample is modeled; real data has multi-hit genes,
  copy-number events, and VAF that this demo omits.
- The oncoprint is a static figure; interactive exploration (cBioPortal) is the
  production tool.
