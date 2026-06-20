"""Load and summarize a gene-by-sample mutation matrix (NumPy/pandas).

The matrix has one row per gene and one column per sample; a cell is empty for
wild-type or holds a variant classification string (e.g. "Missense") for a
mutated gene. These helpers give per-gene mutation frequencies, per-sample
mutation counts (a panel TMB surrogate), and the overall variant-type mix.
"""
from __future__ import annotations

import pandas as pd


def load_mutation_matrix(path) -> pd.DataFrame:
    """Read a gene-by-sample matrix; empty cells become '' (wild-type)."""
    df = pd.read_csv(path, index_col=0, keep_default_na=False, dtype=str)
    return df.fillna("")


def binary_matrix(matrix: pd.DataFrame) -> pd.DataFrame:
    """Boolean mutated/not-mutated matrix (True where a variant is present)."""
    return matrix.apply(lambda col: col.str.len() > 0)


def gene_frequencies(matrix: pd.DataFrame) -> pd.DataFrame:
    """Per-gene mutation count and frequency, sorted high to low."""
    b = binary_matrix(matrix)
    n_samples = matrix.shape[1]
    freq = pd.DataFrame({
        "gene": matrix.index,
        "n_mutated": b.sum(axis=1).values,
        "frequency": (b.sum(axis=1) / n_samples).values,
    })
    return freq.sort_values("frequency", ascending=False).reset_index(drop=True)


def sample_mutation_burden(matrix: pd.DataFrame) -> pd.DataFrame:
    """Per-sample number of mutated genes in the panel (TMB surrogate)."""
    b = binary_matrix(matrix)
    return pd.DataFrame({
        "sample_id": matrix.columns,
        "n_mutations": b.sum(axis=0).values,
    }).sort_values("n_mutations", ascending=False).reset_index(drop=True)


def variant_type_distribution(matrix: pd.DataFrame) -> pd.DataFrame:
    """Overall count of each variant classification across the cohort."""
    values = matrix.values.ravel()
    types = [v for v in values if v]
    counts = pd.Series(types).value_counts()
    return pd.DataFrame({"variant_type": counts.index, "count": counts.values})
