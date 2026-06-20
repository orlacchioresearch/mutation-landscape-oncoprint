"""Pairwise mutation co-occurrence / mutual-exclusivity testing.

For every gene pair the 2x2 table of mutated/wild-type status across samples is
tested with Fisher's exact test. An odds ratio > 1 indicates co-occurrence,
< 1 mutual exclusivity. P-values are FDR-adjusted (Benjamini-Hochberg) across all
tested pairs.
"""
from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd

try:
    from .enrichment_stats import benjamini_hochberg, fisher_exact_2x2
    from .mutations import binary_matrix
except ImportError:
    from enrichment_stats import benjamini_hochberg, fisher_exact_2x2
    from mutations import binary_matrix


def pairwise_cooccurrence(matrix: pd.DataFrame, min_mutated: int = 3) -> pd.DataFrame:
    """Fisher test of co-occurrence for each gene pair with enough events.

    Genes mutated in fewer than ``min_mutated`` samples are skipped (too sparse
    to test). Returns a table with the 2x2 counts, odds ratio, p-value, BH
    q-value, and the called direction.
    """
    b = binary_matrix(matrix)
    genes = [g for g in b.index if b.loc[g].sum() >= min_mutated]
    rows = []
    for g1, g2 in combinations(genes, 2):
        m1 = b.loc[g1].to_numpy(bool)
        m2 = b.loc[g2].to_numpy(bool)
        both = int(np.sum(m1 & m2))
        only1 = int(np.sum(m1 & ~m2))
        only2 = int(np.sum(~m1 & m2))
        neither = int(np.sum(~m1 & ~m2))
        odds, p = fisher_exact_2x2([[both, only1], [only2, neither]])
        rows.append({"gene_a": g1, "gene_b": g2, "both": both, "a_only": only1,
                     "b_only": only2, "neither": neither, "odds_ratio": odds,
                     "p_value": p})
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["q_value"] = benjamini_hochberg(out["p_value"].to_numpy())
    out["direction"] = np.where(out["odds_ratio"] > 1, "co-occurrence",
                                "mutual exclusivity")
    return out.sort_values("p_value").reset_index(drop=True)
