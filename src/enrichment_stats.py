"""Fisher's exact test and Benjamini-Hochberg FDR (standard library + NumPy).

Used to test pairwise mutation co-occurrence / mutual exclusivity without a
SciPy dependency. The two-sided Fisher p-value sums exact hypergeometric tail
probabilities; ``benjamini_hochberg`` gives monotone step-up q-values.
"""
from __future__ import annotations

from math import comb
from typing import Sequence, Tuple

import numpy as np


def fisher_exact_2x2(table) -> Tuple[float, float]:
    """Two-sided Fisher's exact test for [[a, b], [c, d]].

    Returns (odds_ratio, p_value) with odds_ratio = (a*d)/(b*c), matching
    scipy.stats.fisher_exact. The p-value sums probabilities of all tables with
    the observed margins that are no more likely than the observed one.
    """
    (a, b), (c, d) = table
    a, b, c, d = int(a), int(b), int(c), int(d)
    n = a + b + c + d
    row1, row2, col1 = a + b, c + d, a + c
    if n == 0 or row1 == 0 or row2 == 0 or col1 == 0 or (b + d) == 0:
        return float("nan"), 1.0
    denom = comb(n, col1)

    def pmf(k: int) -> float:
        return comb(row1, k) * comb(row2, col1 - k) / denom

    lo, hi = max(0, col1 - row2), min(col1, row1)
    p_obs = pmf(a)
    pvalue = sum(pmf(k) for k in range(lo, hi + 1) if pmf(k) <= p_obs * (1.0 + 1e-7))
    odds_ratio = float("inf") if (b * c) == 0 else (a * d) / (b * c)
    return float(odds_ratio), float(min(pvalue, 1.0))


def benjamini_hochberg(pvalues: Sequence[float]) -> np.ndarray:
    """Benjamini-Hochberg FDR-adjusted q-values (step-up, monotone)."""
    p = np.asarray(pvalues, dtype=float)
    n = p.size
    if n == 0:
        return np.array([])
    order = np.argsort(p)
    q = np.empty(n)
    running_min = 1.0
    for i in range(n - 1, -1, -1):
        rank = i + 1
        running_min = min(running_min, p[order[i]] * n / rank)
        q[order[i]] = running_min
    return np.minimum(q, 1.0)
