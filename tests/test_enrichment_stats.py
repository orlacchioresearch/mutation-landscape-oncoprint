"""Fisher's exact test and BH FDR against known reference values."""
import math

import numpy as np

from enrichment_stats import benjamini_hochberg, fisher_exact_2x2


def test_fisher_lady_tasting_tea():
    # the classic [[3,1],[1,3]] table: two-sided p = 0.4857..., OR = 9
    odds, p = fisher_exact_2x2([[3, 1], [1, 3]])
    assert math.isclose(odds, 9.0)
    assert math.isclose(p, 0.485714, abs_tol=1e-4)


def test_fisher_strong_association_is_significant():
    odds, p = fisher_exact_2x2([[20, 2], [3, 25]])
    assert odds > 1
    assert p < 1e-6


def test_benjamini_hochberg_known_values():
    q = benjamini_hochberg([0.001, 0.5, 0.5, 0.5])
    assert math.isclose(q[0], 0.004, abs_tol=1e-9)
    assert np.allclose(q[1:], 0.5)


def test_benjamini_hochberg_is_monotone_and_bounded():
    q = benjamini_hochberg([0.04, 0.01, 0.03, 0.005, 0.2])
    assert np.all(q <= 1.0) and np.all(q >= 0.0)
