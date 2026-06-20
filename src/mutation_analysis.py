"""End-to-end mutation-landscape analysis of the synthetic cohort.

Summarizes per-gene frequencies, per-sample mutation burden, and the variant-type
mix; tests pairwise co-occurrence / mutual exclusivity (Fisher + BH); and renders
an oncoprint.
"""
from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

try:
    from .mutations import (gene_frequencies, load_mutation_matrix,
                            sample_mutation_burden, variant_type_distribution)
    from .cooccurrence import pairwise_cooccurrence
    from .oncoprint import draw_oncoprint
except ImportError:
    from mutations import (gene_frequencies, load_mutation_matrix,
                           sample_mutation_burden, variant_type_distribution)
    from cooccurrence import pairwise_cooccurrence
    from oncoprint import draw_oncoprint

logger = logging.getLogger(__name__)

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "mutation_matrix.csv"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    RESULTS.mkdir(exist_ok=True)
    FIGURES.mkdir(exist_ok=True)

    matrix = load_mutation_matrix(DATA)
    logger.info("Loaded %d genes x %d samples", *matrix.shape)

    freq = gene_frequencies(matrix)
    freq.to_csv(RESULTS / "gene_frequencies.csv", index=False)
    sample_mutation_burden(matrix).to_csv(RESULTS / "sample_burden.csv", index=False)
    variant_type_distribution(matrix).to_csv(RESULTS / "variant_types.csv", index=False)

    pairs = pairwise_cooccurrence(matrix)
    pairs.to_csv(RESULTS / "cooccurrence.csv", index=False)

    draw_oncoprint(matrix, FIGURES / "oncoprint.png")
    logger.info("Saved oncoprint to %s", FIGURES / "oncoprint.png")

    print("\nTop mutated genes:")
    print(freq.head(8).to_string(index=False))
    sig = pairs[pairs["q_value"] < 0.10]
    print(f"\nSignificant gene pairs (q < 0.10): {len(sig)}")
    if not sig.empty:
        print(sig[["gene_a", "gene_b", "both", "odds_ratio", "p_value",
                   "q_value", "direction"]].to_string(index=False))


if __name__ == "__main__":
    main()
