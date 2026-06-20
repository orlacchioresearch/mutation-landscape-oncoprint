"""Oncoprint visualization of a gene-by-sample mutation matrix.

Genes are ordered by mutation frequency (most frequent at the top) and samples
are ordered by a memo-sort (the cBioPortal "waterfall" ordering) so the
characteristic staircase pattern emerges. Tiles are colored by variant type.
"""
from __future__ import annotations

from typing import List

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

try:
    from .mutations import binary_matrix, gene_frequencies
except ImportError:
    from mutations import binary_matrix, gene_frequencies

VARIANT_COLORS = {
    "Missense": "#2E7D32",
    "Nonsense": "#111111",
    "Frameshift": "#E67E22",
    "Splice": "#8E44AD",
    "In-frame indel": "#2980B9",
}
WILD_TYPE_COLOR = "#E8E8E8"


def memo_sort_order(matrix: pd.DataFrame, gene_order: List[str]) -> List[str]:
    """Order samples so mutations in the most-frequent genes cluster left.

    Each sample gets a binary score with the top gene as the most significant
    bit; sorting by that score descending produces the oncoprint staircase.
    """
    b = binary_matrix(matrix).loc[gene_order]
    n_genes = len(gene_order)
    weights = 2.0 ** np.arange(n_genes - 1, -1, -1)        # top gene = MSB
    scores = (b.T.to_numpy(float) * weights).sum(axis=1)
    samples = list(matrix.columns)
    return [s for _, s in sorted(zip(-scores, samples))]


def draw_oncoprint(matrix: pd.DataFrame, output_path, top_n: int = None) -> None:
    """Render and save the oncoprint figure."""
    freq = gene_frequencies(matrix)
    if top_n:
        freq = freq.head(top_n)
    gene_order = list(freq["gene"])
    sample_order = memo_sort_order(matrix, gene_order)

    sub = matrix.loc[gene_order, sample_order]
    n_genes, n_samples = sub.shape

    fig, ax = plt.subplots(figsize=(max(8, n_samples * 0.12), max(4, n_genes * 0.45)))
    ax.add_patch(plt.Rectangle((0, 0), n_samples, n_genes, color=WILD_TYPE_COLOR,
                               zorder=0))
    for gi, gene in enumerate(gene_order):
        y = n_genes - 1 - gi
        for si, samp in enumerate(sample_order):
            v = sub.iloc[gi, si]
            if v:
                ax.add_patch(plt.Rectangle((si + 0.05, y + 0.15), 0.9, 0.7,
                             color=VARIANT_COLORS.get(v, "#777777"), zorder=2))

    ax.set_xlim(0, n_samples)
    ax.set_ylim(0, n_genes)
    ax.set_yticks(np.arange(n_genes) + 0.5)
    ax.set_yticklabels([f"{g}  ({freq.loc[freq.gene == g, 'frequency'].iloc[0] * 100:.0f}%)"
                        for g in reversed(gene_order)])
    ax.set_xticks([])
    ax.set_xlabel(f"{n_samples} samples (memo-sorted)")
    ax.set_title("Oncoprint — mutation landscape (synthetic cohort)")
    legend = [Patch(facecolor=c, label=t) for t, c in VARIANT_COLORS.items()]
    ax.legend(handles=legend, bbox_to_anchor=(1.01, 1), loc="upper left",
              fontsize=8, title="Variant")
    fig.tight_layout()
    fig.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
