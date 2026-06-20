"""Tests for mutation summaries, co-occurrence calls, and oncoprint ordering."""
import tempfile
from pathlib import Path

import pandas as pd

from mutations import (gene_frequencies, sample_mutation_burden,
                       variant_type_distribution)
from cooccurrence import pairwise_cooccurrence
from oncoprint import draw_oncoprint, memo_sort_order


def _matrix(data):
    # data maps sample -> {gene: variant}; DataFrame(dict-of-dicts) yields
    # genes as rows and samples as columns, which is the matrix layout we want.
    df = pd.DataFrame(data)
    df.index.name = "gene"
    return df


# genes x samples (S1..S4); "" = wild-type
M = _matrix({
    "S1": {"G1": "Missense", "G2": "", "G3": "Nonsense"},
    "S2": {"G1": "Missense", "G2": "Frameshift", "G3": ""},
    "S3": {"G1": "", "G2": "Frameshift", "G3": ""},
    "S4": {"G1": "Missense", "G2": "", "G3": ""},
})


def test_gene_frequencies_and_order():
    freq = gene_frequencies(M)
    assert freq.iloc[0]["gene"] == "G1"          # most frequent (3/4)
    assert freq.loc[freq.gene == "G1", "frequency"].iloc[0] == 0.75


def test_sample_burden_counts_mutations():
    burden = sample_mutation_burden(M).set_index("sample_id")["n_mutations"]
    assert burden["S1"] == 2 and burden["S3"] == 1 and burden["S4"] == 1


def test_variant_type_distribution_counts():
    dist = variant_type_distribution(M).set_index("variant_type")["count"]
    assert dist["Missense"] == 3
    assert dist["Frameshift"] == 2


def test_memo_sort_produces_staircase_order():
    # G1 is the most-significant bit; sample with both first, then G1-only, ...
    order = memo_sort_order(M, ["G1", "G2", "G3"])
    assert order[0] == "S2"        # G1+G2
    assert order.index("S3") > order.index("S1")   # G2-only after G1-bearing


def test_cooccurrence_detects_planted_signal():
    # G1 and G3 co-occur perfectly in a constructed cohort
    rows = {}
    for i in range(20):
        s = f"S{i:02d}"
        both = i < 8
        rows[s] = {"G1": "Missense" if both else "", "G2": "Missense" if i % 2 else "",
                   "G3": "Nonsense" if both else ""}
    mat = pd.DataFrame(rows)
    mat.index.name = "gene"
    pairs = pairwise_cooccurrence(mat, min_mutated=3)
    g1g3 = pairs[((pairs.gene_a == "G1") & (pairs.gene_b == "G3"))]
    assert not g1g3.empty
    assert g1g3.iloc[0]["direction"] == "co-occurrence"
    assert g1g3.iloc[0]["p_value"] < 0.01


def test_draw_oncoprint_writes_a_file():
    with tempfile.TemporaryDirectory() as d:
        out = Path(d) / "onco.png"
        draw_oncoprint(M, out)
        assert out.exists() and out.stat().st_size > 0
