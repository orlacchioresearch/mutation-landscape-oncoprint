"""Deterministically generate a synthetic NSCLC-flavored mutation matrix.

Plants two structures the analysis should recover:

* **Mutual exclusivity** among the oncogenic drivers KRAS / EGFR / ALK / BRAF
  (each sample gets at most one).
* **Co-occurrence** of STK11 and KEAP1 with KRAS (their rates are boosted in
  KRAS-mutant samples), mirroring real KRAS/STK11/KEAP1 co-mutation.

Output is a gene-by-sample matrix; cells are empty (wild-type) or a variant
classification string. Re-running reproduces the CSV exactly.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20260620
N_SAMPLES = 100
GENES = ["TP53", "KRAS", "EGFR", "ALK", "BRAF", "STK11", "KEAP1",
         "MET", "RB1", "NF1", "PIK3CA", "SMARCA4"]

TRUNCATING = ["Nonsense", "Frameshift", "Splice"]


def _truncating(rng):
    return rng.choice(TRUNCATING, p=[0.45, 0.40, 0.15])


def generate() -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    mat = {g: [""] * N_SAMPLES for g in GENES}

    for i in range(N_SAMPLES):
        # exactly one (or no) oncogenic driver -> mutual exclusivity
        driver = rng.choice(["KRAS", "EGFR", "ALK", "BRAF", "none"],
                            p=[0.30, 0.15, 0.07, 0.06, 0.42])
        if driver == "KRAS":
            mat["KRAS"][i] = "Missense"
        elif driver == "EGFR":
            mat["EGFR"][i] = rng.choice(["Missense", "In-frame indel"], p=[0.7, 0.3])
        elif driver == "ALK":
            mat["ALK"][i] = "Missense"
        elif driver == "BRAF":
            mat["BRAF"][i] = "Missense"

        if rng.random() < 0.50:                                  # TP53, broad
            mat["TP53"][i] = rng.choice(["Missense", "Nonsense", "Frameshift", "Splice"],
                                       p=[0.60, 0.20, 0.15, 0.05])

        kras = driver == "KRAS"
        if rng.random() < (0.38 if kras else 0.07):              # STK11 co-occurs w/ KRAS
            mat["STK11"][i] = _truncating(rng)
        if rng.random() < (0.32 if kras else 0.07):              # KEAP1 co-occurs w/ KRAS
            mat["KEAP1"][i] = _truncating(rng)

        if rng.random() < 0.06:
            mat["MET"][i] = rng.choice(["Splice", "Missense"], p=[0.6, 0.4])
        if rng.random() < 0.08:
            mat["RB1"][i] = _truncating(rng)
        if rng.random() < 0.10:
            mat["NF1"][i] = _truncating(rng)
        if rng.random() < 0.10:
            mat["PIK3CA"][i] = "Missense"
        if rng.random() < 0.08:
            mat["SMARCA4"][i] = _truncating(rng)

    df = pd.DataFrame(mat, index=[f"S{i:03d}" for i in range(1, N_SAMPLES + 1)]).T
    df.index.name = "gene"
    return df


def main() -> None:
    out = Path(__file__).resolve().parent / "mutation_matrix.csv"
    df = generate()
    df.to_csv(out)
    n_mut = int((df.values != "").sum())
    print(f"Wrote {out}: {df.shape[0]} genes x {df.shape[1]} samples, "
          f"{n_mut} mutations.")


if __name__ == "__main__":
    main()
