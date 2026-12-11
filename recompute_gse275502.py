#!/usr/bin/env python3
"""GSE275502: counts to log2(CPM+1), Welch tests per contrast, BH adjustment."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind


def benjamini_hochberg(pvalues):
    """BH-adjusted p values, ignoring NaN entries."""
    pvalues = np.asarray(pvalues, dtype=float)
    adjusted = np.full(pvalues.shape, np.nan)
    usable = np.isfinite(pvalues)
    values = pvalues[usable]
    n = len(values)

    order = np.argsort(values)
    ranked = values[order] * n / np.arange(1, n + 1)
    monotone = np.minimum.accumulate(ranked[::-1])[::-1]

    out = np.empty(n)
    out[order] = np.minimum(monotone, 1)
    adjusted[usable] = out
    return adjusted


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    frame = pd.read_csv(args.counts)
    matrix = frame.iloc[:, 2:].copy()
    matrix.index = frame.iloc[:, 0].astype(str).str.replace(r"_[AB]$", "", regex=True)
    matrix = matrix.groupby(level=0).sum()
    matrix = np.log2(matrix.div(matrix.sum(axis=0), axis=1) * 1e6 + 1)

    columns = list(matrix.columns)
    control = [c for c in columns if "Ctrl" in c or "control" in c.lower()]
    h2o2 = [c for c in columns if "H2O2" in c or "H2O" in c]
    tbhp = [c for c in columns if "TBHP" in c.upper() or "t-BHP" in c]
    if (len(control), len(h2o2), len(tbhp)) != (3, 3, 3):
        raise SystemExit(
            f"Expected 3 samples per arm, parsed {len(control)}, {len(h2o2)}, "
            f"{len(tbhp)} from {columns}"
        )

    rows = []
    contrasts = [("H2O2", control, h2o2), ("tBHP", control, tbhp),
                 ("H2O2_vs_tBHP", h2o2, tbhp)]
    for name, arm_a, arm_b in contrasts:
        _, pvalues = ttest_ind(
            matrix[arm_b].to_numpy(),
            matrix[arm_a].to_numpy(),
            axis=1,
            equal_var=False,
            nan_policy="omit",
        )
        qvalues = benjamini_hochberg(pvalues)
        for i, gene in enumerate(matrix.index):
            rows.append({
                "gene": gene,
                "contrast": name,
                "mean_A": matrix.loc[gene, arm_a].mean(),
                "mean_B": matrix.loc[gene, arm_b].mean(),
                "log2FC_B_minus_A": matrix.loc[gene, arm_b].mean() - matrix.loc[gene, arm_a].mean(),
                "p": pvalues[i],
                "q_BH": qvalues[i],
                "n_A": len(arm_a),
                "n_B": len(arm_b),
            })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {len(rows)} gene-contrast rows; n=3 per arm.")


if __name__ == "__main__":
    main()
