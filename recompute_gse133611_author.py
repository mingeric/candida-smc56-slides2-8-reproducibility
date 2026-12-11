#!/usr/bin/env python3
"""Recreate the WT tBOOH summary from the author workbook's normalized replicates."""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import ttest_ind


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    sheet = load_workbook(args.workbook, read_only=True, data_only=True)["all genes"]
    rows = sheet.iter_rows(values_only=True)
    header = [str(v).strip() if v is not None else "" for v in next(rows)]
    col = {name: i for i, name in enumerate(header)}
    control_cols = [col[f"{rep}_QMY{n}_CTRL(normalized)"] for rep, n in [("II", 2), ("III", 3), ("I", 1)]]
    treated_cols = [col[f"{rep}_QMY{n}_treated(normalized)"] for rep, n in [("II", 2), ("III", 3), ("I", 1)]]
    gene_col = col["Gene ID"]
    effect_col = col["Log FC ([WT-treated] vs [WT-CTRL])"]
    out = []
    for row in rows:
        if not row or row[gene_col] is None:
            continue
        control = np.asarray([float(row[i]) for i in control_cols], dtype=float)
        treated = np.asarray([float(row[i]) for i in treated_cols], dtype=float)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            test = ttest_ind(treated, control, equal_var=False)
        out.append({"gene": row[gene_col], "ctrl_mean_log2": control.mean(),
                    "treated_mean_log2": treated.mean(),
                    "log2FC_treated_minus_ctrl": treated.mean()-control.mean(),
                    "author_log2FC_WT_treated_vs_ctrl": float(row[effect_col]),
                    "welch_t_6_libraries": test.statistic, "p_value": test.pvalue,
                    "n_ctrl": len(control), "n_treated": len(treated),
                    "ctrl_values": ";".join(f"{x:.4f}" for x in control),
                    "treated_values": ";".join(f"{x:.4f}" for x in treated)})
    result = pd.DataFrame(out)
    pvalues = result.p_value.to_numpy(dtype=float)
    finite = np.flatnonzero(np.isfinite(pvalues))
    order = finite[np.argsort(pvalues[finite])]
    ranked = pvalues[order] * len(order) / np.arange(1, len(order) + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1)
    result["padj_bh_all_genes"] = np.nan
    result.loc[order, "padj_bh_all_genes"] = adjusted
    result.to_csv(args.output, sep="\t", index=False, float_format="%.10g")
    print(f"Extracted and retested {len(out)} genes from the author workbook; n=3 per group.")


if __name__ == "__main__":
    main()
