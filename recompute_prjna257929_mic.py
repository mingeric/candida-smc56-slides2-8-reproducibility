#!/usr/bin/env python3
"""Rebuild the published isolate/MIC cohort and evaluate patient-held-out models."""
from __future__ import annotations

import argparse
import csv
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from lxml import etree
from openpyxl import load_workbook
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


def text(node) -> str:
    return "".join(node.itertext()).strip()


def read_mics(path: Path) -> pd.DataFrame:
    root = etree.parse(str(path))
    table = root.xpath('//table-wrap[@id="tbl1"]//tbody/tr')
    rows, patient = [], None
    for tr in table:
        cells = [text(x) for x in tr.xpath('./td')]
        if not cells:
            continue
        if cells[1]:
            patient = cells[1]
        if len(cells) < 7 or not cells[2]:
            continue
        mic = cells[6].strip()
        rows.append({"patient": str(patient), "strain": cells[2].strip(),
                     "mic_ug_ml": float(mic) if mic else np.nan})
    out = pd.DataFrame(rows)
    out["strain"] = out.strain.str.replace(r"[^0-9A-Za-z]", "", regex=True)
    return out


def read_genotypes(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        book = load_workbook(path, read_only=True, data_only=True)
    records, sample_rows = [], []
    for sheet in book.sheetnames:
        match = re.fullmatch(r"\(b\)\s*Patient\s*(\d+)", sheet)
        if not match:
            continue
        patient = match.group(1)
        ws = book[sheet]
        rows = ws.iter_rows(values_only=True)
        header = next(rows)
        sample_cols = []
        for j, value in enumerate(header[3:], start=3):
            if value is None or str(value).strip().lower() == "status":
                break
            sample_cols.append((j, str(value).strip()))
        for _, strain in sample_cols:
            sample_rows.append({"patient": patient, "strain": re.sub(r"[^0-9A-Za-z]", "", strain)})
        for row in rows:
            if len(row) < 4 or row[0] is None or row[1] is None or row[2] is None:
                continue
            feature = f"{row[0]}:{int(row[1])}:{row[2]}"
            for j, strain in sample_cols:
                value = row[j] if j < len(row) else None
                if value is not None and str(value).strip() not in {"", "-", "—"}:
                    records.append({"patient": patient,
                                    "strain": re.sub(r"[^0-9A-Za-z]", "", strain),
                                    "feature": feature, "present": 1})
    presence = pd.DataFrame(records).drop_duplicates(["patient", "strain", "feature"])
    samples = pd.DataFrame(sample_rows).drop_duplicates()
    if samples.duplicated(["patient", "strain"]).any():
        raise ValueError("Duplicate strain within patient in genotype workbook")
    return samples, presence


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--article", type=Path, required=True)
    parser.add_argument("--genotypes", type=Path, required=True)
    parser.add_argument("--crosswalk", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    mic = read_mics(args.article)
    sample, calls = read_genotypes(args.genotypes)
    crosswalk = pd.read_csv(args.crosswalk, sep="\t", dtype=str)
    if crosswalk.duplicated(["patient_series", "workbook_sample_id"]).any():
        raise ValueError("The strain crosswalk has duplicate source IDs")
    mapping = {(r.patient_series, r.workbook_sample_id): r.article_table_strain
               for r in crosswalk.itertuples(index=False)}
    for frame in (sample, calls):
        frame["strain"] = [mapping.get((p, s), s) for p, s in zip(frame.patient, frame.strain)]
    mic_with_value = mic.dropna(subset=["mic_ug_ml"]).copy()
    matched = mic_with_value.merge(sample, on=["patient", "strain"], how="left", validate="one_to_one", indicator=True)
    unmatched = matched.loc[matched._merge != "both", ["patient", "strain", "mic_ug_ml"]]
    if len(unmatched):
        unmatched.to_csv(args.outdir / "PRJNA257929_unmatched_MIC_records.tsv", sep="\t", index=False)
        raise RuntimeError(f"{len(unmatched)} MIC records lack genotype rows; see unmatched output")
    cohort = matched.drop(columns="_merge").copy()
    if len(cohort) != 37 or cohort.patient.nunique() != 10:
        raise RuntimeError(f"Expected 37 MIC-bearing genotyped isolates across 10 series; found {len(cohort)} across {cohort.patient.nunique()}")
    if cohort.empty:
        raise RuntimeError("No MIC/genotype records matched; inspect the published-source crosswalk.")
    cohort["high_mic_ge_8"] = (cohort.mic_ug_ml >= 8).astype(int)
    cohort["outcome_definition"] = "E-test MIC >= 8 ug/mL (descriptive threshold)"

    features = sorted(calls.feature.unique())
    matrix = calls.pivot_table(index=["patient", "strain"], columns="feature",
                               values="present", aggfunc="max", fill_value=0)
    matrix = matrix.reindex(columns=features, fill_value=0)
    full_keys = pd.MultiIndex.from_frame(cohort[["patient", "strain"]])
    matrix = matrix.reindex(full_keys, fill_value=0).reset_index()
    cohort = cohort.merge(matrix, on=["patient", "strain"], how="left", validate="one_to_one")
    cohort[features] = cohort[features].fillna(0).astype(int)
    cohort.to_csv(args.outdir / "PRJNA257929_MIC_cohort.tsv", sep="\t", index=False)
    matrix.to_csv(args.outdir / "PRJNA257929_driver_genotype_matrix.tsv", sep="\t", index=False)

    X = cohort[features].to_numpy(dtype=float)
    y = cohort.high_mic_ge_8.to_numpy(dtype=int)
    groups = cohort.patient.astype(str).to_numpy()
    predictions = []
    for held_out in sorted(set(groups), key=lambda x: int(x)):
        test = groups == held_out
        train = ~test
        if len(np.unique(y[train])) < 2:
            raise RuntimeError(f"Training data have one outcome class when holding out patient {held_out}")
        # Drop invariant predictors within each training fold; no held-out data inform this step.
        keep = np.ptp(X[train], axis=0) > 0
        if not keep.any():
            raise RuntimeError(f"No variable predictors in training fold for patient {held_out}")
        xtr, xte = X[train][:, keep], X[test][:, keep]
        models = {
            "random_forest": RandomForestClassifier(n_estimators=500, max_features="sqrt",
                min_samples_leaf=2, class_weight="balanced", random_state=20261211,
                n_jobs=1),
            "elastic_net_logistic": make_pipeline(SimpleImputer(strategy="constant", fill_value=0),
                StandardScaler(), LogisticRegression(penalty="elasticnet", solver="saga",
                l1_ratio=0.5, C=0.1, class_weight="balanced", max_iter=10000,
                random_state=20261211)),
        }
        for name, model in models.items():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                model.fit(xtr, y[train])
            prob = model.predict_proba(xte)[:, 1]
            for idx, probability in zip(np.flatnonzero(test), prob):
                predictions.append({"model": name, "row": int(idx), "patient": groups[idx],
                    "strain": cohort.strain.iloc[idx], "mic_ug_ml": cohort.mic_ug_ml.iloc[idx],
                    "observed_high_mic": int(y[idx]), "predicted_probability": float(probability)})
    pred = pd.DataFrame(predictions)
    pred.to_csv(args.outdir / "PRJNA257929_leave_one_series_out_predictions.tsv", sep="\t", index=False)

    rng = np.random.default_rng(20261211)
    metric_rows = []
    patients = sorted(set(groups), key=lambda x: int(x))
    for model, part in pred.groupby("model", sort=True):
        auc = roc_auc_score(part.observed_high_mic, part.predicted_probability)
        by_patient = {p: part[part.patient == p] for p in patients}
        boot = []
        for _ in range(5000):
            sampled = rng.choice(patients, size=len(patients), replace=True)
            b = pd.concat([by_patient[p] for p in sampled], ignore_index=True)
            if b.observed_high_mic.nunique() == 2:
                boot.append(roc_auc_score(b.observed_high_mic, b.predicted_probability))
        lo, hi = np.quantile(boot, [0.025, 0.975]) if boot else (np.nan, np.nan)
        metric_rows.append({"model": model, "n_isolates": len(part), "n_patient_series": len(patients),
            "n_high_mic": int(part.observed_high_mic.sum()), "n_low_mic": int((1-part.observed_high_mic).sum()),
            "pooled_leave_one_series_out_auc": auc, "patient_cluster_bootstrap_95ci_low": lo,
            "patient_cluster_bootstrap_95ci_high": hi, "bootstrap_valid_draws": len(boot)})
    metrics = pd.DataFrame(metric_rows)
    metrics.to_csv(args.outdir / "PRJNA257929_LOSO_metrics.tsv", sep="\t", index=False)
    print(metrics.to_string(index=False))
    print(f"Matched MIC-genotype isolates: {len(cohort)}; patient series: {len(patients)}; features: {len(features)}")


if __name__ == "__main__":
    main()
