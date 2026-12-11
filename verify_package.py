#!/usr/bin/env python3
"""Check source integrity and, optionally, the outputs from a full run."""
from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", action="store_true", help="also validate full-run result tables")
    args = parser.parse_args()
    required = ["run_all.py", "recompute_gse275502.py", "recompute_prjna257929_mic.py",
                "recompute_slide2_blast.py", "recompute_slide2_sequence_qc.py",
                "recompute_gse133611_author.py",
                "reanalyze_GSE194223_factorial.R", "reanalyze_GSE159545_interaction.R",
                "extract_original_visuals.py", "FIGURES.md", "FIGURE_MANIFEST.tsv",
                "METHODS.md", "SOP.md", "README.md", "PAGE_METHODS.tsv", "DATA_SOURCES.tsv"]
    for name in required:
        if not (ROOT / name).is_file():
            raise SystemExit(f"Missing package file: {name}")

    ledger = list(csv.DictReader((ROOT / "SOURCE_CHECKSUMS.tsv").open(), delimiter="\t"))
    recorded = {row["path"]: row["sha256"] for row in ledger}
    actual = {p.relative_to(ROOT / "data").as_posix() for p in (ROOT / "data").rglob("*") if p.is_file()}
    if set(recorded) != actual:
        raise SystemExit(f"Checksum inventory differs: unrecorded={sorted(actual-set(recorded))}; missing={sorted(set(recorded)-actual)}")
    for relative, digest in recorded.items():
        path = ROOT / "data" / relative
        if sha256(path) != digest:
            raise SystemExit(f"Checksum mismatch: {relative}")

    pages = list(csv.DictReader((ROOT / "PAGE_METHODS.tsv").open(), delimiter="\t"))
    if [row["slide"] for row in pages] != ["2", "5", "6", "7", "8"]:
        raise SystemExit("Slide map is incomplete or out of order")

    if args.results:
        expected = ["slide2_translation_audit.tsv", "slide2_blastp_all_hits.tsv", "slide2_blastp_best_hit.tsv",
                    "GSE275502_independent_reanalysis.tsv", "GSE133611_WT_tBOOH_effects.tsv",
                    "GSE194223_omnibus_lrt.tsv",
                    "GSE159545_interaction_by_time.tsv", "GSE159545_interaction_targets.tsv",
                    "PRJNA257929_MIC_cohort.tsv", "PRJNA257929_driver_genotype_matrix.tsv",
                    "PRJNA257929_leave_one_series_out_predictions.tsv", "PRJNA257929_LOSO_metrics.tsv"]
        for name in expected:
            if not (ROOT / "results" / name).is_file():
                raise SystemExit(f"Missing result from full run: {name}")
        figures = list(csv.DictReader((ROOT / "FIGURE_MANIFEST.tsv").open(), delimiter="\t"))
        if [row["slide"] for row in figures] != ["2", "5", "6", "7", "8"]:
            raise SystemExit("Expected unchanged source visuals for slides 2, 5, 6, 7 and 8 only")
        expected_pngs = {f"slide_{slide}_original.png" for slide in (2, 5, 6, 7, 8)}
        actual_pngs = {path.name for path in (ROOT / "figures").glob("*.png")}
        if actual_pngs != expected_pngs:
            raise SystemExit(f"Unexpected visual files: {sorted(actual_pngs ^ expected_pngs)}")
        from pptx import Presentation
        deck = Presentation(str(ROOT / "data/presentation_source.pptx"))
        for row in figures:
            path = ROOT / row["file"]
            if not path.is_file() or sha256(path) != row["sha256"]:
                raise SystemExit(f"Extracted figure is missing or changed: {row['file']}")
            pictures = [shape.image for shape in deck.slides[int(row["slide"]) - 1].shapes
                        if shape.shape_type == 13]
            if len(pictures) != 1 or pictures[0].blob != path.read_bytes():
                raise SystemExit(f"Figure is not byte-identical to source slide {row['slide']}")
        slide7 = next(row for row in figures if row["slide"] == "7")
        if "AUC 0.705" not in slide7["note"] or "AUC 0.551" not in slide7["note"]:
            raise SystemExit("Slide 7 original/reanalysis discrepancy is not recorded")
        cohort = pd.read_csv(ROOT / "results/PRJNA257929_MIC_cohort.tsv", sep="\t")
        matrix = pd.read_csv(ROOT / "results/PRJNA257929_driver_genotype_matrix.tsv", sep="\t")
        pred = pd.read_csv(ROOT / "results/PRJNA257929_leave_one_series_out_predictions.tsv", sep="\t")
        metrics = pd.read_csv(ROOT / "results/PRJNA257929_LOSO_metrics.tsv", sep="\t")
        blast = pd.read_csv(ROOT / "results/slide2_blastp_best_hit.tsv", sep="\t")
        if len(blast) != 8 or set(blast["query"]) != {"CaSMC5", "CaSMC6", "CaNSE1", "CaNSE2", "CaNSE3", "CaNSE4", "CaNSE5", "CaNSE6"}:
            raise SystemExit("Slide 2 comparison should report one best hit for each of eight query proteins")
        translation = pd.read_csv(ROOT / "results/slide2_translation_audit.tsv", sep="\t")
        if (len(translation) != 8 or not translation.standard_translation_match.eq("yes").all()
                or translation.ctg_codons.sum() != 30
                or translation.standard_vs_code12_differences.sum() != 30):
            raise SystemExit("Slide 2 sequence audit failed for one or more project proteins")
        gse133611 = pd.read_csv(ROOT / "results/GSE133611_WT_tBOOH_effects.tsv", sep="\t")
        if len(gse133611) != 6204 or gse133611.padj_bh_all_genes.notna().sum() != 6079:
            raise SystemExit("GSE133611 rerun should contain 6,204 rows and 6,079 finite BH tests")
        gse275502 = pd.read_csv(ROOT / "results/GSE275502_independent_reanalysis.tsv", sep="\t")
        gse194223 = pd.read_csv(ROOT / "results/GSE194223_omnibus_lrt.tsv", sep="\t")
        gse159545 = pd.read_csv(ROOT / "results/GSE159545_interaction_by_time.tsv", sep="\t")
        if len(gse275502) != 19404 or gse275502.contrast.nunique() != 3:
            raise SystemExit("GSE275502 rerun should contain 19,404 rows across three contrasts")
        if len(gse194223) != 6177 or len(gse159545) != 33194:
            raise SystemExit("GSE194223 or GSE159545 output row count differs from the reference run")
        if len(cohort) != 37 or cohort.patient.nunique() != 10:
            raise SystemExit("MIC/genotype cohort should contain 37 isolates across 10 series")
        if len(matrix) != 37 or matrix.patient.nunique() != 10:
            raise SystemExit("Genotype matrix does not contain the full matched cohort")
        if len(pred) != 74 or pred.groupby("model").size().to_dict() != {"elastic_net_logistic": 37, "random_forest": 37}:
            raise SystemExit("Expected one out-of-fold prediction per isolate for each model")
        if set(metrics.model) != {"random_forest", "elastic_net_logistic"} or set(metrics.n_isolates) != {37}:
            raise SystemExit("Unexpected MIC model metric table")
        expected_auc = {"random_forest": 0.551242, "elastic_net_logistic": 0.285714}
        observed_auc = metrics.set_index("model")["pooled_leave_one_series_out_auc"]
        for model, expected in expected_auc.items():
            if abs(float(observed_auc[model]) - expected) > 0.005:
                raise SystemExit(f"Unexpected leave-one-series-out AUC for {model}")

    stage = "source and result" if args.results else "source"
    print(f"Package OK: {len(ledger)} input files match; slide map and {stage} checks passed.")


if __name__ == "__main__":
    main()
