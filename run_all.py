#!/usr/bin/env python3
"""Recompute the bundled analyses and extract the included slide visuals."""
from __future__ import annotations

import csv
import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "results"

# Slide number, path under data/, for the inventory written after the run.
FILES = [
    ("2,5,6,7,8", "presentation_source.pptx"),
    (2, "identity/Ca_verified_hmmscan.tsv"),
    (2, "identity/CANDIDA_A22_ORF19_CROSSWALK.tsv"),
    (2, "identity/Ca_sequence_provenance_validation.tsv"),
    (2, "identity/source/Candida_SMC56_subunits.fasta"),
    (2, "identity/source/Candida_SMC56_subunits_cds.fasta"),
    (2, "identity/source/Candida_SMC56_subunits_cds.fasta"),
    (2, "identity/source/Nse5_Nse6_reference_proteins.fasta"),
    (5, "oxidative_stress/GSE275502_transcript_count.csv.gz"),
    (5, "oxidative_stress/GSE133611_Ca_CTRL_tBOOHtreated.xlsx"),
    (6, "biofilm/GSE194223_Raw.Counts.Stp2.Biofilms.csv.gz"),
    (6, "biofilm/GSE194223_target_omnibus.tsv"),
    (6, "biofilm/GSE194223_omnibus_lrt.tsv"),
    (7, "gse159545/GSE159545_Raw_gene_counts_matrix.tsv.gz"),
    (7, "gse159545/GSE159545_samples.tsv"),
    (7, "clinical_isolates/PRJNA257929_samples.tsv"),
    (7, "clinical_isolates/Ford_2015_article.xml"),
    (7, "clinical_isolates/Ford_2015_Fig5_source_data.xlsx"),
    (7, "clinical_isolates/Ford2015_strain_crosswalk.tsv"),
    (8, "genetics/XU2007_CaFT_ST001_Zscores.xls"),
    (8, "genetics/F5_xu2007_target_summary.tsv"),
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def verify_sources() -> None:
    ledger = list(csv.DictReader((ROOT / "SOURCE_CHECKSUMS.tsv").open(), delimiter="\t"))
    for row in ledger:
        path = DATA / row["path"]
        if not path.is_file():
            raise SystemExit(f"Required input is missing: {row['path']}")
        if sha256(path) != row["sha256"]:
            raise SystemExit(f"Input checksum mismatch: {row['path']}")


def write_manifest() -> None:
    rows = []
    for slide, relative in FILES:
        path = DATA / relative
        if not path.is_file():
            raise SystemExit(f"Required input is missing: {relative}")
        rows.append({
            "slide": slide,
            "file": relative,
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        })
    with (ROOT / "INPUT_MANIFEST.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    verify_sources()
    write_manifest()

    counts = DATA / "oxidative_stress/GSE275502_transcript_count.csv.gz"
    subprocess.run(
        [sys.executable, str(ROOT / "recompute_gse275502.py"),
         "--counts", str(counts),
         "--out", str(OUT / "GSE275502_independent_reanalysis.tsv")],
        check=True,
    )
    subprocess.run(
        [sys.executable, str(ROOT / "recompute_gse133611_author.py"),
         "--workbook", str(DATA / "oxidative_stress/GSE133611_Ca_CTRL_tBOOHtreated.xlsx"),
         "--output", str(OUT / "GSE133611_WT_tBOOH_effects.tsv")],
        check=True,
    )
    print("Slides 2 and 8 use the source audit tables bundled with the package.")
    subprocess.run(
        [sys.executable, str(ROOT / "recompute_slide2_sequence_qc.py"),
         "--cds", str(DATA / "identity/source/Candida_SMC56_subunits_cds.fasta"),
         "--proteins", str(DATA / "identity/source/Candida_SMC56_subunits.fasta"),
         "--output", str(OUT / "slide2_translation_audit.tsv")],
        check=True,
    )
    subprocess.run(
        [sys.executable, str(ROOT / "recompute_slide2_blast.py"),
         "--queries", str(DATA / "identity/source/Candida_SMC56_subunits.fasta"),
         "--references", str(DATA / "identity/source/Nse5_Nse6_reference_proteins.fasta"),
         "--outdir", str(OUT)],
        check=True,
    )

    print("Fitting the slide 6 model from raw counts...")
    r_check = subprocess.run(
        ["Rscript", "-e",
         'quit(status=ifelse(requireNamespace("DESeq2",quietly=TRUE) && '
         'requireNamespace("edgeR",quietly=TRUE),0,1))'],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    if r_check.returncode:
        raise SystemExit("DESeq2 and edgeR are required here. Create the Conda "
                         "environment from environment.yml and rerun.")
    subprocess.run(["Rscript", str(ROOT / "reanalyze_GSE194223_factorial.R"), str(ROOT)],
                   check=True)

    print("Refitting the slide 7 Cu x fluconazole interaction with limma-voom...")
    limma_check = subprocess.run(
        ["Rscript", "-e",
         'quit(status=ifelse(requireNamespace("limma",quietly=TRUE) && '
         'requireNamespace("edgeR",quietly=TRUE),0,1))'],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    if limma_check.returncode:
        raise SystemExit("limma and edgeR are required for slide 7.")
    subprocess.run(["Rscript", str(ROOT / "reanalyze_GSE159545_interaction.R"), str(ROOT)],
                   check=True)

    print("Rebuilding the published MIC/genotype cohort and patient-series-held-out models...")
    subprocess.run(
        [sys.executable, str(ROOT / "recompute_prjna257929_mic.py"),
         "--article", str(DATA / "clinical_isolates/Ford_2015_article.xml"),
         "--genotypes", str(DATA / "clinical_isolates/Ford_2015_Fig5_source_data.xlsx"),
         "--crosswalk", str(DATA / "clinical_isolates/Ford2015_strain_crosswalk.tsv"),
         "--outdir", str(OUT)],
        check=True,
    )
    print("Extracting the original embedded visual assets from the source presentation...")
    subprocess.run([sys.executable, str(ROOT / "extract_original_visuals.py")], check=True)
    print(f"Input manifest: {ROOT / 'INPUT_MANIFEST.tsv'}")
    print(f"Results: {OUT}")


if __name__ == "__main__":
    main()
