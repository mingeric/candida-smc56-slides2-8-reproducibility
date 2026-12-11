# Reproduction package

This folder contains the source files, analysis code, result tables and run instructions used to check the deck. The analyses run from files inside this folder. Source-data retrieval is not needed after copying; environment setup downloads software packages unless Conda already has them cached.

The original visual assets embedded in slides 2, 5, 6, 7 and 8 are included under `figures/` and can be extracted byte-for-byte from the bundled source deck. They are not redrawn. See `FIGURES.md` and `FIGURE_MANIFEST.tsv`; the slide 7 image contains an older AUC that differs from the reproducible reanalysis.

## Run on another computer

Use Miniforge or Miniconda on macOS or Linux. On Windows, use WSL2. Open a terminal in this folder and run:

```bash
conda env create -f environment.yml
conda activate candida-analysis
python verify_package.py
python run_all.py
python verify_package.py --results
```

The first command creates a Python and R environment, including DESeq2, limma, edgeR, scikit-learn and the file readers. `run_all.py` checks source hashes before analysis, writes a fresh input manifest, and runs all bundled reanalyses. Results are written to `results/`. To repeat an already created environment, run `conda env update -f environment.yml --prune`.

## What is in the folder

- `data/`: deposited count matrices, published workbook and article XML, genotype/MIC source files, sequence audit tables, the Xu 2007 supplement, and the original presentation.
- `figures/`: unchanged embedded visual assets from slides 2, 5, 6, 7 and 8.
- `extract_original_visuals.py`, `FIGURES.md`, `FIGURE_MANIFEST.tsv`: extraction code, source notes and image integrity records.
- `*.py` and `*.R`: readable analysis scripts called by `run_all.py`.
- `results/`: reference outputs from a completed run, including all-gene results and leave-one-patient-series-out predictions.
- `METHODS.md`: data sources, processing, statistical models and findings for the included analyses.
- `SOP.md`: setup, execution, output checks and recovery steps.
- `DATA_SOURCES.tsv`, `SOURCE_CHECKSUMS.tsv`, `INPUT_MANIFEST.tsv`: source descriptions and file integrity records.

Slide 2 translation checks are written to `results/slide2_translation_audit.tsv`. BLASTp results are written to `results/slide2_blastp_all_hits.tsv` and `results/slide2_blastp_best_hit.tsv`. Both use bundled sequence files, so they run without an online database. For slide 5, `recompute_gse133611_author.py` retests the six normalized WT replicates in the author workbook and reports BH-adjusted results across genes.

## Slide 7 MIC prediction

The earlier AUC of 0.705 came from a 31-isolate subset whose sample list and split record are not available. It is not presented as a reproduced result. Instead, the package assembles every isolate with both a published E-test MIC and a published driver-genotype record: 37 isolates from 10 patient series. It evaluates fixed random-forest and elastic-net logistic models by holding out each complete patient series. The new result is fully reproducible and keeps patient isolates together during validation.

The endpoint is a descriptive high-MIC threshold (E-test MIC >= 8 ug/mL), not a CLSI susceptibility category. Model performance is modest: random forest AUC 0.551; elastic-net logistic AUC 0.286. Patient-cluster bootstrap intervals and per-isolate out-of-fold predictions are in `results/PRJNA257929_LOSO_metrics.tsv` and `results/PRJNA257929_leave_one_series_out_predictions.tsv`.

## Input provenance

Primary-source records are included so the package can run offline. Public identifiers and article citations are listed in `DATA_SOURCES.tsv`; known source label differences are explicit in `data/clinical_isolates/Ford2015_strain_crosswalk.tsv`. A SHA-256 mismatch stops the run before analysis. Do not edit files under `data/` unless you also document the change and regenerate the checksum ledger.
