# Standard operating procedure

## Before you start

1. Copy or unzip the whole folder somewhere local and leave its structure alone.
2. Install Miniforge or Miniconda (macOS or Linux; WSL2 on Windows) and check that `conda` and `python` resolve in a terminal.
3. From the package directory:

   ```bash
   conda env create -f environment.yml
   conda activate candida-analysis
   ```

`environment.yml` pins the Python and R packages: DESeq2, limma, edgeR, and the pptx reader used for image extraction. Once the environment exists, no external data download is needed.

## Run and check

```bash
python verify_package.py
python run_all.py
python verify_package.py --results
```

The first check walks every file under `data/` against its SHA-256 entry. `run_all.py` stops before any analysis if one does not match. Otherwise it checks the slide 2 translations and reference similarities, reruns both slide 5 analyses, the GSE194223 factorial model, the GSE159545 interaction model, and the Ford et al. MIC/genotype cohort, writing outputs into `results/` and refreshing `INPUT_MANIFEST.tsv`.

The final check covers source hashes, the slide map, output files, query coverage, row counts, patient-series coverage, the model metric records and the five embedded images. Those images are extracted as they are, not replotted. Slide 2's BLAST output keeps every reported local alignment plus the top hit for each of the eight proteins. If you run this on a new machine, keep the terminal output with the package.

## What slide 7 should produce

37 MIC-bearing isolates from 10 patient series, with 287 published driver-variant features. Endpoint: MIC >= 8 µg/mL, giving 14 isolates above and 23 below. Pooled leave-one-series-out AUC should land near 0.551 for the random forest and 0.286 for elastic-net logistic; last-digit differences between library versions are normal. Predictions and bootstrap intervals are in separate TSV files.

If the match fails, read `Ford2015_strain_crosswalk.tsv` before touching code. It lists all eight known label differences. The six rows without an MIC are not to be filled in or given an outcome.

## Troubleshooting

- **Checksum mismatch.** Restore the original input from the ZIP. If a file was replaced on purpose, note the source and reason, then rebuild `SOURCE_CHECKSUMS.tsv` and `INPUT_MANIFEST.tsv` after review.
- **R package missing.** Activate the Conda environment from `environment.yml` and confirm `Rscript` points into it.
- **Cohort size or source ID looks off.** Stop and reread the article table, genotype workbook and crosswalk. The script fails on purpose when the 37-by-10 cohort changes.
- **Run interrupted.** Rerun `python run_all.py`. Each script rebuilds its own tables from the unchanged inputs.

## Scope

This procedure reproduces the bundled analyses and extracts the included slide images. Values whose original code or input data are missing stay marked historical in `METHODS.md`.

Only slides 2, 5, 6, 7 and 8 have images here. The slide 7 image keeps the value drawn in the deck (AUC 0.705); the rerun gives 0.551. Both are recorded separately in the image manifest and the result table.
