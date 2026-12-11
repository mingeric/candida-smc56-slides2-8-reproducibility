# Standard operating procedure: reproduce the analyses

## Before running

1. Copy or unzip this complete folder to a local directory. Keep its internal structure intact.
2. Install Miniforge or Miniconda on macOS or Linux and confirm `conda` and `python` are available in a terminal. On Windows, use WSL2.
3. From the package directory, create the environment:

   ```bash
   conda env create -f environment.yml
   conda activate candida-analysis
   ```

The environment file specifies Python and R packages, including DESeq2, limma and edgeR. No external download is needed for the analyses after environment setup.

## Run and check

```bash
python verify_package.py
python run_all.py
python verify_package.py --results
```

The first check confirms that every file under `data/` is present and matches its SHA-256 entry. `run_all.py` stops before analysis if any input differs. It then checks slide 2 translations and reference similarities, reruns both slide 5 analyses, the GSE194223 factorial model, the GSE159545 interaction model, and the Ford et al. MIC/genotype cohort analysis. Outputs are written to `results/`; the run manifest is refreshed at `INPUT_MANIFEST.tsv`.

The final check verifies source hashes, the slide map, output files, query coverage, row counts, patient-series coverage and model metric records. Slide 2 BLAST output includes all reported local alignments and the top hit for each of eight project proteins. Retain the terminal output with the delivered package when recording a run on a new machine.

## Expected slide 7 MIC outputs

The expected cohort has 37 MIC-bearing isolates from 10 patient series, with 287 published driver-variant features. The binary endpoint is E-test MIC >=8 µg/mL (14 isolates) versus <8 µg/mL (23 isolates). The random-forest pooled leave-one-series-out AUC should be about 0.551; elastic-net logistic AUC should be about 0.286. Small last-digit differences can occur across library versions. The out-of-fold predictions and bootstrap intervals are stored in separate TSV files.

If matching fails, inspect `Ford2015_strain_crosswalk.tsv` before changing code. It records all eight known source-label differences. Do not fill the six MIC-missing rows or assign them an outcome.

## Troubleshooting

- **Checksum mismatch:** restore the original package input from the ZIP. If a source file was intentionally replaced, record the source and reason, then rebuild `SOURCE_CHECKSUMS.tsv` and `INPUT_MANIFEST.tsv` after review.
- **R package not found:** activate the Conda environment created from `environment.yml`; confirm `Rscript` resolves to that environment.
- **Unexpected cohort size or source ID:** stop and review the article table, genotype workbook and crosswalk. The script deliberately fails if the 37-by-10 matched cohort changes.
- **Interrupted analysis:** rerun `python run_all.py`. Each script overwrites its own result tables from the unchanged source inputs.

## Scope

This procedure reproduces analyses for the data-backed findings on slides 2-8. Slide 4 records are documentary. The package does not claim that historical slide values with missing original code or input data were recalculated; those are identified in `METHODS.md` so a rerun does not quietly substitute a different result.
