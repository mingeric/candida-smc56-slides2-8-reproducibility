# Running this package

## Set up

Copy or unzip the folder somewhere local and keep its shape. Install Miniforge or Miniconda (macOS, Linux, or WSL2 on Windows) and check that `conda` and `python` resolve in your shell. Then, from the package directory:

```bash
conda env create -f environment.yml
conda activate candida-analysis
```

The environment file pins DESeq2, limma, edgeR and the pptx reader used for image extraction. After that, nothing is downloaded.

## Run, then check

```bash
python verify_package.py
python run_all.py
python verify_package.py --results
```

The first call hashes every file under `data/` against the ledger. `run_all.py` refuses to start on a mismatch; when the inputs are clean it checks the slide 2 translations and reference similarities, reruns both slide 5 analyses, the GSE194223 factorial model, the GSE159545 interaction model and the Ford et al. cohort, then rewrites `results/` and `INPUT_MANIFEST.tsv`.

The last call is the one that matters for a fresh machine. It rechecks the source hashes and goes over the slide map, the output files, query coverage, row counts, patient-series coverage, the metric records and the five images. Those images are extracted and compared, not replotted. Slide 2's BLAST output retains every reported local alignment and the top hit for each of the eight proteins. Keep the terminal output alongside the package if you are recording a run.

## Numbers to expect on slide 7

37 MIC-bearing isolates from 10 patient series, 287 driver-variant features. An E-test MIC of 8 µg/mL or more is the endpoint, which splits them 14 and 23. Pooled leave-one-series-out AUC should come out near 0.551 for the random forest and 0.286 for elastic-net logistic. Last digits can move with library versions, so do not chase a .002.

If the cohort does not match, look at `Ford2015_strain_crosswalk.tsv` before editing code. Every one of the eight known label differences is in there. The six rows without an MIC stay empty; do not assign them an outcome to make the table whole.

## When something breaks

- **Checksum mismatch.** Restore the original input from the ZIP. If you swapped a file deliberately, record the source and the reason, then rebuild `SOURCE_CHECKSUMS.tsv` and `INPUT_MANIFEST.tsv`.
- **R package not found.** Activate the Conda environment and confirm `Rscript` resolves inside it.
- **Odd cohort size or an unknown source ID.** Stop. The script fails on purpose when the 37-by-10 match changes, and the crosswalk is where to look.
- **Run interrupted.** Start `python run_all.py` again. Each script overwrites its own outputs from unchanged inputs.

## What this does and does not cover

It reproduces the bundled analyses and extracts the five slide images. Anything whose original code or input is missing stays marked historical in `METHODS.md`; we did not reconstruct it.

Only slides 2, 5, 6, 7 and 8 have images here. The slide 7 image keeps the value that was drawn, AUC 0.705; the rerun gives 0.551. They are kept apart in the manifest and in the result table, so neither gets mistaken for the other.
