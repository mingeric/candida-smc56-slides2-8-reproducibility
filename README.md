# Candida SMC5/6, slides 2-8

This folder exists so someone else can rerun what the slides claim without emailing us for files. The inputs, the code and one set of outputs are all here. Once the Conda environment is built it runs offline.

One thing trips people up: the five pictures in `figures/` are the images embedded in `data/presentation_source.pptx`, cut out byte for byte. We did not regenerate them from the data. So they show what the deck showed, and the slide 7 image still carries the old AUC of 0.705, while the rerun in this folder gives 0.551. `FIGURES.md` goes through that. If you need the reproducible metric, take it from `results/PRJNA257929_LOSO_metrics.tsv`.

## Rerunning it

Miniforge or Miniconda on macOS or Linux; on Windows, WSL2. From this folder:

```bash
conda env create -f environment.yml
conda activate candida-analysis
python verify_package.py
python run_all.py
python verify_package.py --results
```

`environment.yml` pulls in DESeq2, limma, edgeR, scikit-learn and the readers for xlsx, xls and pptx, which is most of the wait on a cold machine. If you have built the environment before, `conda env update -f environment.yml --prune` is faster.

`run_all.py` hashes every input first and stops if anything has drifted; only then does it run the analyses, rewrite `results/` and refresh `INPUT_MANIFEST.tsv`. The two `verify_package.py` calls bracket that, so you can tell whether a failure came from the inputs or from the run.

## What is where

- `data/`: the deposited count matrices, the Ford 2015 workbook and article XML, genotype and MIC sheets, the sequence audits, the Xu 2007 supplement, and the source deck itself.
- `figures/`: the five slide images, untouched.
- `extract_original_visuals.py`, `FIGURES.md`, `FIGURE_MANIFEST.tsv`: the extraction code and the record of what came from where.
- `*.py`, `*.R`: the analysis scripts, one per analysis, all called from `run_all.py`.
- `results/`: what a completed run produces, including the all-gene tables and the leave-one-series-out predictions.
- `METHODS.md`, `SOP.md`: methods per slide, then the run and check procedure.
- `DATA_SOURCES.tsv`, `SOURCE_CHECKSUMS.tsv`, `INPUT_MANIFEST.tsv`: accessions, hashes, inventory.

Slide 2 writes `results/slide2_translation_audit.tsv` plus two BLAST tables. That search runs against the bundled FASTAs, so no online database and no version drift. Slide 5's second dataset is handled by `recompute_gse133611_author.py`, which takes the six normalised WT replicates out of the author workbook and retests them across 6,079 genes.

## Slide 7, where the numbers moved

The 0.705 on the slide came from 31 isolates. The list of which isolates, and the file that defined the train/test split, are both gone. So we rebuilt the cohort from published records: every isolate with both an E-test MIC and a driver genotype, which comes to 37 isolates across 10 patient series. Each series is held out whole, so isolates from the same patient never land on both sides of a split.

The endpoint is MIC >= 8 ug/mL. We use that as a working cut, not as a CLSI category. Performance is poor: AUC 0.551 for the random forest, 0.286 for elastic-net logistic regression. With 37 isolates across 10 series, that is what the data support, and we report it as such. Intervals and per-isolate predictions are in `results/PRJNA257929_LOSO_metrics.tsv` and `results/PRJNA257929_leave_one_series_out_predictions.tsv`.

## Provenance

The primary records are bundled so nothing depends on a live download. Accessions and citations are in `DATA_SOURCES.tsv`. Eight labels disagree between the article table and the genotype workbook; `data/clinical_isolates/Ford2015_strain_crosswalk.tsv` resolves each one and says which source we followed. A hash mismatch stops the run before any analysis starts. If you change something under `data/` on purpose, write down why and rebuild the checksum ledger, otherwise your next run will fail at the door.
