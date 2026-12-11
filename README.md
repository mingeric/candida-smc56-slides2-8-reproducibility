# Candida SMC5/6 slides 2-8: reproduction package

Everything needed to re-run the checks behind the deck is in this folder: inputs, analysis code, reference outputs and run notes. Nothing is fetched at run time apart from the Conda packages, so the folder works offline once the environment exists.

`figures/` holds the five slide images as they appear in `data/presentation_source.pptx`. `extract_original_visuals.py` pulls them out again and `FIGURE_MANIFEST.tsv` records their pixel sizes and SHA-256 values. The slide 7 image was drawn with an older AUC (0.705) than the rerun produces, and `FIGURES.md` says which number to cite.

## Running it on another machine

Use Miniforge or Miniconda on macOS or Linux, or WSL2 on Windows. From this folder:

```bash
conda env create -f environment.yml
conda activate candida-analysis
python verify_package.py
python run_all.py
python verify_package.py --results
```

The environment file brings in DESeq2, limma, edgeR, scikit-learn, and the readers for xlsx, xls and pptx. `run_all.py` checks every input hash before it touches the data, then runs the analyses and rewrites `results/` and `INPUT_MANIFEST.tsv`. If the environment is already there, update it with `conda env update -f environment.yml --prune`.

## What is in here

- `data/`: deposited count matrices, the Ford 2015 workbook and article XML, genotype and MIC sheets, sequence audit tables, the Xu 2007 supplement, and the source deck.
- `figures/`: the five embedded slide images, unchanged.
- `extract_original_visuals.py`, `FIGURES.md`, `FIGURE_MANIFEST.tsv`: extraction code, plus the record of where each image came from.
- `*.py` and `*.R`: the analysis scripts that `run_all.py` calls.
- `results/`: outputs from the completed run, including the all-gene tables and the leave-one-series-out predictions.
- `METHODS.md`, `SOP.md`: what each analysis does, and how to run and check it.
- `DATA_SOURCES.tsv`, `SOURCE_CHECKSUMS.tsv`, `INPUT_MANIFEST.tsv`: accessions, hashes and the file inventory.

Slide 2 output lands in `results/slide2_translation_audit.tsv` and the two BLAST tables. That search runs against the bundled FASTAs, so no online database is involved. The slide 5 author-workbook recheck is `recompute_gse133611_author.py`, which retests the six normalised WT replicates over 6,079 genes.

## Slide 7: the MIC model

The 0.705 AUC on the slide came from a 31-isolate subset, and both the list of isolates and the split file are gone. Instead of chasing that number, the package takes every isolate that has both a published E-test MIC and a published driver genotype: 37 isolates from 10 patient series. Each patient series is held out whole in turn, and two fixed models are scored on the held-out isolates. Holding out whole series means isolates from one patient never sit on both sides of a split.

The endpoint is MIC >= 8 ug/mL, a cut used for description here; it is not a CLSI susceptibility category. Model performance is weak: AUC 0.551 for the random forest and 0.286 for elastic-net logistic regression. Patient-cluster bootstrap intervals and the per-isolate out-of-fold predictions are in `results/PRJNA257929_LOSO_metrics.tsv` and `results/PRJNA257929_leave_one_series_out_predictions.tsv`.

## Where the inputs came from

Primary records are bundled so the package runs without a network. Accessions and citations are in `DATA_SOURCES.tsv`. Eight source labels differ between the article table and the genotype workbook; `data/clinical_isolates/Ford2015_strain_crosswalk.tsv` resolves each one. A SHA-256 mismatch stops the run before any analysis. If you change a file under `data/`, say why and regenerate the checksum ledger, or the next run will fail.
