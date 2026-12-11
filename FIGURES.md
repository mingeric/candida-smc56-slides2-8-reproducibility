# The five slide images

The images in `figures/` are the ones embedded in `data/presentation_source.pptx` for slides 2, 5, 6, 7 and 8, extracted byte for byte. Nothing in them was redrawn, and no label or axis was reconstructed from the data.

| Slide | File | What you are looking at |
|---|---|---|
| 2 | `figures/slide_2_original.png` | Sequence domains, Walker-A motifs, local BLASTP coverage, PF08691 scores |
| 5 | `figures/slide_5_original.png` | Oxidant target effects, genome-wide concordance, experimental contrasts |
| 6 | `figures/slide_6_original.png` | Biofilm expression trajectories, genome-wide omnibus LRT |
| 7 | `figures/slide_7_original.png` | Oxidative-stress effects, MIC observations, genotype-only model metrics |
| 8 | `figures/slide_8_original.png` | Genetic-screen coverage, compound screens, growth slopes, evidence calls |

Where the numbers behind each image live, which is a separate question from the pixels:

| Slide | Source data and output |
|---|---|
| 2 | `data/identity/`; `results/slide2_translation_audit.tsv`; `results/slide2_blastp_best_hit.tsv` |
| 5 | GSE275502 and GSE133611 files under `data/oxidative_stress/`; all-gene outputs in `results/` |
| 6 | `data/biofilm/GSE194223_Raw.Counts.Stp2.Biofilms.csv.gz`; `results/GSE194223_omnibus_lrt.tsv` |
| 7 | GSE159545 and Ford et al. files in `data/`; `results/GSE159545_interaction_targets.tsv`; `results/PRJNA257929_LOSO_metrics.tsv` |
| 8 | `data/genetics/`; `results/Xu2007_target_audit.tsv` |

`FIGURE_MANIFEST.tsv` records the slide, pixel dimensions and SHA-256 for each file. `python extract_original_visuals.py` regenerates them from the deck, and `run_all.py` calls that step after the analyses. Extraction is all it does; no plot is built from numbers.

## Why slide 7 shows a number you will not find in `results/`

The image reports a random-forest AUC of 0.705 on 31 isolates from 9 patient series. The isolate list and the split file behind it are gone. The rerun in this folder uses the 37 matched isolates from 10 series and lands at 0.551. We left the image as drawn, so both numbers exist in the package and each is labelled where it appears. Cite `results/PRJNA257929_LOSO_metrics.tsv` if you need the reproducible one.
