# Slide images

The package carries the images embedded in the source deck for slides 2, 5, 6, 7 and 8. Each PNG is cut straight out of `data/presentation_source.pptx`; nothing in them was redrawn or reconstructed from data.

| Slide | File | What the image shows |
|---|---|---|
| 2 | `figures/slide_2_original.png` | Sequence domains, Walker-A motifs, local BLASTP coverage, PF08691 score comparison |
| 5 | `figures/slide_5_original.png` | Oxidant target effects, genome-wide concordance, experimental contrasts |
| 6 | `figures/slide_6_original.png` | Biofilm expression trajectories, genome-wide omnibus LRT results |
| 7 | `figures/slide_7_original.png` | Oxidative-stress effects, MIC observations, genotype-only model metrics |
| 8 | `figures/slide_8_original.png` | Genetic-screen coverage, compound screens, growth slopes, evidence calls |

The data and results behind each slide, which were produced separately from the images:

| Slide | Source data and reanalysis output |
|---|---|
| 2 | `data/identity/`; `results/slide2_translation_audit.tsv`; `results/slide2_blastp_best_hit.tsv` |
| 5 | GSE275502 and GSE133611 files in `data/oxidative_stress/`; all-gene outputs in `results/` |
| 6 | `data/biofilm/GSE194223_Raw.Counts.Stp2.Biofilms.csv.gz`; `results/GSE194223_omnibus_lrt.tsv` |
| 7 | GSE159545 and Ford et al. files in `data/`; `results/GSE159545_interaction_targets.tsv`; `results/PRJNA257929_LOSO_metrics.tsv` |
| 8 | `data/genetics/`; `results/Xu2007_target_audit.tsv` |

`FIGURE_MANIFEST.tsv` gives each image's slide, pixel dimensions and SHA-256. `python extract_original_visuals.py` pulls the same five images back out; `run_all.py` calls it after the analyses. Extraction is all it does: no chart is regenerated from numbers.

## The slide 7 AUC on the image

The image reports random-forest AUC 0.705 on 31 isolates from 9 patient series. The isolate list and split file for that number no longer exist. The rerun in this package uses the 37 matched isolates from 10 patient series and gets 0.551. The image stays as it was drawn, and its 0.705 is not a result of the rerun. For the reproducible figure use `results/PRJNA257929_LOSO_metrics.tsv`.
