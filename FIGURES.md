# Existing slide visuals

The package contains the visual assets embedded in the supplied presentation on slides 2, 5, 6, 7 and 8. Each PNG is extracted byte-for-byte from `data/presentation_source.pptx`; no values, labels, marks or layout are redrawn or inferred.

| Slide | File | Contents in the original image |
|---|---|---|
| 2 | `figures/slide_2_original.png` | Sequence domains, Walker-A motifs, local BLASTP coverage and PF08691 score comparison |
| 5 | `figures/slide_5_original.png` | Oxidant target effects, genome-wide concordance and experimental contrasts |
| 6 | `figures/slide_6_original.png` | Biofilm expression trajectories and genome-wide omnibus LRT results |
| 7 | `figures/slide_7_original.png` | Oxidative-stress effects, MIC observations and genotype-only model metrics |
| 8 | `figures/slide_8_original.png` | Genetic-screen record coverage, compound screens, growth slopes and evidence calls |

The source image for each file is the original presentation. Related reanalysis outputs are listed below; they are separate records and are not claimed to have generated the original pixels.

| Slide | Related source data and reanalysis outputs |
|---|---|
| 2 | `data/identity/`; `results/slide2_translation_audit.tsv`; `results/slide2_blastp_best_hit.tsv` |
| 5 | GSE275502 and GSE133611 files in `data/oxidative_stress/`; corresponding all-gene outputs in `results/` |
| 6 | `data/biofilm/GSE194223_Raw.Counts.Stp2.Biofilms.csv.gz`; `results/GSE194223_omnibus_lrt.tsv` |
| 7 | GSE159545 and Ford et al. source files in `data/`; outputs in `results/GSE159545_interaction_targets.tsv` and `results/PRJNA257929_LOSO_metrics.tsv` |
| 8 | `data/genetics/`; `results/Xu2007_target_audit.tsv` |

`FIGURE_MANIFEST.tsv` records each image's source slide, pixel dimensions and SHA-256. Run `python extract_original_visuals.py` to extract the same embedded images again. `run_all.py` performs this extraction after the analyses. The extraction step preserves the original assets; it does not rerender a chart from data.

## Slide 7 value discrepancy

The embedded slide 7 image reports random-forest AUC 0.705 using 31 isolates and 9 patient series. Its original sample list and split record are unavailable. The bundled, reproducible reanalysis uses the matched 37 isolates from 10 patient series and reports AUC 0.551. The image is retained unchanged as a source artifact; its 0.705 value is not the reanalysis result. Use `results/PRJNA257929_LOSO_metrics.tsv` for the reproducible metric.
