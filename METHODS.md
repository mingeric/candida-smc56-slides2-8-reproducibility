# Methods and findings for slides 2-8

The source files, exact accessions and checksums are listed in `DATA_SOURCES.tsv` and `SOURCE_CHECKSUMS.tsv`. `run_all.py` reruns the analyses that use bundled raw data. The tables that were already derived from sequence or literature audits are included with their source notes.

## Slide 2: sequence identity and candidate assignment

The eight coding sequences were extracted from two project SnapGene records at the coordinates listed in `data/identity/Ca_sequence_provenance_validation.tsv`. `recompute_slide2_sequence_qc.py` translates each CDS with the standard code and confirms an exact match to the supplied protein FASTA. It then translates with *C. albicans* code 12 and checks that every change is a CTG codon read as serine rather than leucine. The script also records lengths and SHA-256 hashes. Assembly 22 identifiers are mapped in `data/identity/CANDIDA_A22_ORF19_CROSSWALK.tsv`.

The bundled profile scan supports SMC5, SMC6 and NSE1-NSE4 through their expected Pfam domains. Neither candidate-labelled protein has a reported hit to PF08691 (Nse5/Nse6 family) or the other six profiles at E <= 10. The archived profile table is included as evidence. To make a comparable sequence check runnable from the package, `recompute_slide2_blast.py` builds a local BLAST database from four curated UniProt references (S. cerevisiae and S. pombe Nse5/Nse6) and searches all eight project proteins with SEG masking. The output reports identity, alignment length, query coverage, E-value and bit score. Candidate best matches are short and weak (CaNSE5: 12 aa, 1.75% query coverage, E=0.22; CaNSE6: 85 aa, 16.1% coverage, E=4.5), so neither is supported as an Nse5/Nse6 ortholog by this comparison. The old 6.0 and -1.6 slide bitscores used an unarchived database and command and are not claimed as reproduced; the packaged BLAST comparison replaces them with an explicit, repeatable test.

## Slide 4: construct record

The deck documents construct names and experimental stages. This is a source-record review, not an expression analysis. A band near a predicted molecular mass does not establish identity; immunodetection or peptide mass spectrometry would be needed. No purified, identified complex is reported in the deck. `SOP.md` describes the sequence and experimental records needed to assess such claims.

## Slide 5: oxidative-stress transcript changes

GSE275502 contains SC5314 counts following 0.5 mM H2O2 or tert-butyl hydroperoxide (tBHP) for 15 minutes, with three libraries per arm. GSE133611 is a separate QMY23 experiment with 0.4 mM tBOOH for one hour; the author’s result workbook is included.

For GSE275502, the script sums A/B alleles to loci, calculates log2(CPM + 1), and runs Welch’s two-sample t-test for H2O2 versus control, tBHP versus control, and H2O2 versus tBHP. BH adjustment is done within each contrast. All tested loci are retained (19,404 gene-contrast rows). The rerun identifies SMC5 and NSE3 under H2O2, and NSE2/MMS21, NSE3 and NSE4 under tBHP. The original slide lists additional hits. Its analysis script and settings were not retained, so these rerun results are reported as an independent analysis and do not replace the slide’s historical values.

For GSE133611, `recompute_gse133611_author.py` extracts the six normalized QMY23 WT replicate values from the author workbook, calculates treated-minus-control log2 differences, runs Welch’s t-test, and applies BH across the 6,079 genes with finite test statistics. No SMC5/6 or NSE target passes q<0.05. The strongest of these target-level changes is C3_06260C (log2 difference 0.620, p=0.00145, q=0.108); it remains unassigned and does not pass the genome-wide threshold. This author workbook analysis stays separate from GSE275502 because strain, dose and exposure time differ.

## Slide 6: biofilm factorial analysis

GSE194223 contains 36 libraries: wild type and stp2Δ under normoxia or hypoxia at 8, 24 and 48 hours, with three replicates per condition. Allele counts are summed by locus. DESeq2 fits the full `~ genotype * oxygen * time` model and compares it with the additive model by likelihood-ratio test; BH adjustment is across 6,177 expressed loci. SMC5 (q=1.75e-4), SMC6 (7.39e-3), NSE3 (3.06e-3) and NSE4 (2.29e-2) pass q<0.05. C3_06260C (q=0.0451) and C5_04310W (q=0.00976) also pass, but remain unassigned. Raw counts and complete test output are bundled.

## Slide 7: drug interaction and MIC prediction

### Cu x fluconazole interaction

GSE159545 provides SC5314 raw counts after 10 µM CuSO4, 50 µM fluconazole, both agents or vehicle, sampled from 0.25 to 7 hours with three replicates per condition. At each time point, `reanalyze_GSE159545_interaction.R` applies edgeR `filterByExpr`, fits limma-voom to `~ cu * flu`, and tests the interaction coefficient. BH correction is reported within each time point and across all gene-time tests.

At 7 hours, the MMS21 interaction estimate is -0.994 log2 units (p=0.0061; q=0.0285 within that time point; q=0.146 across the six-time-point family). The within-time-point q-value matches the slide annotation. The broader adjustment does not pass 0.05.

### Published genotype and MIC cohort

The MIC observations were extracted from Table 1 of Ford et al. (2015); persistent-driver genotype calls came from the article’s Fig. 5 source workbook. The article table has 43 isolates, of which 37 have an E-test MIC. Genotype sheets identify patient series and isolate IDs. Eight source-label differences are resolved in the explicit crosswalk: seven `TP`-prefixed workbook IDs and the patient-14 `2240`/`2440` discrepancy. For the latter, article Table 1 and BioSample SAMN02980802 agree on 2440 and collection date 1996-01-03. All 37 MIC-bearing isolates match a genotype record across 10 patient series. Six additional article rows have no MIC and are excluded from modeling; they are not assigned an outcome.

The binary endpoint is E-test MIC >=8 µg/mL (14 high-MIC and 23 below-threshold isolates). This is a descriptive cutoff for this analysis, not a clinical susceptibility category. Features are the 287 distinct mutation positions listed in the published driver-call workbook; each is coded present/absent by isolate. This source-defined feature panel is fixed before fitting. Within each fold, invariant predictors are removed using training data only. For each patient series in turn, all its isolates are held out and two fixed models are fit: a 500-tree random forest and elastic-net logistic regression (l1 ratio 0.5, C=0.1). Per-isolate out-of-fold probabilities are pooled to calculate AUC. The 95% interval resamples patient series (5,000 draws, seed 20261211).

Random-forest AUC is 0.551 (patient-cluster bootstrap 95% interval 0.232-0.665); elastic-net logistic AUC is 0.286 (0.024-0.461). These results do not support useful out-of-series prediction in this small cohort. The earlier 0.705 AUC was calculated on a 31-isolate subset, but its membership and split record are unavailable; it is not claimed as reproduced. The all-available matched cohort and its complete predictions are generated by `recompute_prjna257929_mic.py`.

## Slide 8: published genetic screens

The slide cites Xu et al. 2007 (PMID 17604452), Oh et al. 2010 (PMID 20949076), Segal et al. 2018 (PMID 30377286) and Fu et al. 2021 (PMID 34764269). The Xu supplement and the locus-level audit are included. Xu’s putative SMC6 locus is labelled RHC18; NSE1 and NSE3 are absent from the library; NSE2 has no ortholog label; SMC5 and NSE4 (QRI2) are represented. Fu’s GRACE record overlaps the same experiments and is not counted as an independent screen. The package does not rerun the published growth assays; it preserves the source table and reports the identifier-level reconciliation.

## What is carried forward

Raw-data reruns are provided for slides 5, 6 and both slide 7 analyses. Slide 2 sequence/domain audit tables and slide 8 literature reconciliation are supplied as traceable source tables. Historical slide 2 similarity scores and the original slide 5 hit list remain labeled as historical because their original search inputs or code were not archived. No inferred values are substituted for missing records.
