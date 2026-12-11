# Methods and findings

Input files, accessions and hashes are in `DATA_SOURCES.tsv` and `SOURCE_CHECKSUMS.tsv`. `run_all.py` reruns the analyses that work from bundled raw data. Tables that came out of sequence or literature audits are shipped as they were produced, with notes on where each row came from.

## Slide 2: sequence identity and candidate assignment

The eight CDSs come from two project SnapGene records, at the coordinates in `data/identity/Ca_sequence_provenance_validation.tsv`. `recompute_slide2_sequence_qc.py` translates each one with the standard code and requires an exact match to the supplied protein FASTA, then translates again with *C. albicans* code 12 and confirms that every difference sits in a CTG codon read as serine. Lengths and SHA-256 values are written out alongside. Assembly 22 identifiers are mapped in `data/identity/CANDIDA_A22_ORF19_CROSSWALK.tsv`.

The bundled profile scan finds the expected Pfam domains for SMC5, SMC6 and NSE1-NSE4. Neither of the two candidate-labelled proteins hits PF08691 (Nse5/Nse6 family) or the other six profiles at E <= 10; the archived profile table is included so that can be checked. For a sequence test that runs from the package itself, `recompute_slide2_blast.py` builds a local BLAST database from four curated UniProt entries (S. cerevisiae and S. pombe Nse5/Nse6) and searches all eight proteins with SEG masking, reporting identity, alignment length, query coverage, E-value and bit score.

The best hits for the two candidates are short. CaNSE5 aligns over 12 aa (1.75% coverage, E=0.22) and CaNSE6 over 85 aa (16.1% coverage, E=4.5). On that evidence neither is an Nse5/Nse6 ortholog. The slide's old bitscores (6.0 and -1.6) came from a database and command that were not kept, so they are not presented as reproduced; the packaged BLAST run is the repeatable replacement.

## Slide 5: oxidative-stress transcript changes

GSE275502 has SC5314 counts after 0.5 mM H2O2 or tert-butyl hydroperoxide (tBHP) for 15 minutes, three libraries per arm. GSE133611 is a separate QMY23 experiment, 0.4 mM tBOOH for one hour, and the author's result workbook is included.

For GSE275502 the script sums A/B alleles into loci, takes log2(CPM + 1), and runs Welch's two-sample t-test for H2O2 against control, tBHP against control, and H2O2 against tBHP, with BH adjustment inside each contrast. All tested loci stay in the output: 19,404 gene-contrast rows. The rerun picks up SMC5 and NSE3 under H2O2, and NSE2/MMS21, NSE3 and NSE4 under tBHP. The slide lists more hits than that. Its script and settings are gone, so the rerun is reported as an independent analysis and does not stand in for the slide's original values.

For GSE133611, `recompute_gse133611_author.py` pulls the six normalised QMY23 WT replicate values out of the workbook, computes treated-minus-control log2 differences, runs Welch's t-test, and applies BH across the 6,079 genes with finite statistics. No SMC5/6 or NSE target reaches q<0.05. The closest is C3_06260C (log2 difference 0.620, p=0.00145, q=0.108), still unassigned and still short of the genome-wide threshold. Strain, dose and exposure time all differ from GSE275502, so the two are kept apart.

## Slide 6: biofilm factorial analysis

GSE194223 has 36 libraries: wild type and stp2Δ under normoxia or hypoxia at 8, 24 and 48 hours, three replicates per condition. Allele counts are summed by locus, DESeq2 fits the full `~ genotype * oxygen * time` model, and a likelihood-ratio test compares it with the additive model; BH adjustment covers 6,177 expressed loci. Four subunits come through: SMC5 (q=1.75e-4), SMC6 (7.39e-3), NSE3 (3.06e-3) and NSE4 (2.29e-2). C3_06260C (q=0.0451) and C5_04310W (q=0.00976) also pass q<0.05 but have no assigned subunit. Raw counts and the full test output are bundled.

## Slide 7: drug interaction and MIC prediction

### Cu x fluconazole interaction

GSE159545 has SC5314 raw counts after 10 µM CuSO4, 50 µM fluconazole, both, or vehicle, sampled from 0.25 to 7 hours with three replicates per condition. Per time point, `reanalyze_GSE159545_interaction.R` applies edgeR `filterByExpr`, fits limma-voom to `~ cu * flu`, and tests the interaction coefficient. BH correction is reported twice: within each time point, and across all gene-time tests.

At 7 hours the MMS21 interaction estimate is -0.994 log2 units (p=0.0061). Within that time point q=0.0285, which is the value annotated on the slide. Across the six-time-point family q=0.146, so the wider correction does not reach 0.05.

### Published genotype and MIC cohort

MICs were taken from Table 1 of Ford et al. (2015) and the persistent-driver genotype calls from the Fig. 5 source workbook. The article table lists 43 isolates and 37 of them have an E-test MIC. Genotype sheets carry patient series and isolate IDs. Eight labels differ between the two sources and are resolved in the crosswalk: seven `TP`-prefixed workbook IDs, plus 2240/2440 for patient 14. For that last one, Table 1 and BioSample SAMN02980802 both give 2440, collected 1996-01-03. All 37 MIC-bearing isolates match a genotype record, spread over 10 patient series. The six article rows without an MIC are left out of the models and get no outcome.

The binary endpoint is MIC >= 8 µg/mL: 14 isolates above the cut and 23 below. That cut is descriptive for this analysis and is not a clinical susceptibility category. Features are the 287 distinct mutation positions in the published driver-call workbook, coded present or absent per isolate; the panel is fixed before any fitting. Inside each fold, invariant predictors are dropped using training data only. Each patient series is held out in turn and two fixed models are fit: a 500-tree random forest and elastic-net logistic regression (l1 ratio 0.5, C=0.1). Per-isolate out-of-fold probabilities are pooled for AUC, and the 95% interval resamples patient series (5,000 draws, seed 20261211).

Random forest reaches AUC 0.551 (patient-cluster bootstrap 95% interval 0.232-0.665) and elastic-net logistic 0.286 (0.024-0.461). At this cohort size that is not enough for out-of-series prediction. The earlier 0.705 was computed on a 31-isolate subset whose membership and split record are unavailable, so it is not claimed as reproduced. `recompute_prjna257929_mic.py` builds the full matched cohort and every prediction from it.

## Slide 8: published genetic screens

The slide cites Xu et al. 2007 (PMID 17604452), Oh et al. 2010 (PMID 20949076), Segal et al. 2018 (PMID 30377286) and Fu et al. 2021 (PMID 34764269). The Xu supplement and the locus-level audit are bundled. Xu's putative SMC6 locus carries the label RHC18; NSE1 and NSE3 are missing from the library; NSE2 has no ortholog label; SMC5 and NSE4 (QRI2) are present. Fu's GRACE record covers the same experiments, so it is not counted as a second screen. The published growth assays were not rerun here; the source table is preserved and the identifier reconciliation reported.

## What was not recomputed

Raw-data reruns cover slides 5, 6 and both slide 7 analyses. Slide 2's sequence and domain tables and slide 8's literature reconciliation are shipped as source tables with their provenance. The old slide 2 similarity scores and the original slide 5 hit list stay labelled historical, because the inputs or code behind them were not archived. Where a record is missing, no substitute value is supplied.
