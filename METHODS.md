# Methods, slide by slide

Every input, accession and hash sits in `DATA_SOURCES.tsv` and `SOURCE_CHECKSUMS.tsv`. `run_all.py` reruns whatever can be rerun from the bundled raw data. The tables that came out of sequence work or literature reading are shipped as produced, with a note on where the rows came from, because the original search commands for those were never archived.

## Slide 2: which loci are really there

The eight CDSs were pulled from two project SnapGene records at the coordinates in `data/identity/Ca_sequence_provenance_validation.tsv`. `recompute_slide2_sequence_qc.py` translates each with the standard code and demands an exact match to the supplied protein FASTA, then translates again with *C. albicans* code 12 to confirm that each difference is a CTG codon read as serine. Lengths and SHA-256 go into the output. Assembly 22 identifiers are mapped in `data/identity/CANDIDA_A22_ORF19_CROSSWALK.tsv`.

The bundled profile scan finds the expected Pfam domains for SMC5, SMC6 and NSE1-NSE4, and the archived table is included so you can see that for yourself. Neither candidate-labelled protein hits PF08691 (the Nse5/Nse6 family) or the other six profiles at E <= 10. For a check that runs from the package, `recompute_slide2_blast.py` builds a local BLAST database from four curated UniProt entries (S. cerevisiae and S. pombe Nse5/Nse6) and searches all eight proteins with SEG masking, giving identity, alignment length, query coverage, E-value and bit score.

Those alignments are short. CaNSE5 covers 12 aa (1.75% of the query, E=0.22); CaNSE6 covers 85 aa (16.1%, E=4.5). Neither is much of a case for an Nse5/Nse6 ortholog. The slide's bitscores of 6.0 and -1.6 came from a database and a command line we no longer have, so we do not present them as reproduced. The BLAST run above is the replacement, and it is repeatable.

## Slide 5: oxidant exposure

GSE275502 gives SC5314 counts after 15 minutes of 0.5 mM H2O2 or tert-butyl hydroperoxide, three libraries per arm. GSE133611 is a different strain and design: QMY23, 0.4 mM tBOOH, one hour. Its author workbook is bundled.

For GSE275502 we sum the A and B alleles into loci, take log2(CPM + 1), and run Welch's t-test three ways: H2O2 against control, tBHP against control, and the two treatments against each other, with BH applied inside each contrast. Nothing is filtered out, so the table has 19,404 gene-contrast rows. The rerun finds SMC5 and NSE3 under H2O2, and NSE2/MMS21, NSE3 and NSE4 under tBHP. The slide lists more hits than that, and we cannot say why, because the script that produced them is gone. Treat the rerun as an independent analysis of the same data.

The GSE133611 check (`recompute_gse133611_author.py`) takes the six normalised WT replicates from the workbook, computes treated-minus-control log2 differences, runs Welch's t-test and applies BH over the 6,079 genes with usable statistics. No SMC5/6 or NSE target reaches q<0.05. The nearest is C3_06260C at log2 difference 0.620 (p=0.00145, q=0.108), still unassigned and still short of the genome-wide bar. Strain, dose and exposure time all differ from GSE275502, which is why the two are never pooled.

## Slide 6: biofilm factorial model

GSE194223 has 36 libraries: wild type and stp2Δ, normoxia or hypoxia, 8, 24 and 48 hours, three replicates each. Allele counts are summed by locus. DESeq2 fits `~ genotype * oxygen * time` and a likelihood-ratio test compares it with the additive model, with BH across 6,177 expressed loci. Four subunits clear q<0.05: SMC5 (q=1.75e-4), SMC6 (7.39e-3), NSE3 (3.06e-3) and NSE4 (2.29e-2). C3_06260C (q=0.0451) and C5_04310W (q=0.00976) clear it too and are still unassigned. Raw counts and the full test output are in the folder.

## Slide 7: copper, fluconazole, and the MIC question

### The interaction

GSE159545 has SC5314 counts after 10 µM CuSO4, 50 µM fluconazole, both, or vehicle, sampled from 0.25 to 7 hours, three replicates per condition. Per time point, `reanalyze_GSE159545_interaction.R` filters with edgeR `filterByExpr`, fits limma-voom to `~ cu * flu` and tests the interaction coefficient. We report BH twice: inside each time point, and across all gene-time tests, because the two answer different questions.

At 7 hours the MMS21 interaction estimate is -0.994 log2 units (p=0.0061). Within that time point q=0.0285, which is the figure annotated on the slide. Across the six-time-point family q=0.146, so it does not survive the wider correction. Both numbers belong in the record.

### The MIC cohort

MICs come from Table 1 of Ford et al. (2015); driver genotypes come from the Fig. 5 source workbook. The table lists 43 isolates and 37 of them have an E-test MIC. The genotype sheets carry patient series and isolate IDs, and eight labels disagree between the two sources: seven `TP`-prefixed workbook IDs, plus one patient-14 isolate written as 2240 in one place and 2440 in the other. Table 1 and BioSample SAMN02980802 both say 2440, collected 1996-01-03, so that is what the crosswalk uses. All 37 MIC-bearing isolates then match a genotype record, spread over 10 series. The six rows without an MIC are excluded and get no outcome assigned.

The endpoint is MIC >= 8 µg/mL: 14 above, 23 below. That is a cut we chose to make the question answerable, and it is not a clinical susceptibility category. Features are the 287 distinct mutation positions in the published driver-call workbook, coded present or absent per isolate, fixed before any model is fit. Inside each fold, invariant predictors are dropped using training data only. Each patient series is held out in turn; two fixed models are fit, a 500-tree random forest and elastic-net logistic regression (l1 ratio 0.5, C=0.1). Out-of-fold probabilities are pooled per isolate for AUC, and the interval resamples patient series (5,000 draws, seed 20261211).

Random forest: AUC 0.551, patient-cluster bootstrap 95% interval 0.232-0.665. Elastic-net logistic: 0.286, interval 0.024-0.461. Neither supports using these variants to predict MIC in an unseen series, at least not with 37 isolates. The 0.705 from the slide came from a 31-isolate subset whose membership and split file are missing, so we do not claim to have reproduced it. `recompute_prjna257929_mic.py` builds the full matched cohort and every prediction behind these numbers.

## Slide 8: what the published screens actually cover

The slide cites Xu et al. 2007 (PMID 17604452), Oh et al. 2010 (PMID 20949076), Segal et al. 2018 (PMID 30377286) and Fu et al. 2021 (PMID 34764269). The Xu supplement and a locus-level audit of it are bundled. Xu's putative SMC6 locus is labelled RHC18. NSE1 and NSE3 are missing from that library, NSE2 carries no ortholog label, and SMC5 and NSE4 (QRI2) are present. Fu's GRACE record covers the same experiments, so we count it once. We did not rerun the published growth assays; the source table is preserved and the identifier reconciliation is what the audit adds.

## What we did not rerun

Raw data reruns cover slides 5, 6 and both slide 7 analyses. Slide 2's sequence and domain tables and slide 8's literature reconciliation are source tables with provenance attached. The old slide 2 similarity scores and the original slide 5 hit list stay marked historical, since the inputs or code behind them are not in the archive. Nothing gets filled in by guesswork.
