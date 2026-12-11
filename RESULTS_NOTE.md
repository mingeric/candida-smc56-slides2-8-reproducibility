# Results from the bundled reruns

`run_all.py` regenerates these results from the bundled files. Values below are reference checks from the completed package run.

- **Slide 5, GSE275502:** 19,404 gene-contrast rows. H2O2 target hits: SMC5 and NSE3. tBHP target hits: NSE2/MMS21, NSE3 and NSE4. These come from an independent test defined in the included script; they do not reproduce the unavailable historical slide 5 analysis.
- **Slide 5, GSE133611:** the six normalized QMY23 WT replicates were retested across 6,079 genes with finite statistics. No SMC5/6 or NSE target passes BH q<0.05. C3_06260C has the lowest target p-value (0.00145; q=0.108) and remains unassigned.
- **Slide 6, GSE194223:** the genotype x oxygen x time likelihood-ratio model identifies SMC5 (q=1.75e-4), SMC6 (7.39e-3), NSE3 (3.06e-3) and NSE4 (2.29e-2). C3_06260C and C5_04310W also pass q<0.05 but have no assigned subunit identity.
- **Slide 7, GSE159545:** the MMS21 Cu x fluconazole interaction at 7 h is -0.994 log2 (p=0.0061; within-time q=0.0285; across all gene-time tests q=0.146).
- **Slide 7, published MIC/genotype cohort:** 37 isolates from 10 patient series; 14 have E-test MIC >=8 µg/mL and 23 are below it. Pooled leave-one-series-out AUC is 0.551 for random forest (patient-cluster bootstrap 95% interval 0.232-0.665) and 0.286 for elastic-net logistic regression (0.024-0.461). The old 0.705 subset result is not carried forward because its sample membership and split file are missing.
- **Slide 8, Xu 2007:** the source-table audit supports SMC5 (74 challenges), labels the putative SMC6 locus RHC18, finds NSE1 and NSE3 absent from the library, and finds no NSE2 ortholog label.

For source details and methods, see `METHODS.md`. For the commands and checks, see `SOP.md`.
