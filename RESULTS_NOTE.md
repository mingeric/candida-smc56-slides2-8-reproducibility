# Rerun results

`run_all.py` produces these from the bundled files. They are reference values from a completed run; expect small last-digit drift between library versions.

**Slide 5, GSE275502.** 19,404 gene-contrast rows. H2O2 gives SMC5 and NSE3; tBHP gives NSE2/MMS21, NSE3 and NSE4. These come from the independent test written into the included script. The slide's original analysis cannot be reproduced, because its code is missing.

**Slide 5, GSE133611.** Six normalised QMY23 WT replicates, retested across 6,079 genes with usable statistics. No SMC5/6 or NSE target reaches BH q<0.05. C3_06260C comes closest (p=0.00145, q=0.108) and is still unassigned.

**Slide 6, GSE194223.** Genotype x oxygen x time likelihood-ratio model: SMC5 q=1.75e-4, SMC6 q=7.39e-3, NSE3 q=3.06e-3, NSE4 q=2.29e-2. C3_06260C (q=0.0451) and C5_04310W (q=0.00976) also clear q<0.05 without a subunit assignment.

**Slide 7, GSE159545.** MMS21 copper-fluconazole interaction at 7 h: -0.994 log2, p=0.0061, q=0.0285 within the time point, q=0.146 across all gene-time tests.

**Slide 7, MIC cohort.** 37 isolates from 10 patient series, 14 at MIC >= 8 µg/mL and 23 below. Pooled leave-one-series-out AUC 0.551 for the random forest (95% interval 0.232-0.665) and 0.286 for elastic-net logistic regression (0.024-0.461). The older 0.705 stays out of the results because the subset list and split file for it are missing.

**Slide 8, Xu 2007.** The audit of the source table supports SMC5 with 74 challenges, labels the putative SMC6 locus RHC18, finds NSE1 and NSE3 absent from the library, and finds no NSE2 ortholog label.

`METHODS.md` covers sources and models. `SOP.md` covers commands and checks.
