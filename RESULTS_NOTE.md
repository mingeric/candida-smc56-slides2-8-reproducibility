# Rerun results

`run_all.py` regenerates every number below from the bundled files. These are reference values from a completed run; small last-digit drift between library versions is expected.

**Slide 5, GSE275502.** 19,404 gene-contrast rows. Under H2O2: SMC5 and NSE3. Under tBHP: NSE2/MMS21, NSE3 and NSE4. These come from the independent test written into the included script, and they are not a reproduction of the slide's original analysis, whose code is missing.

**Slide 5, GSE133611.** The six normalised QMY23 WT replicates were retested over 6,079 genes with finite statistics. No SMC5/6 or NSE target reaches BH q<0.05. C3_06260C has the lowest p-value of that group (0.00145, q=0.108) and remains unassigned.

**Slide 6, GSE194223.** The genotype x oxygen x time likelihood-ratio model puts SMC5 (q=1.75e-4), SMC6 (7.39e-3), NSE3 (3.06e-3) and NSE4 (2.29e-2) below q<0.05. C3_06260C and C5_04310W clear it too (q=0.0451 and 0.00976) but carry no subunit assignment.

**Slide 7, GSE159545.** MMS21 Cu x fluconazole interaction at 7 h: -0.994 log2, p=0.0061, q=0.0285 within that time point, q=0.146 across all gene-time tests.

**Slide 7, MIC/genotype cohort.** 37 isolates from 10 patient series; 14 at MIC >= 8 µg/mL, 23 below. Pooled leave-one-series-out AUC 0.551 for the random forest (patient-cluster bootstrap 95% interval 0.232-0.665) and 0.286 for elastic-net logistic regression (0.024-0.461). The older 0.705 is not carried forward: the subset list and split file for it are missing.

**Slide 8, Xu 2007.** The source-table audit backs SMC5 (74 challenges), labels the putative SMC6 locus RHC18, finds NSE1 and NSE3 absent from the library, and finds no NSE2 ortholog label.

`METHODS.md` has the sources and model details; `SOP.md` has the commands and checks.
