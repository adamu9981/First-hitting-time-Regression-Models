# Gompertzian first-hitting-time threshold regression: code

R code that reproduces every table, figure and number in

> Yusha'u, A., Humphries, U. W., Wangwongchai, A. and Abubakar, U. *Gompertzian
> first-hitting-time threshold regression with an endogenous cure fraction:
> boundary inference and boosted high-dimensional extensions.* Submitted to
> *Lifetime Data Analysis* (collection "First-hitting-time Regression Models").

## Requirements

- R 4.2 or later
- CRAN packages `survival`, `penalized` and `smcure` (installed automatically if
  missing); `parallel` comes with R

The two data sets are not stored here. They are loaded from R packages:

| Data | Source | Used in |
|---|---|---|
| ECOG E1684 melanoma trial (n = 284 after removing one record with a missing value) | `e1684` in **smcure** | Section 4 |
| NKI 70-gene breast cancer cohort (n = 144) | `nki70` in **penalized** | Section 5 |

## How to run

From this folder:

```sh
Rscript run_all.R
```

This runs the six scripts in `scripts/` in order, each in a fresh R session, and
writes tables and logs to `results/` and figures to `figures/`. The scripts can also
be run one at a time in the same order; later scripts read files written by earlier
ones (see the header of each script).

**Run time on one core.** E1684 analysis and figures: about a minute each. NKI
cross-validation (script 03): about 15 minutes. Version (i) of GB-FHT (script 04):
about 45 minutes. Simulation study (15 cells × 1000 data sets): several hours. The
scripts use all physical cores but one when more than one is available.

**Quick test.** `FHT_QUICK=1 Rscript run_all.R` runs everything with 50 simulated
data sets per cell and 2 cross-validation repetitions. It checks that the code runs;
its results do not match the paper.

**Part of the simulation.** `FHT_SIM_CELLS=1,4 Rscript scripts/01_simulation.R`
runs only the chosen cells of the grid (cells are numbered with λ varying fastest:
1–5 are n = 200 with λ = 0, 0.05, 0.10, 0.25, 0.50; 6–10 are n = 400; 11–15 are
n = 800). Each cell keeps its own seeds, so the numbers are the same as in a full run.

## Repository structure

```
run_all.R                 runs all scripts in order
R/setup.R                 packages, settings, logging, parallel helper
R/fht_core.R              model: operational time, survival, likelihood (Eq. 9),
                          exact gradients (Eqs. 12-13), multi-start fitting,
                          boundary-test p-value, data generation (Section 3.1)
R/fht_learners.R          GB-FHT (cyclical, non-cyclical, De Bin-Stikbakke),
                          NN-FHT, NKI data preparation and evaluation metrics
scripts/01_simulation.R   Section 3
scripts/02_e1684.R        Section 4
scripts/03_nki_cv.R       Section 5.2: clinical model and cross-validation
scripts/04_nki_debin.R    Section 5.2: version (i) of GB-FHT, complete Table 5
scripts/05_nki_followup.R Section 5.2: risk groups and full-cohort fit
scripts/06_figures.R      Figures 1-3
```

## Where each result comes from

| Manuscript | Script | Output |
|---|---|---|
| Table 1 (n = 400); Online Resource 1 (n = 200, 800) | 01 | `results/table1_simulation.csv` |
| Table 2; size, power, % of fits with λ̂ = 0, censoring, non-convergence | 01 | `results/table2_boundary_test.csv` |
| Cohort description, Grambsch–Therneau test, LRT for treatment, boundary test, λ ∈ ℝ, cure fractions with CIs, S(5) and S(9.64) | 02 | `results/log_02_e1684.txt` |
| Table 3 | 02 | `results/table3_e1684_estimates.csv` |
| Table 4 | 02 | `results/table4_e1684_comparison.csv` |
| NKI clinical model: λ̂, boundary LRT, profile interval, λ ∈ ℝ | 03 | `results/log_03_nki_cv.txt` |
| Table 5 | 03 and 04 | `results/table5_nki_cv.csv` (per repetition: `results/nki_cv_per_repeat.csv`, `results/nki_cv_debin_per_repeat.csv`) |
| Paired differences, GB-FHT (ii) vs ℓ1-penalized Cox | 03 | `results/log_03_nki_cv.txt` |
| Paired differences (i) vs (ii); stopping iterations of (i) | 04 | `results/log_04_nki_debin.txt` |
| Table 6 | 03 | `results/table6_nki_selection.csv` (all features: `results/nki_selection_all.csv`) |
| Selected M per fold, log-rank test, Kaplan–Meier at 15 years, full-cohort fit (M, features, signs) | 05 | `results/log_05_nki_followup.txt`, `results/nki_fullcohort_coefs.csv` |
| Figures 1–3 | 06 | `figures/Fig1.eps` … `figures/Fig3.pdf` |

## Reproducibility

- Every simulated data set, every cross-validation repetition and every other random
  step sets its own seed, so results do not depend on the number of cores.
- Censoring weights are computed with `km_at()`, which returns the Kaplan–Meier
  estimate in the order of the requested times. This makes the Brier scores and
  Uno's concordance independent of whether a given version of `survival` sorts the
  times in `summary.survfit()`.
- Different versions of R, BLAS or the packages can change the last reported digit.
- Each log in `results/` ends with the output of `sessionInfo()`.

## License and citation

Add a license file before making the repository public (for example MIT for code).
If you use this code, please cite the article above.
