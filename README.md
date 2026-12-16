# Penalized EM for high-dimensional linear mixed-effects models

Code and stored results for the paper *A unified EM framework for
high-dimensional linear mixed-effects models with regularization penalties*
(citation to be added on publication).

The method is an EM algorithm for the linear mixed model whose M-step is an
ordinary penalized least-squares problem in a pseudo-response, so any penalty
with a coordinate-descent solver plugs in unchanged: the Lasso and adaptive Lasso
(`glmnet`) and SCAD and MCP (`ncvreg`). Every table and the three figures in the
paper can be regenerated from this repository; the few statistics quoted only
in the running text (fold-wise comparisons, normality checks) come from the same
stored objects but have no dedicated script. The stored results are included, so the tables rebuild in minutes
without rerunning the simulations.

## Layout

| Path | Contents |
|---|---|
| `R/emlmm_core.R` | The estimator `EM_LMM_Complete()`, the simulation data generator `gen_lmm_data()`, and `selection_metrics()`. |
| `R/sim_run.R` | The Monte-Carlo driver `run_sim()`: parallel over replications, 80/20 subject split, selection / estimation / prediction / timing / memory metrics. |
| `scripts/run_lowdim.R`, `run_highdim.R` | The 33 simulation configurations (Scenarios 1–3, two random-effects covariances, heterogeneous signals, block-correlated designs, the minimum-CV check). |
| `scripts/run_burnin.R` | The burn-in study: how long λ is re-selected before it is frozen. |
| `scripts/run_unbalanced.R` | Five configurations repeated with unequal cluster sizes. |
| `scripts/riboflavin.R`, `ribo_literature.R` | The riboflavin application: four penalties under both tuning rules, post-selection `lme4` refits, 20-fold cross-validation by strain, comparison with genes reported in the literature. |
| `scripts/make_*.R` | LaTeX fragments for every table, from `results/`. |
| `scripts/make_figures.R` | The three figures of the application. |
| `results/simulation/` | 33 `.rds` files, one per configuration, 500 replications each. |
| `results/burnin/`, `results/unbalanced/`, `results/riboflavin/` | The other stored results. |
| `results/wall_clock.csv` | Wall-clock time of each stored job (all replications, nine workers), copied from the run logs; the logs themselves are not kept here. |
| `R/riboflavin_data.R`, `data/README.md` | The riboflavin data are not part of this repository: the first file takes them from the R package `hdi` (CRAN archive), the second gives their source and terms. |
| `run_all.sh` | Runs any stage; see its header. |

Each simulation `.rds` holds `$metrics` (one row per replication × penalty:
sensitivity, specificity, accuracy, RMSE of β̂, prediction RMSE / MAE / R² on the
held-out subjects, number selected, EM iterations, wall-clock seconds, peak
memory), `$perbeta` (per-coefficient correct-classification and selection
frequencies), `$beta_true` and `$z_type`. The burn-in files hold `$metrics`,
`$K0`, `$config`, `$nsim`; the unbalanced files add `N_total`, `nbar`, `nmin`,
`nmax` columns and `$compare`, the tag of the balanced counterpart;
`riboflavin.rds` holds the four EM fits under both tuning rules, the selected
genes, overlaps, variance components, the 20 fold-wise CV errors, timings and, for
the Q-Q plots, the predicted random effects and residuals of the four
post-selection `lme4` fits.

## Requirements

R (the stored results were written by R 4.5.1 on macOS, Apple silicon; the
version is recorded in each `.rds` file's serialization header; `riboflavin.rds`
was saved again under R 4.6.0, its results unchanged, when the copy of the data
inside it was removed) — and

```r
install.packages(c("glmnet", "ncvreg", "MASS", "Matrix", "mvtnorm", "lme4",
                   "dplyr", "ggplot2", "gridExtra"))
```

`parallel` is part of base R. Package versions were not logged for the stored
runs; `run_all.sh` writes `results/sessionInfo.txt` (with the packages above
attached) on every invocation, so a rerun records them. The tables and figures in
this repository were regenerated from the stored results under R 4.6.0, glmnet
5.0, ncvreg 3.16.0, lme4 2.0.6: the tables reproduce the committed files byte for
byte, the figures apart from the creation date stored in each PDF.

## Reproducing the paper

All commands run from the repository root.

**Tables, from the stored results (minutes):**

```bash
./run_all.sh tables
```

writes one `.tex` fragment per table into `tables/`:

| Fragment | Table in the paper |
|---|---|
| `tab_S1_D1_const.tex` | Scenario 1 (independent covariates), D₁ |
| `tab_S2_D1_const.tex` | Scenario 2 (binary + AR(1) covariates), D₁ |
| `tab_S3_const.tex` | Scenario 3, high-dimensional (p = 50, 500, 1000), D₁ and D₃ (the paper's D₃ is tagged `D2` in the Scenario-3 file names) |
| `tab_S3_het.tex`, `tab_S3_block80.tex`, `tab_S3_block50.tex` | heterogeneous signals and block-correlated designs |
| `tab_perbeta.tex` | per-coefficient selection frequencies under heterogeneous signals |
| `tab_timing.tex` | computational cost (the paper prints six of its seven configurations) |
| `tab_timing_all.tex` | computing time in every configuration: median time of one fit per penalty and wall-clock time of the whole configuration, the latter from `results/wall_clock.csv`; `scripts/make_timing_all.R` also prints the totals and the shares of fits stopped at the iteration cap that the paper quotes with this table |
| `tab_burnin.tex` | choice of the burn-in length |
| `tab_unbalanced.tex` | unbalanced cluster sizes (same cells as the paper, laid out by design rather than by metric; also carries prediction RMSE) |
| `tab_ribo_genes.tex`, `tab_ribo_overlap.tex`, `tab_ribo_varcomp.tex`, `tab_ribo_cv.tex` | the riboflavin application |
| `tab_S1_D2_const.tex`, `tab_S2_D2_const.tex`, `tab_S1_D1_het.tex`, `tab_S2_D1_het.tex`, `tab_ribo_counts.tex`, `tab_ribo_timing.tex` | **quoted in the text, not printed as tables** — low-dimensional D₂ and heterogeneous-signal results, riboflavin selection counts and timing |
| `tab_block.tex`, `tab_tune_min.tex`, `tab_ribo_lit.tex` | **computed but not reported** — prediction metrics for every Scenario-3 configuration, the minimum-CV check, the literature-gene comparison |

The manuscript's table bodies were typed from these fragments, so compare
numbers rather than files: every numeric cell of every printed table above is
reproduced by the corresponding fragment (checked cell by cell against the
manuscript). The fragments carry three decimals; accuracy is computed before
rounding, so `(p* · Sens + (p − p*) · Spec) / p` evaluated on the rounded entries
can differ from the printed accuracy in the third decimal.

**Figures (seconds; the first use downloads the riboflavin data, 2.1 MB, see
`data/README.md`):**

```bash
./run_all.sh figures
```

**Simulations, from scratch.** Start with the smoke test (two replications of
every low-dimensional, high-dimensional and unbalanced job), then the production
run:

```bash
./run_all.sh smoke
caffeinate -i ./run_all.sh main          # ~17 h on 9 cores
caffeinate -i ./run_all.sh burnin        # ~1 h on 9 cores
caffeinate -i ./run_all.sh unbalanced    # ~2.5 h on 9 cores
./run_all.sh riboflavin
```

Every job is checkpointed to its own `.rds` and **skipped if the file exists**,
so with the stored results in place `./run_all.sh main` does nothing: to rerun a
configuration, move its file out of `results/simulation/` first (keep the copy if
you want to compare); to rerun everything, move the whole folder aside.
`run_all.sh` fixes `RESULTS_DIR`; call the scripts directly to write elsewhere.
`NCORES` and `NSIM` are read from the environment by the simulation and
unbalanced stages; the burn-in study has fixed replication counts (100, 100, 25).
`caffeinate` is macOS-only — drop it elsewhere.

## Design choices a reader may want to check

- **Seeds.** Replication `s` of every configuration uses `set.seed(777 + s)` for
  the data and `10000 + s` for the subject split and the cross-validation folds,
  so each data set can be regenerated on its own and every penalty sees the same
  data, the same folds and the same λ grid. The riboflavin fits use seed 2025 for
  the 10-fold partition inside the EM and `set.seed(2025)` for the 20 strain-level
  outer folds of the cross-validation (28 strains: 12 folds of one strain, 8 of
  two).
- **Tuning.** λ is selected by K-fold cross-validation (K = 10) on a common
  100-point log-spaced grid, by the one-standard-error rule unless `tune = "min"`.
  It is re-selected for the first `LAMBDA_REFRESH = 25` EM iterations and then
  frozen, so that the iterations target a single objective; `scripts/run_burnin.R`
  is the study behind that choice.
- **Penalties.** `glmnet` for the Lasso and adaptive Lasso (weights from the
  converged EM-Lasso fit, computed once), `ncvreg` for SCAD (a = 3.7) and
  MCP (γ = 3), all on the same grid and folds. A coefficient counts as selected
  when |β̂| > 1e-4 in the simulations and > 1e-6 in the riboflavin application
  (the EM itself zeroes |β̂| < 1e-6).
- **Timing and memory.** `Time` is the elapsed wall-clock time of one complete
  fit including the cross-validation of the burn-in iterations; the adaptive
  Lasso's time includes its preliminary Lasso fit. `MemMiB` is the "max used"
  total reported by `gc()` after `gc(reset = TRUE)` at the start of the fit, so
  it is the peak R heap during the fit, not the process size. The stored runs
  used nine single-threaded workers concurrently on one Apple M-series machine;
  absolute times are machine-specific, the ratios between penalties are what the
  paper compares.
- **Random-effects design** in the simulations is a random intercept and slope,
  `Z = (1, t)` (`z_type = "int_slope"`); `z_type = "poly"` gives `(t, t²)`.
- **Unbalanced clusters** are generated by drawing the complete balanced design
  and deleting rows completely at random; because responses are generated one
  observation at a time, what remains is an exact draw from the unbalanced model.

## License

MIT; see `LICENSE`. The riboflavin data are not part of this repository; see
`data/README.md` for their source and terms.
