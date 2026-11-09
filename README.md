# Penalized EM for high-dimensional linear mixed-effects models

Code, data and stored results for the paper *A unified EM framework for
high-dimensional linear mixed-effects models with regularization penalties*
(citation to be added on publication).

The method is an EM algorithm for the linear mixed model whose M-step is an
ordinary penalized least-squares problem in a pseudo-response, so any penalty
with a coordinate-descent solver plugs in unchanged: the Lasso and adaptive Lasso
(`glmnet`) and SCAD and MCP (`ncvreg`). Everything in the paper — every table,
every number in the text, the three figures — can be regenerated from this
repository. The stored results are included, so the tables rebuild in minutes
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
| `data/riboflavinv100.csv` | The data (see `data/README.md`). |
| `run_all.sh` | Runs any stage; see its header. |

Each simulation `.rds` holds `$metrics` (one row per replication × penalty:
sensitivity, specificity, accuracy, RMSE of β̂, prediction RMSE / MAE / R² on the
held-out subjects, number selected, EM iterations, wall-clock seconds, peak
memory) and `$perbeta` (per-coefficient correct-classification and selection
frequencies), plus `$beta_true`.

## Requirements

R (the stored results were produced with R 4.5.1 on macOS, Apple silicon) and

```r
install.packages(c("glmnet", "ncvreg", "MASS", "Matrix", "lme4",
                   "dplyr", "tidyr", "ggplot2", "gridExtra"))
```

`parallel` is part of base R. Package versions were not logged for the stored
runs; `run_all.sh` now writes `results/sessionInfo.txt` on every invocation.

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
| `tab_S3_const.tex` | Scenario 3, high-dimensional (p = 50, 500, 1000), D₁ and D₂ |
| `tab_S3_het.tex`, `tab_S3_block80.tex`, `tab_S3_block50.tex` | heterogeneous signals and block-correlated designs |
| `tab_perbeta.tex` | per-coefficient selection frequencies under heterogeneous signals |
| `tab_timing.tex` | computational cost (the paper prints six of its seven configurations) |
| `tab_burnin.tex` | choice of the burn-in length |
| `tab_unbalanced.tex` | unbalanced cluster sizes (same cells as the paper, laid out by design rather than by metric; also carries prediction RMSE) |
| `tab_ribo_genes.tex`, `tab_ribo_overlap.tex`, `tab_ribo_varcomp.tex`, `tab_ribo_cv.tex` | the riboflavin application |
| `tab_S1_D2_const.tex`, `tab_S2_D2_const.tex`, `tab_S1_D1_het.tex`, `tab_S2_D1_het.tex`, `tab_block.tex`, `tab_tune_min.tex`, `tab_ribo_counts.tex`, `tab_ribo_lit.tex`, `tab_ribo_timing.tex` | **supplementary** — not printed as tables; the text quotes from them (low-dimensional D₂ and heterogeneous-signal results, the minimum-CV check, prediction metrics for every Scenario-3 configuration, riboflavin timing) |

The manuscript's table bodies were typed from these fragments, so compare
numbers rather than files: every numeric cell of every printed table above is
reproduced by the corresponding fragment (checked cell by cell against the
manuscript). The fragments carry three decimals; accuracy is computed before
rounding, so `(p* · Sens + (p − p*) · Spec) / p` evaluated on the rounded entries
can differ from the printed accuracy in the third decimal.

**Figures (seconds):**

```bash
./run_all.sh figures
```

**Simulations, from scratch.** Start with the smoke test (two replications of
every job), then the production run:

```bash
./run_all.sh smoke
caffeinate -i ./run_all.sh main          # ~17 h on 9 cores
caffeinate -i ./run_all.sh burnin
caffeinate -i ./run_all.sh unbalanced    # ~2.5 h on 9 cores
./run_all.sh riboflavin
```

Every job is checkpointed to its own `.rds` and skipped if the file exists, so
to rerun one configuration delete its file. `NCORES` and `NSIM` are read from
the environment. The production run writes into `results/simulation/`, i.e. over
the stored results; copy them aside first if you want to compare.

## Design choices a reader may want to check

- **Seeds.** Replication `s` of every configuration uses `set.seed(777 + s)` for
  the data and `10000 + s` for the subject split and the cross-validation folds,
  so each data set can be regenerated on its own and every penalty sees the same
  data, the same folds and the same λ grid.
- **Tuning.** λ is selected by K-fold cross-validation (K = 10) on a common
  100-point log-spaced grid, by the one-standard-error rule unless `tune = "min"`.
  It is re-selected for the first `LAMBDA_REFRESH = 25` EM iterations and then
  frozen, so that the iterations target a single objective; `scripts/run_burnin.R`
  is the study behind that choice.
- **Penalties.** `glmnet` for the Lasso and adaptive Lasso (weights from the
  converged EM-Lasso fit, computed once), `ncvreg` for SCAD (a = 3.7) and
  MCP (γ = 3), all on the same grid and folds. Selection uses a threshold of
  1e-4 on |β̂|.
- **Random-effects design** in the simulations is a random intercept and slope,
  `Z = (1, t)` (`z_type = "int_slope"`); `z_type = "poly"` gives `(t, t²)`.
- **Unbalanced clusters** are generated by drawing the complete balanced design
  and deleting rows completely at random; because responses are generated one
  observation at a time, what remains is an exact draw from the unbalanced model.

## License

MIT; see `LICENSE`. The riboflavin data are redistributed under the terms
described in `data/README.md`.
