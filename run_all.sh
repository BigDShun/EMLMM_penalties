#!/usr/bin/env bash
# =============================================================================
#  Reproduce the paper.  Run from the repository root.
#
#    ./run_all.sh tables       rebuild every LaTeX table from results/   (minutes)
#    ./run_all.sh figures      regenerate the three riboflavin figures   (seconds)
#    ./run_all.sh smoke        2 replications of every simulation job    (minutes)
#    ./run_all.sh main         33 configurations x 500 replications      (~17 h, 9 cores)
#    ./run_all.sh burnin       the burn-in study                         (~1 h, 9 cores)
#    ./run_all.sh unbalanced   the unbalanced-cluster study              (~2.5 h)
#    ./run_all.sh riboflavin   the application                           (minutes)
#
#  NCORES (default 9) and NSIM (default 500) can be set in the environment.
#  Every simulation job is checkpointed to its own .rds, so an interrupted run
#  resumes where it stopped.  On macOS keep the machine awake: caffeinate -i ./run_all.sh main
# =============================================================================
set -e
cd "$(dirname "$0")"
export Z_TYPE=int_slope LAMBDA_REFRESH=25 NCORES=${NCORES:-9}
mkdir -p results
Rscript -e 'suppressPackageStartupMessages({source("R/sim_run.R"); library(lme4); library(ggplot2); library(gridExtra)}); writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")'

case "$1" in
  tables)
    Rscript scripts/make_tables.R
    Rscript scripts/make_timing_all.R
    Rscript scripts/make_perbeta.R
    Rscript scripts/make_burnin_table.R
    Rscript scripts/make_unbalanced_table.R
    Rscript scripts/make_ribo_tables.R
    echo "tables written to tables/" ;;
  figures)
    Rscript scripts/make_figures.R ;;
  smoke)
    export RESULTS_DIR=results/smoke NSIM=2
    Rscript scripts/run_lowdim.R
    Rscript scripts/run_highdim.R
    RESULTS_DIR=results/smoke_unbalanced Rscript scripts/run_unbalanced.R
    echo "smoke done: see results/smoke/ and results/smoke_unbalanced/" ;;
  main)
    export RESULTS_DIR=results/simulation NSIM=${NSIM:-500}
    Rscript scripts/run_lowdim.R
    Rscript scripts/run_highdim.R ;;
  burnin)
    Rscript scripts/run_burnin.R ;;
  unbalanced)
    export RESULTS_DIR=results/unbalanced NSIM=${NSIM:-500}
    Rscript scripts/run_unbalanced.R ;;
  riboflavin)
    Rscript scripts/riboflavin.R
    Rscript scripts/ribo_literature.R ;;
  *)
    echo "usage: $0 tables|figures|smoke|main|burnin|unbalanced|riboflavin"; exit 1 ;;
esac
