# =============================================================================
#  Production run: low-dimensional scenarios (500 Monte-Carlo replications)
#  Scenarios 1-2 under D1/D2, heterogeneous signals, and the minimum-CV rule.
#
#  Environment (defaults = the September 2026 rerun; see run_all.sh):
#    RESULTS_DIR (results/simulation)  NSIM (500)  NCORES (9)
#    LAMBDA_REFRESH (25)  Z_TYPE (int_slope; "poly" reproduces results/)
# =============================================================================
source("R/sim_run.R")
RES <- Sys.getenv("RESULTS_DIR", "results/simulation")
ZT  <- Sys.getenv("Z_TYPE", "int_slope")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

D1 <- matrix(c(1, 0.25, 0.25, 1), 2, 2)
D2 <- matrix(c(9, 4.8, 4.8, 4), 2, 2)      # as defined in Section 4
NSIM <- as.integer(Sys.getenv("NSIM", "500"))
NC   <- as.integer(Sys.getenv("NCORES", "9"))
LR   <- suppressWarnings(as.numeric(Sys.getenv("LAMBDA_REFRESH", "25")))  # FIX-3 burn-in
cat(sprintf("RESULTS_DIR=%s  NSIM=%d  NCORES=%d  LAMBDA_REFRESH=%s  Z_TYPE=%s\n",
            RES, NSIM, NC, LR, ZT))

cases <- list(c1 = list(m = 30, n_i = 5), c2 = list(m = 60, n_i = 10))
Ds    <- list(D1 = D1, D2 = D2)

jobs <- list()
for (dn in names(Ds)) for (cn in names(cases)) {
  # Scenario 1: independent covariates, constant signal
  jobs[[length(jobs)+1]] <- list(tag = sprintf("S1_%s_%s_const", cn, dn),
    args = list(n_indep = 10, n_corr = 0, n_bin = 0, s_true = 4,
                signal = "constant", D_true = Ds[[dn]]))
  # Scenario 2: 1 binary + 9 AR(1) correlated, constant signal
  jobs[[length(jobs)+1]] <- list(tag = sprintf("S2_%s_%s_const", cn, dn),
    args = list(n_indep = 0, n_corr = 9, n_bin = 1, binary_first = TRUE,
                rho = 0.6, corr_structure = "ar1", s_true = 4,
                signal = "constant", D_true = Ds[[dn]]))
}
# [R1-5a] heterogeneous signal strengths beta = (2, 1.5, 1, 0.5), D1 only
for (cn in names(cases)) {
  jobs[[length(jobs)+1]] <- list(tag = sprintf("S1_%s_D1_het", cn),
    args = list(n_indep = 10, n_corr = 0, n_bin = 0, s_true = 4,
                signal = "heterogeneous", D_true = D1))
  jobs[[length(jobs)+1]] <- list(tag = sprintf("S2_%s_D1_het", cn),
    args = list(n_indep = 0, n_corr = 9, n_bin = 1, binary_first = TRUE,
                rho = 0.6, corr_structure = "ar1", s_true = 4,
                signal = "heterogeneous", D_true = D1))
}
# [R1-2] common-tuning check: same designs under the minimum-CV rule
for (cn in names(cases)) {
  jobs[[length(jobs)+1]] <- list(tag = sprintf("S1_%s_D1_const_min", cn),
    args = list(n_indep = 10, n_corr = 0, n_bin = 0, s_true = 4,
                signal = "constant", D_true = D1, tune = "min"))
  jobs[[length(jobs)+1]] <- list(tag = sprintf("S2_%s_D1_const_min", cn),
    args = list(n_indep = 0, n_corr = 9, n_bin = 1, binary_first = TRUE,
                rho = 0.6, corr_structure = "ar1", s_true = 4,
                signal = "constant", D_true = D1, tune = "min"))
}
cat("total jobs:", length(jobs), "\n")

for (jb in jobs) {
  f <- file.path(RES, paste0(jb$tag, ".rds"))
  if (file.exists(f)) { cat("skip", jb$tag, "\n"); next }
  cn <- sub("^S._(c[12])_.*$", "\\1", jb$tag)
  a  <- c(list(label = jb$tag, num_sim = NSIM, sigma_true = 1,
               ncores = NC, lambda_refresh = LR, z_type = ZT, verbose = FALSE),
          cases[[cn]], jb$args)
  t0 <- Sys.time()
  r  <- do.call(run_sim, a)
  r$z_type <- ZT
  saveRDS(r, f)
  cat(sprintf("[%s] done in %s\n", jb$tag, format(Sys.time() - t0)))
  print(as.data.frame(summarise_sim(r$metrics)[, c("Method","Sensitivity",
        "Specificity","Accuracy","RMSE_beta","RMSE","R2","Time")]), row.names = FALSE)
  flush(stdout())
}
cat("ALL LOW-DIM JOBS COMPLETE\n")
