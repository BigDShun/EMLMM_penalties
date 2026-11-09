# =============================================================================
#  Production run: high-dimensional Scenario 3 (p >> n), plus the correlated
#  and heterogeneous-signal variants requested by the referee (comments 5a, 5b).
#
#  Jobs are ordered cheapest-and-most-important first and each is checkpointed
#  to $RESULTS_DIR/<tag>.rds, so the script can be stopped and resumed.
#
#  Environment (defaults = the stored production run; see run_all.sh):
#    RESULTS_DIR (results/simulation)  NSIM (500)  NCORES (9)
#    LAMBDA_REFRESH (25)  Z_TYPE (int_slope; "poly" reproduces results/)
#
#  2026-09-11: the six D1 constant-signal jobs (Table 3) had dropped out of the
#  job list.  An earlier version of this script ran them, and later runs skipped
#  them because their files existed.  Restored as step 0, so a fresh results
#  directory gets all 17 high-dimensional configurations.
# =============================================================================
source("R/sim_run.R")
RES <- Sys.getenv("RESULTS_DIR", "results/simulation")
ZT  <- Sys.getenv("Z_TYPE", "int_slope")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

D1 <- matrix(c(1, 0.25, 0.25, 1), 2, 2)
# NB: Scenario 3 uses a DIFFERENT D2 from Scenarios 1-2.  Section 4.3 of the
# manuscript and line 412 of the original EMLM-complete.R both specify
# [[1, 0.85], [0.85, 1]] here -- same variances as D1, stronger correlation.
D2 <- matrix(c(1, 0.85, 0.85, 1), 2, 2)
NSIM <- as.integer(Sys.getenv("NSIM", "500"))
NC   <- as.integer(Sys.getenv("NCORES", "9"))
LR   <- suppressWarnings(as.numeric(Sys.getenv("LAMBDA_REFRESH", "25")))
cat(sprintf("RESULTS_DIR=%s  NSIM=%d  NCORES=%d  LAMBDA_REFRESH=%s  Z_TYPE=%s\n",
            RES, NSIM, NC, LR, ZT))

# (p, p*, m) triples from Section 4.3 of the manuscript
cfg <- list(
  list(p =   50, ps =  5, m =  30),
  list(p =   50, ps = 10, m =  30),
  list(p =  500, ps =  5, m = 100),
  list(p =  500, ps = 20, m = 100),
  list(p = 1000, ps = 10, m = 100),
  list(p = 1000, ps = 50, m = 100)
)

jobs <- list()
add <- function(tag, ...) jobs[[length(jobs) + 1L]] <<- list(tag = tag, args = list(...))

## Informative subset.  The very sparse configurations (p=500,p*=5 and
## p=1000,p*=10) are dropped from the D2, block and heterogeneous sets: every
## penalty already attains specificity 1.000 there under D1, so they have the
## least to show about correlation, weak signals or random-effects structure.
key  <- list(list(p =   50, ps =  5, m =  30),
             list(p =   50, ps = 10, m =  30),
             list(p =  500, ps = 20, m = 100),
             list(p = 1000, ps = 50, m = 100))
mid  <- list(list(p =   50, ps =  5, m =  30),
             list(p =   50, ps = 10, m =  30),
             list(p =  500, ps = 20, m = 100))

## --- 0. Scenario 3 under D1 (Table 3) --------------------------------------
for (cc in cfg)
  add(sprintf("S3_p%d_s%d_D1_const", cc$p, cc$ps),
      m = cc$m, n_i = 5, n_indep = cc$p, s_true = cc$ps, signal = "constant",
      corr_structure = "ar1", D_true = D1)

## --- 1. Scenario 3 under D2 (completes Table 3) ---------------------------
for (cc in key)
  add(sprintf("S3_p%d_s%d_D2_const", cc$p, cc$ps),
      m = cc$m, n_i = 5, n_indep = cc$p, s_true = cc$ps, signal = "constant",
      corr_structure = "ar1", D_true = D2)

## --- 2. [R1-5b] block-correlated designs ----------------------------------
for (cc in mid)
  add(sprintf("S3_p%d_s%d_D1_block80", cc$p, cc$ps),
      m = cc$m, n_i = 5, n_corr = cc$p, n_indep = 0, s_true = cc$ps,
      signal = "constant", corr_structure = "block", block_size = 10,
      rho = 0.8, D_true = D1)
add("S3_p500_s20_D1_block50",
    m = 100, n_i = 5, n_corr = 500, n_indep = 0, s_true = 20,
    signal = "constant", corr_structure = "block", block_size = 10,
    rho = 0.5, D_true = D1)

## --- 3. [R1-5a] heterogeneous signals -------------------------------------
for (cc in mid)
  add(sprintf("S3_p%d_s%d_D1_het", cc$p, cc$ps),
      m = cc$m, n_i = 5, n_indep = cc$p, s_true = cc$ps,
      signal = "heterogeneous", corr_structure = "ar1", D_true = D1)

cat("total jobs:", length(jobs), "\n")

for (jb in jobs) {
  f <- file.path(RES, paste0(jb$tag, ".rds"))
  if (file.exists(f)) { cat("skip", jb$tag, "\n"); next }
  t0 <- Sys.time()
  r <- do.call(run_sim, c(list(label = jb$tag, num_sim = NSIM, sigma_true = 1,
                               ncores = NC, lambda_refresh = LR, z_type = ZT,
                               center_x = TRUE, scale_x = TRUE,
                               shuffle_cols = FALSE, verbose = FALSE),
                          jb$args))
  r$z_type <- ZT
  saveRDS(r, f)
  cat(sprintf("\n[%s] done in %s\n", jb$tag, format(Sys.time() - t0)))
  print(as.data.frame(summarise_sim(r$metrics)[, c("Method","Sensitivity",
        "Specificity","Accuracy","RMSE_beta","RMSE","R2","Time")]), row.names = FALSE)
  flush(stdout())
}
cat("ALL HIGH-DIM JOBS COMPLETE\n")
