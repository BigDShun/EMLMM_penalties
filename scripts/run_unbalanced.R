# =============================================================================
#  Unbalanced cluster sizes.   RUN ON THE FIRST MAC ONLY.
#
#  Every configuration in the paper uses a fixed n_i, and a referee may ask whether the conclusions survive unequal cluster sizes.  This
#  script reruns five representative configurations with n_i replaced by a
#  random per-subject n_j of the SAME MEAN, so the results are directly
#  comparable with the balanced tables in results/simulation/.
#
#  Nothing in emlmm_core.R changes.  EM_LMM_Complete() is already general in nj
#  (it builds g_idx from nj and uses diag(nj[j])); only two things assume
#  balance, and both are replaced here:
#     * gen_lmm_data()  returns nj = rep(n_i, m)      -> gen_lmm_data_unb()
#     * sim_run.R's one_rep() passes rep(n_i, ...)    -> one_rep_unb()
#
#  Environment:
#    RESULTS_DIR (results/unbalanced)  NSIM (500)  NCORES (9)
#    LAMBDA_REFRESH (25)  Z_TYPE (int_slope)
#
#  Usage, from this folder:
#    NSIM=2 RESULTS_DIR=results/smoke_unbalanced Rscript run_unbalanced.R   # smoke
#    caffeinate -i Rscript run_unbalanced.R > v2_unbalanced.log 2>&1 # production
#
#  Jobs are checkpointed one .rds per tag, so an interrupted run resumes.
# =============================================================================
source("R/sim_run.R")

RES <- Sys.getenv("RESULTS_DIR", "results/unbalanced")
ZT  <- Sys.getenv("Z_TYPE", "int_slope")
if (normalizePath(RES, mustWork = FALSE) == normalizePath("results/simulation", mustWork = FALSE))
  stop("results/simulation/ holds the balanced runs; write elsewhere")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

NSIM <- as.integer(Sys.getenv("NSIM", "500"))
NC   <- as.integer(Sys.getenv("NCORES", "9"))
LR   <- suppressWarnings(as.numeric(Sys.getenv("LAMBDA_REFRESH", "25")))
cat(sprintf("RESULTS_DIR=%s  NSIM=%d  NCORES=%d  LAMBDA_REFRESH=%s  Z_TYPE=%s\n",
            RES, NSIM, NC, LR, ZT))

D1 <- matrix(c(1, 0.25, 0.25, 1), 2, 2)

# -----------------------------------------------------------------------------
#  Unbalanced generator.
#
#  The complete balanced design with n_max observations per subject is generated
#  by the unmodified gen_lmm_data(), and then n_max - n_j of each subject's rows
#  are deleted completely at random.  Because gen_lmm_data() builds y one
#  observation at a time,
#        y_ij = x_ij' beta + z_ij' b_i + e_ij,
#  the retained rows are an exact draw from the unbalanced model: deletion is
#  MCAR and touches neither b_i nor the regression structure.  Keeping a random
#  subset of the n_max visit times (rather than the first n_j) means short
#  subjects still span the whole follow-up period, so cluster size is not
#  confounded with length of follow-up.
#
#  n_j is drawn uniformly on n_lo..n_hi, chosen symmetric about the balanced
#  n_i, so E[n_j] = n_i and the expected total N matches the balanced run.
# -----------------------------------------------------------------------------
gen_lmm_data_unb <- function(m, n_lo, n_hi, ...) {
  stopifnot(n_lo >= 2, n_hi > n_lo)        # n_lo = 1 would give a 1 x q Z_i;
  n_max <- n_hi                            # n_hi = n_lo would be balanced, and
  dat   <- gen_lmm_data(m = m, n_i = n_max, ...)   # sample() would misread it

  nj   <- sample(n_lo:n_hi, m, replace = TRUE)
  keep <- unlist(lapply(seq_len(m), function(j) {
    off <- (j - 1L) * n_max
    off + sort(sample.int(n_max, nj[j]))
  }), use.names = FALSE)

  list(y  = dat$y[keep],
       x  = dat$x[keep, , drop = FALSE],
       z  = dat$z[keep, , drop = FALSE],
       nj = nj)
}

# -----------------------------------------------------------------------------
#  Replication driver.  Identical to run_sim()'s one_rep() except that nj is a
#  vector throughout: the subject id vector uses times = nj rather than
#  each = n_i, and the training-set nj is nj[tr_groups], not rep(n_i, .).
# -----------------------------------------------------------------------------
run_sim_unb <- function(label, n_lo, n_hi,
                        num_sim = NSIM, m = 30,
                        n_corr = 0, n_bin = 0, n_indep = 10,
                        s_true = 4, signal = "constant",
                        D_true = D1, sigma_true = 1,
                        rho = 0.6, corr_structure = "ar1",
                        bin_prob = 0.5, binary_first = FALSE,
                        methods = c("lasso", "AdaptiveLasso", "SCAD", "MCP"),
                        tune = "1se", nlambda = 100,
                        iter.max = 300L, lambda_refresh = LR,
                        z_type = ZT, seed = 777, ncores = NC) {

  p         <- n_corr + n_bin + n_indep
  beta_true <- make_beta(p, s_true, signal)

  one_rep_unb <- function(sim) {
    set.seed(seed + sim)
    dat <- gen_lmm_data_unb(m = m, n_lo = n_lo, n_hi = n_hi,
                            n_corr = n_corr, n_bin = n_bin, n_indep = n_indep,
                            beta_true = beta_true,
                            D_true = D_true, sigma_true = sigma_true,
                            rho = rho, corr_structure = corr_structure,
                            bin_prob = bin_prob, binary_first = binary_first,
                            center_x = TRUE, scale_x = TRUE,
                            shuffle_cols = FALSE, z_type = z_type)
    y <- dat$y; x <- dat$x; z <- dat$z; nj <- dat$nj

    gid <- rep(seq_len(m), times = nj)          # was each = n_i
    set.seed(10000 + sim)
    tr_groups <- sort(sample(seq_len(m), size = floor(0.8 * m)))
    tr_idx <- which(gid %in% tr_groups); te_idx <- setdiff(seq_along(y), tr_idx)

    res <- NULL
    for (mth in methods) {
      gc(reset = TRUE, full = TRUE)
      t0  <- proc.time()[["elapsed"]]
      fit <- try(EM_LMM_Complete(y[tr_idx], x[tr_idx, , drop = FALSE],
                                 z[tr_idx, , drop = FALSE],
                                 nj = nj[tr_groups],      # was rep(n_i, .)
                                 penalty = mth, alpha = 1, gamma = 1,
                                 tune = tune, nfolds = 10, nlambda = nlambda,
                                 lambda_refresh = lambda_refresh,
                                 tol = 1e-5, iter.max = iter.max,
                                 seed = 10000 + sim), silent = TRUE)
      el <- proc.time()[["elapsed"]] - t0
      g  <- gc(); mem <- sum(g[, ncol(g)])
      if (inherits(fit, "try-error")) next

      sm   <- selection_metrics(fit$beta, beta_true, thr = 1e-4)
      yhat <- as.vector(x[te_idx, , drop = FALSE] %*% fit$beta)
      yte  <- y[te_idx]

      res <- rbind(res, data.frame(
        Scenario = label, Sim = sim, Method = mth, Tune = tune,
        Sensitivity = sm$Sensitivity, Specificity = sm$Specificity,
        Accuracy = sm$Accuracy,
        RMSE_beta = sqrt(sum((fit$beta - beta_true)^2) / p),
        RMSE = sqrt(mean((yte - yhat)^2)),
        MAE  = mean(abs(yte - yhat)),
        R2   = 1 - sum((yte - yhat)^2) / sum((yte - mean(yte))^2),
        Nonzero = sum(sm$bh), Iter = fit$iter,
        Time = el, MemMiB = mem,
        # design description, for the table caption
        N_total = length(y), nbar = mean(nj), nmin = min(nj), nmax = max(nj),
        stringsAsFactors = FALSE))
    }
    res
  }

  t_start <- Sys.time()
  lst <- if (ncores > 1L)
    mclapply(seq_len(num_sim), one_rep_unb, mc.cores = ncores,
             mc.preschedule = FALSE)
  else lapply(seq_len(num_sim), one_rep_unb)

  ok  <- vapply(lst, is.data.frame, logical(1))
  out <- do.call(rbind, lst[ok])
  cat(sprintf("[%s] %d/%d reps in %s\n", label, sum(ok), num_sim,
              format(Sys.time() - t_start)))
  list(metrics = out, beta_true = beta_true)
}

# -----------------------------------------------------------------------------
#  Jobs.  Each one mirrors a balanced configuration already in
#  results/simulation/, with the same m, p, p*, D and signal; only n_i becomes
#  random with the same mean.  "compare" names the balanced counterpart.
# -----------------------------------------------------------------------------
jobs <- list(
  list(tag = "U1_S1_m30_D1_const", compare = "S1_c1_D1_const",
       args = list(m = 30, n_lo = 2, n_hi = 8,
                   n_indep = 10, n_corr = 0, n_bin = 0, s_true = 4)),
  list(tag = "U2_S2_m30_D1_const", compare = "S2_c1_D1_const",
       args = list(m = 30, n_lo = 2, n_hi = 8,
                   n_indep = 0, n_corr = 9, n_bin = 1, binary_first = TRUE,
                   rho = 0.6, corr_structure = "ar1", s_true = 4)),
  list(tag = "U3_S1_m60_D1_const", compare = "S1_c2_D1_const",
       args = list(m = 60, n_lo = 4, n_hi = 16,
                   n_indep = 10, n_corr = 0, n_bin = 0, s_true = 4)),
  list(tag = "U4_S3_p50_s10",      compare = "S3_p50_s10_D1_const",
       args = list(m = 30, n_lo = 2, n_hi = 8,
                   n_indep = 50, n_corr = 0, n_bin = 0, s_true = 10)),
  list(tag = "U5_S3_p500_s20",     compare = "S3_p500_s20_D1_const",
       args = list(m = 100, n_lo = 2, n_hi = 8,
                   n_indep = 500, n_corr = 0, n_bin = 0, s_true = 20))
)
cat("total jobs:", length(jobs), "\n")

for (jb in jobs) {
  f <- file.path(RES, paste0(jb$tag, ".rds"))
  if (file.exists(f)) { cat("skip", jb$tag, "\n"); next }
  t0 <- Sys.time()
  r  <- do.call(run_sim_unb, c(list(label = jb$tag), jb$args))
  r$compare <- jb$compare
  saveRDS(r, f)
  cat(sprintf("saved %s  (%s)\n", jb$tag, format(Sys.time() - t0)))
}
cat("unbalanced run complete:", RES, "\n")
