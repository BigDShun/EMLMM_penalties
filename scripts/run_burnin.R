# =============================================================================
#  Burn-in study: how long must lambda be re-selected before it is frozen?
#  K0 = Inf reproduces the original behaviour (re-select at every EM iteration).
#  Same seeds throughout, so every K0 sees identical data sets.
#  Results -> results/burnin/<config>_K<k>.rds   (checkpointed, resumable)
# =============================================================================
source("R/sim_run.R")
dir.create("results/burnin", showWarnings = FALSE, recursive = TRUE)
D1 <- matrix(c(1, 0.25, 0.25, 1), 2, 2)

cfg <- list(
  list(tag="p10",    m= 30, n_i=5, p=  10, s= 4, nsim=100, K=c(1,5,10,25,50,Inf)),
  list(tag="p50",    m= 30, n_i=5, p=  50, s=10, nsim=100, K=c(1,5,10,25,50,Inf)),
  list(tag="p500",   m=100, n_i=5, p= 500, s=20, nsim= 25, K=c(5,10,25,50,Inf))
)

for (cf in cfg) for (k in cf$K) {
  lab <- sprintf("%s_K%s", cf$tag, ifelse(is.finite(k), k, "Inf"))
  f <- file.path("results/burnin", paste0(lab, ".rds"))
  if (file.exists(f)) { cat("skip", lab, "\n"); next }
  t0 <- Sys.time()
  r <- run_sim(label = lab, num_sim = cf$nsim, m = cf$m, n_i = cf$n_i,
               n_indep = cf$p, s_true = cf$s, signal = "constant",
               D_true = D1, sigma_true = 1, corr_structure = "ar1",
               center_x = TRUE, scale_x = TRUE, shuffle_cols = FALSE,
               tune = "1se", nlambda = 100, lambda_refresh = k,
               iter.max = 300L, ncores = as.integer(Sys.getenv("NCORES", "9")), seed = 777, verbose = FALSE)
  saveRDS(list(metrics = r$metrics, K0 = k, config = cf$tag, nsim = cf$nsim), f)
  m <- r$metrics
  cat(sprintf("\n[%s] %s | per-fit median %.1fs | mean iters %.0f | hit cap %.0f%%\n",
      lab, format(Sys.time() - t0), median(m$Time), mean(m$Iter),
      100 * mean(m$Iter >= 300)))
  flush(stdout())
}
cat("BURN-IN STUDY COMPLETE\n")
