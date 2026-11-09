# =============================================================================
#  Paper 2 revision -- generic Monte-Carlo driver (parallel over replications)
#  Reports Sensitivity / Specificity / Accuracy, estimation RMSE (beta),
#  prediction RMSE / MAE / R2 on held-out subjects, wall-clock time and peak
#  memory.  Replaces the ad-hoc runner of the original EMLMLasso code.
# =============================================================================
source("R/emlmm_core.R")
suppressPackageStartupMessages(library(parallel))

make_beta <- function(p, s_true, signal = "constant") {
  b <- numeric(p)
  if (signal == "constant") {
    b[seq_len(s_true)] <- 1
  } else if (signal == "heterogeneous") {          # [R1-5a]
    b[seq_len(s_true)] <- rep_len(c(2, 1.5, 1, 0.5, 0.2), s_true)
  } else if (signal == "decaying") {               # [R1-5a] weak-signal tail
    b[seq_len(s_true)] <- 2 * (0.75 ^ (seq_len(s_true) - 1))
  } else stop("unknown signal type: ", signal)
  b
}

run_sim <- function(label,
                    num_sim = 500,
                    m = 30, n_i = 5,
                    n_corr = 0, n_bin = 0, n_indep = 10,
                    beta_true = NULL, s_true = 4, signal = "constant",
                    D_true = matrix(c(1, .25, .25, 1), 2, 2),
                    sigma_true = 1,
                    rho = 0.6, corr_structure = "ar1", block_size = 10,
                    bin_prob = 0.5, binary_first = FALSE,
                    center_x = TRUE, scale_x = TRUE, shuffle_cols = FALSE,
                    methods = c("lasso", "AdaptiveLasso", "SCAD", "MCP"),
                    tune = "1se",
                    nlambda = 100,
                    iter.max = 300L, lambda_refresh = Inf,
                    keep_perbeta = TRUE,
                    z_type = "int_slope",            # [FIX-8] "poly" = old results/
                    seed = 777,
                    ncores = max(1L, detectCores() - 2L),
                    verbose = TRUE) {

  p <- n_corr + n_bin + n_indep
  if (is.null(beta_true)) beta_true <- make_beta(p, s_true, signal)
  stopifnot(length(beta_true) == p)

  one_rep <- function(sim) {
    ## seed + replication index: every data set can be regenerated on its own.
    set.seed(seed + sim)
    dat <- gen_lmm_data(m = m, n_i = n_i,
                        n_corr = n_corr, n_bin = n_bin, n_indep = n_indep,
                        beta_true = beta_true,
                        D_true = D_true, sigma_true = sigma_true,
                        rho = rho, corr_structure = corr_structure,
                        block_size = block_size, bin_prob = bin_prob,
                        binary_first = binary_first,
                        center_x = center_x, scale_x = scale_x,
                        shuffle_cols = shuffle_cols, z_type = z_type)
    y <- dat$y; x <- dat$x; z <- dat$z

    gid <- rep(seq_len(m), each = n_i)
    set.seed(10000 + sim)
    tr_groups <- sample(seq_len(m), size = floor(0.8 * m))
    tr_idx <- which(gid %in% tr_groups); te_idx <- setdiff(seq_along(y), tr_idx)

    res <- NULL; pb <- NULL
    for (mth in methods) {
      gc(reset = TRUE, full = TRUE)
      t0 <- proc.time()[["elapsed"]]
      fit <- try(EM_LMM_Complete(y[tr_idx], x[tr_idx, , drop = FALSE],
                                 z[tr_idx, , drop = FALSE],
                                 nj = rep(n_i, length(tr_groups)),
                                 penalty = mth, alpha = 1, gamma = 1,
                                 tune = tune, nfolds = 10, nlambda = nlambda,
                                 lambda_refresh = lambda_refresh,
                                 tol = 1e-5, iter.max = iter.max,
                                 seed = 10000 + sim), silent = TRUE)
      el  <- proc.time()[["elapsed"]] - t0
      g <- gc(); mem <- sum(g[, ncol(g)])                  # peak Mb (max used)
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
        stringsAsFactors = FALSE))

      if (keep_perbeta)
        pb <- rbind(pb, c(Sim = sim, MethodIdx = match(mth, methods),
                          setNames(as.integer(sm$bh == sm$bt), paste0("C", seq_len(p))),
                          setNames(as.integer(sm$bh),          paste0("S", seq_len(p)))))
    }
    list(metrics = res, perbeta = pb)
  }

  t_start <- Sys.time()
  if (ncores > 1L) {
    lst <- mclapply(seq_len(num_sim), one_rep, mc.cores = ncores,
                    mc.preschedule = FALSE)
  } else {
    lst <- lapply(seq_len(num_sim), one_rep)
  }
  ok  <- vapply(lst, function(e) is.list(e) && is.data.frame(e$metrics), logical(1))
  out <- do.call(rbind, lapply(lst[ok], `[[`, "metrics"))
  pbm <- if (keep_perbeta) do.call(rbind, lapply(lst[ok], `[[`, "perbeta")) else NULL
  if (verbose)
    cat(sprintf("[%s] %d/%d reps in %s\n", label, sum(ok), num_sim,
                format(Sys.time() - t_start)))
  ## per-coefficient correct-classification and selection frequencies
  perbeta <- NULL
  if (!is.null(pbm) && nrow(pbm) > 0) {
    pbm <- as.data.frame(pbm)
    perbeta <- do.call(rbind, lapply(seq_along(methods), function(k) {
      sub <- pbm[pbm$MethodIdx == k, , drop = FALSE]
      if (!nrow(sub)) return(NULL)
      data.frame(Scenario = label, Method = methods[k], j = seq_len(p),
                 beta_true = beta_true,
                 Correct = colMeans(sub[, paste0("C", seq_len(p)), drop = FALSE]),
                 SelFreq = colMeans(sub[, paste0("S", seq_len(p)), drop = FALSE]),
                 row.names = NULL)
    }))
  }
  list(metrics = out, perbeta = perbeta, beta_true = beta_true)
}

summarise_sim <- function(metrics, digits = 3) {
  metrics %>%
    group_by(Scenario, Method, Tune) %>%
    summarize(across(c(Sensitivity, Specificity, Accuracy, RMSE_beta,
                       RMSE, MAE, R2, Nonzero, Iter, Time, MemMiB),
                     ~ mean(.x, na.rm = TRUE)), Reps = n(), .groups = "drop") %>%
    mutate(across(where(is.numeric), ~ round(.x, digits)))
}
