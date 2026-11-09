# =============================================================================
#  Paper 2 revision -- core routines
#  Derived from the original EMLMLasso implementation with the following changes:
#
#   [FIX-1]  ncvreg one-standard-error index was inverted.  ncvreg returns
#            `lambda` in DECREASING order, so max(which(cve <= thr)) picks the
#            SMALLEST lambda within one SE, i.e. the *least* penalised model on
#            the whole path.  The 1-SE rule needs the LARGEST lambda =
#            min(which(...)).  This is the cause of the specificity anomaly
#            flagged by the referee, comment 4.
#
#   [FIX-2]  glmnet and ncvreg now share ONE explicitly constructed lambda grid
#            (the referee, comment 3), instead of each package using its own
#            default sequence.
#
#   [NEW-1]  `tune` argument ("1se" / "min") so that every penalty can be tuned
#            by a COMMON criterion (the referee, comment 2).
#
#   [NEW-2]  timing / memory instrumentation (the referee, comment 6).
#
#   [NEW-3]  block-correlated designs + heterogeneous signal strengths
#            (the referee, comments 5a and 5b).
# =============================================================================

suppressPackageStartupMessages({
  library(MASS); library(glmnet); library(ncvreg)
  library(Matrix); library(mvtnorm); library(dplyr)
})

# ---------------------------------------------------------------------------
# 1) Data generator (complete-data LMM, no intercept columns)
# ---------------------------------------------------------------------------
gen_lmm_data <- function(
    m, n_i,
    n_corr = 0, n_bin = 0, n_indep = 0,
    beta_true,
    D_true, sigma_true,
    rho = 0.6,
    corr_structure = c("ar1", "equicorr", "block"),
    block_size = 10,                     # [NEW-3] used when corr_structure="block"
    bin_prob = 0.5,
    binary_first = FALSE,                # put the binary block in columns 1..n_bin
    center_x = FALSE, scale_x = FALSE,
    shuffle_cols = TRUE,
    seed = NULL,
    z_override = NULL,
    z_type = c("int_slope", "poly")      # [FIX-8] see below
){
  if (!is.null(seed)) set.seed(seed)
  corr_structure <- match.arg(corr_structure)
  z_type <- match.arg(z_type)

  N <- m * n_i
  p <- n_corr + n_bin + n_indep
  if (length(beta_true) != p)
    stop("length(beta_true) must equal n_corr + n_bin + n_indep")

  ## [FIX-8] The original generator -- and the 2026-08-27 production runs now in
  ## results/ -- built Z = (t, t^2, ..., t^q): NO random intercept, although the
  ## manuscript states a random intercept and slope.  z_type = "int_slope" (the
  ## default) gives Z = (1, t, ..., t^(q-1)), i.e. (1, t) for q = 2, matching the
  ## text and the riboflavin model; z_type = "poly" reproduces the old runs.
  ## Neither branch draws random numbers, so the RNG stream is unchanged.
  if (is.null(z_override)) {
    q <- nrow(D_true)
    tvec <- rep(seq(0, 1, length.out = n_i), m)
    pw <- if (z_type == "int_slope") 0:(q - 1) else 1:q
    z <- sapply(pw, function(d) tvec^d)
    z <- matrix(z, nrow = N, ncol = q)
  } else {
    z <- as.matrix(z_override); q <- ncol(z)
    if (!all(dim(D_true) == c(q, q))) stop("D_true must be q x q")
  }

  make_Sigma <- function(pp, rho, structure, bs = block_size) {
    if (pp <= 0) return(NULL)
    if (structure == "ar1") {
      D <- abs(row(matrix(0, pp, pp)) - col(matrix(0, pp, pp))); rho^D
    } else if (structure == "equicorr") {
      (1 - rho) * diag(pp) + rho * matrix(1, pp, pp)
    } else {                                   # [NEW-3] block-exchangeable
      blk <- rep(seq_len(ceiling(pp / bs)), each = bs)[seq_len(pp)]
      S <- outer(blk, blk, function(a, b) ifelse(a == b, rho, 0))
      diag(S) <- 1; S
    }
  }
  Xc <- if (n_corr > 0) {
    SigmaX <- make_Sigma(n_corr, rho, corr_structure)
    MASS::mvrnorm(N, mu = rep(0, n_corr), Sigma = SigmaX)
  } else NULL

  if (length(bin_prob) == 1L) bin_prob <- rep(bin_prob, n_bin)
  if (n_bin > 0 && length(bin_prob) != n_bin) stop("bin_prob length")
  Xb <- if (n_bin > 0)
    matrix(rbinom(N * n_bin, 1, prob = rep(bin_prob, each = N)), ncol = n_bin) else NULL
  Xi <- if (n_indep > 0) matrix(rnorm(N * n_indep), ncol = n_indep) else NULL

  x <- if (binary_first) cbind(Xb, Xc, Xi) else cbind(Xc, Xb, Xi)
  if (shuffle_cols && p > 1) x <- x[, sample.int(p), drop = FALSE]

  if (center_x || scale_x) {
    is_bin <- apply(x, 2, function(col) all(col %in% c(0, 1)))
    cont_idx <- which(!is_bin)
    if (length(cont_idx) > 0) {
      xc <- x[, cont_idx, drop = FALSE]
      if (center_x) xc <- scale(xc, center = TRUE, scale = FALSE)
      if (scale_x)  xc <- scale(xc, center = center_x, scale = TRUE)
      x[, cont_idx] <- xc
    }
  }

  b <- MASS::mvrnorm(m, mu = rep(0, ncol(z)), Sigma = D_true)
  y <- numeric(N); s <- 1L
  for (j in 1:m) {
    idx <- s:(s + n_i - 1L); s <- s + n_i
    y[idx] <- x[idx, , drop = FALSE] %*% beta_true +
      as.vector(z[idx, , drop = FALSE] %*% b[j, ]) + rnorm(n_i, 0, sigma_true)
  }
  list(y = as.numeric(y), x = x, z = z, nj = rep(n_i, m))
}

# ---------------------------------------------------------------------------
# 2) Common lambda grid shared by glmnet and ncvreg          [FIX-2 / R1-3]
#    lambda_max = max_j |x_j' ytil| / n  (the smallest lambda giving beta = 0
#    under the (1/2n)||.||^2 + lambda*P(.) parameterisation used by BOTH
#    glmnet and ncvreg), then nlambda log-spaced values down to
#    lambda_max * min.ratio.
# ---------------------------------------------------------------------------
build_lambda <- function(X, ytil, nlambda = 100, min.ratio = NULL) {
  n <- nrow(X); p <- ncol(X)
  if (is.null(min.ratio)) min.ratio <- if (n > p) 1e-4 else 1e-2
  Xs <- scale(X, center = TRUE, scale = TRUE)
  Xs[is.na(Xs)] <- 0
  lam_max <- max(abs(crossprod(Xs, ytil - mean(ytil)))) / n
  if (!is.finite(lam_max) || lam_max <= 0) lam_max <- 1
  exp(seq(log(lam_max), log(lam_max * min.ratio), length.out = nlambda))
}

# ---------------------------------------------------------------------------
# 3) Penalised LMM via EM (complete data)
# ---------------------------------------------------------------------------
EM_LMM_Complete <- function(y, x, z, nj,
                            penalty  = c("lasso", "AdaptiveLasso", "SCAD", "MCP"),
                            alpha    = 1,
                            gamma    = 1,
                            tune     = c("1se", "min"),      # [NEW-1 / R1-2]
                            nfolds   = 10,
                            nlambda  = 100,                  # [FIX-2 / R1-3]
                            lambda.min.ratio = NULL,
                            lambda_refresh = Inf,            # [FIX-3] see below
                            tol      = 1e-5,
                            iter.max = 300,
                            seed     = 2025) {

  penalty <- match.arg(penalty); tune <- match.arg(tune)
  y <- as.numeric(y); x <- as.matrix(x); z <- as.matrix(z)
  m <- length(nj); N <- sum(nj); p <- ncol(x); q <- ncol(z)

  ## [FIX-5] Adaptive-Lasso weights.
  ## The original code recomputed w_j = 1/(|beta_j^(k)|^gamma + delta) at EVERY
  ## EM iteration from the CURRENT beta.  That is not the Adaptive Lasso of Zou
  ## (2006): once a noise variable acquires a non-zero coefficient its weight
  ## collapses and it can never be penalised out again, so the procedure is
  ## self-reinforcing and its specificity degrades badly as p grows.  We instead
  ## take the weights ONCE from a fixed initial root-n consistent estimator --
  ## here the converged EM-Lasso fit -- and hold them fixed, as the theory
  ## requires.
  ada_w <- NULL
  if (penalty == "AdaptiveLasso") {
    fit0 <- EM_LMM_Complete(y, x, z, nj, penalty = "lasso", alpha = alpha,
                            gamma = gamma, tune = tune, nfolds = nfolds,
                            nlambda = nlambda, lambda.min.ratio = lambda.min.ratio,
                            lambda_refresh = lambda_refresh, tol = tol,
                            iter.max = iter.max, seed = seed)
    ada_w <- 1 / (abs(fit0$beta)^gamma + 1e-6)
  }

  g_idx <- vector("list", m); s <- 1L
  for (j in 1:m) { g_idx[[j]] <- s:(s + nj[j] - 1L); s <- s + nj[j] }

  set.seed(seed)
  init  <- glmnet(x, y, lambda = 0.01, family = "gaussian",
                  intercept = FALSE, alpha = alpha, standardize = TRUE)
  beta  <- as.numeric(init$beta[, 1])
  sigma2 <- max(mean((y - as.vector(x %*% beta))^2), 1e-10)
  D <- diag(q); iD <- diag(q)

  iter <- 0L; crit <- 1; logLik_old <- -Inf
  lambda_seq <- NULL; foldid <- NULL; lam_fixed <- NULL

  while (crit > tol && iter < iter.max) {
    iter <- iter + 1L

    ## ---- E-step ----------------------------------------------------------
    ## [FIX-4] The original code built the M-step response with
    ##     backsolve(L, forwardsolve(t(L), yj, upper.tri = TRUE, transpose = TRUE))
    ## intending a GLS whitening.  Because t(L) is LOWER triangular, asking for
    ## its `upper.tri` part leaves only the DIAGONAL, so that expression silently
    ## reduces to backsolve(L, yj / diag(L)).  That is neither the EM
    ## pseudo-response of Algorithm 1, nor a valid whitening R^{-T} y.
    ## We replace it by the E-step the model actually implies:
    ##     Lambda_i = (D^{-1} + Z_i'Z_i/sigma2)^{-1},
    ##     a_i      = Lambda_i Z_i' (y_i - X_i beta)/sigma2,
    ##     ytil_i   = y_i - Z_i a_i,
    ## and the M-step regresses ytil on the ORIGINAL X (see eq. (10)).
    ytil_all <- numeric(N); ll_vec <- numeric(m)
    for (j in 1:m) {
      idx <- g_idx[[j]]
      xj <- x[idx, , drop = FALSE]; zj <- z[idx, , drop = FALSE]; yj <- y[idx]
      muj <- as.vector(xj %*% beta)

      Lam <- try(solve(iD + crossprod(zj) / sigma2), silent = TRUE)
      if (inherits(Lam, "try-error")) Lam <- diag(q)
      aj  <- Lam %*% crossprod(zj, yj - muj) / sigma2
      ytil_all[idx] <- yj - as.vector(zj %*% aj)

      Vj <- sigma2 * diag(nj[j]) + zj %*% D %*% t(zj); Vj <- (Vj + t(Vj)) / 2
      ll <- try(dmvnorm(yj, mean = muj, sigma = Vj, log = TRUE), silent = TRUE)
      ll_vec[j] <- if (inherits(ll, "try-error") || !is.finite(ll)) -1e6 else ll
    }
    Xtil_all <- x

    if (is.null(lambda_seq)) {
      set.seed(seed)
      foldid <- sample(rep(1:nfolds, length.out = length(ytil_all)))
      lambda_seq <- build_lambda(Xtil_all, ytil_all, nlambda, lambda.min.ratio)
    }

    ## ---- M-step (beta) ---------------------------------------------------
    do_cv <- is.null(lam_fixed)
    if (penalty %in% c("lasso", "AdaptiveLasso")) {
      pf <- if (penalty == "AdaptiveLasso") ada_w else rep(1, p)
      if (do_cv) {
        cvfit <- cv.glmnet(Xtil_all, ytil_all, family = "gaussian",
                           intercept = FALSE, alpha = alpha,
                           lambda = lambda_seq, foldid = foldid,
                           standardize = TRUE, penalty.factor = pf)
        lam <- if (tune == "min") cvfit$lambda.min else {
          i_min <- which.min(cvfit$cvm)
          ok <- which(cvfit$cvm <= cvfit$cvm[i_min] + cvfit$cvsd[i_min])
          max(cvfit$lambda[ok])                     # largest lambda within 1 SE
        }
        beta_new <- as.numeric(coef(cvfit, s = lam)[-1])
      } else {
        ## lambda is frozen: fit at that single value only (no CV, no full path)
        lam <- lam_fixed
        gf <- glmnet(Xtil_all, ytil_all, family = "gaussian", intercept = FALSE,
                     alpha = alpha, lambda = lam, standardize = TRUE,
                     penalty.factor = pf)
        beta_new <- as.numeric(gf$beta[, 1])
      }

    } else {
      gam <- if (penalty == "SCAD") 3.7 else 3  # [FIX-6] manuscript and ncvreg default both use gamma = 3 for MCP
      if (do_cv) {
        cvn <- cv.ncvreg(X = Xtil_all, y = ytil_all, family = "gaussian",
                         penalty = penalty, gamma = gam,
                         lambda = lambda_seq,        # [FIX-2] shared grid
                         fold = foldid)
        i_min <- which.min(cvn$cve)
        if (tune == "min") {
          lam <- cvn$lambda[i_min]
        } else {
          thr  <- cvn$cve[i_min] + cvn$cvse[i_min]
          ok   <- which(cvn$cve <= thr)
          # [FIX-1] lambda is DECREASING -> largest lambda is the SMALLEST index
          lam  <- cvn$lambda[min(ok)]
        }
        beta_new <- as.numeric(coef(cvn, lambda = lam)[-1])
      } else {
        ## lambda is frozen: a two-point path ending at lam keeps ncvreg's
        ## warm-start machinery happy while avoiding the full 100-point path
        lam <- lam_fixed
        nf  <- ncvreg(X = Xtil_all, y = ytil_all, family = "gaussian",
                      penalty = penalty, gamma = gam,
                      lambda = c(lam * 1.05, lam))
        beta_new <- as.numeric(coef(nf, lambda = lam)[-1])
      }
    }
    beta_new[is.na(beta_new)] <- 0
    beta_new[abs(beta_new) < 1e-6] <- 0

    ## ---- M-step (sigma^2, D) --------------------------------------------
    sigma_num <- 0; D_acc <- matrix(0, q, q)
    for (j in 1:m) {
      idx <- g_idx[[j]]
      xj <- x[idx, , drop = FALSE]; zj <- z[idx, , drop = FALSE]
      muj <- as.vector(xj %*% beta_new)
      Delta <- try(solve(iD + crossprod(zj) / sigma2), silent = TRUE)
      if (inherits(Delta, "try-error")) Delta <- diag(q)
      ub <- Delta %*% crossprod(zj, (y[idx] - muj)) / sigma2
      resid <- y[idx] - muj - as.vector(zj %*% ub)
      sigma_num <- sigma_num + sum(resid^2) + sum(diag(zj %*% Delta %*% t(zj)))
      D_acc <- D_acc + (Delta + ub %*% t(ub))
    }
    sigma2_new <- max(sigma_num / N, 1e-10)
    D_new <- as.matrix(D_acc / m + 1e-8 * diag(q)); D_new <- (D_new + t(D_new)) / 2
    iD_new <- try(solve(D_new), silent = TRUE)
    if (inherits(iD_new, "try-error")) {
      D_new <- as.matrix(nearPD(D_new)$mat); iD_new <- solve(D_new)
    }

    # [FIX-3] Freeze lambda after `lambda_refresh` burn-in iterations.
    # Re-running CV at EVERY EM iteration makes the penalised objective change
    # from one iteration to the next: lambda flips between adjacent grid points
    # forever, the EM limit-cycles and never meets the stopping rule (it always
    # exhausts iter.max) even though the selected set is stable after a handful
    # of iterations.  Freezing lambda after a short burn-in restores a genuine
    # monotone EM on a FIXED objective and is what makes the convergence
    # criterion meaningful.  Set lambda_refresh = Inf for the original
    # re-select-every-iteration behaviour.
    if (is.null(lam_fixed) && is.finite(lambda_refresh) && iter >= lambda_refresh)
      lam_fixed <- lam

    logLik <- sum(ll_vec)
    crit_ll <- if (iter > 1) abs(logLik / (logLik_old + 1e-12) - 1) else 1
    crit_b  <- max(abs(beta_new - beta))
    crit    <- if (iter > 1) max(crit_ll, crit_b) else 1
    logLik_old <- logLik
    beta <- beta_new; sigma2 <- sigma2_new; D <- D_new; iD <- iD_new
  }

  yhat <- numeric(N)
  for (j in 1:m) {
    idx <- g_idx[[j]]
    xj <- x[idx, , drop = FALSE]; zj <- z[idx, , drop = FALSE]
    Delta <- try(solve(iD + crossprod(zj) / sigma2), silent = TRUE)
    if (inherits(Delta, "try-error")) Delta <- diag(q)
    ub <- Delta %*% crossprod(zj, (y[idx] - xj %*% beta)) / sigma2
    yhat[idx] <- as.vector(xj %*% beta + zj %*% ub)
  }

  npar <- sum(beta != 0) + q * (q + 1) / 2 + 1
  list(beta = beta, sigma2 = sigma2, D = D, yhat = yhat,
       logLik = logLik_old, iter = iter,
       BIC = -2 * logLik_old + log(N) * npar,
       lambda = if (is.null(lam_fixed)) NA_real_ else lam_fixed,
       lambda.grid = lambda_seq)
}

# ---------------------------------------------------------------------------
# 4) Selection metrics -- specificity reported explicitly    [R1-4]
# ---------------------------------------------------------------------------
selection_metrics <- function(beta_est, beta_true, thr = 1e-4) {
  bt <- as.integer(beta_true != 0)
  bh <- as.integer(abs(beta_est) > thr)
  TP <- sum(bh & bt); TN <- sum(!bh & !bt)
  FP <- sum(bh & !bt); FN <- sum(!bh & bt)
  list(bh = bh, bt = bt,
       Accuracy    = (TP + TN) / length(bt),
       Sensitivity = if ((TP + FN) > 0) TP / (TP + FN) else NA_real_,
       Specificity = if ((TN + FP) > 0) TN / (TN + FP) else NA_real_)
}
