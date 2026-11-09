# =============================================================================
#  Riboflavin application -- corrected implementation + the referee comment 7
#  (number of genes selected, overlap between selected sets, literature check)
#  and the referee comment 6 (runtime / memory).
#
#  [FIX-7] the original script fitted the EM with Z = intercept only, while
#  eq. (11) of the manuscript specifies a random intercept AND a random slope in
#  time.  Z is now (1, TIME), matching the model that is written down.
# =============================================================================
source("R/emlmm_core.R")
dir.create("results/riboflavin", showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages({library(lme4)})

DATA <- "data/riboflavinv100.csv"
dir.create("results", showWarnings = FALSE)

## ---- 1. data ---------------------------------------------------------------
ribo_raw <- read.csv(DATA, header = TRUE)
ribo     <- as.data.frame(t(ribo_raw))
colnames(ribo) <- ribo[1, ]; ribo <- ribo[-1, ]

sample_names <- rownames(ribo)
time_raw  <- as.numeric(sub(".*PT([0-9]+).*", "\\1", sample_names))
strain_id <- factor(sub(".*Fbat([0-9]+).*", "\\1", sample_names))

y_raw <- as.numeric(ribo[, 1])
X_raw <- as.data.frame(lapply(ribo[, -1], function(c) as.numeric(as.character(c))))

y_std    <- as.numeric(scale(y_raw))
X_std    <- scale(as.matrix(X_raw))
time_std <- as.numeric(scale(time_raw))

X_design <- cbind(X_std, TIME = time_std)
Z_design <- cbind(Intercept = 1, TIME = time_std)      # [FIX-7]

ord    <- order(strain_id)
y_ord  <- y_std[ord]; X_ord <- X_design[ord, , drop = FALSE]
Z_ord  <- Z_design[ord, , drop = FALSE]
id_ord <- strain_id[ord]; nj_ord <- as.numeric(table(id_ord))

cat(sprintf("n strains = %d, N obs = %d, p = %d, n_i in {%s}\n",
            length(nj_ord), length(y_ord), ncol(X_ord),
            paste(sort(unique(nj_ord)), collapse = ",")))

## ---- 2. fit the four penalties under BOTH tuning rules ---------------------
## With N = 71 and p = 101 the cross-validation curve is very flat relative to
## its standard error, and the one-standard-error rule returns the NULL model
## for the two convex penalties.  We therefore report both rules: the minimum-CV
## rule is used for the primary analysis (applied identically to all four
## penalties, so the comparison remains controlled), and the 1-SE rule is
## reported as a sensitivity check.
penalties <- c("lasso", "AdaptiveLasso", "SCAD", "MCP")
fits <- list(); timing <- NULL
for (tn in c("min", "1se")) {
  fits[[tn]] <- list()
  for (mth in penalties) {
    gc(reset = TRUE, full = TRUE)
    t0 <- proc.time()[["elapsed"]]
    fits[[tn]][[mth]] <- EM_LMM_Complete(y_ord, X_ord, Z_ord, nj = nj_ord,
                                        penalty = mth, alpha = 1, gamma = 1,
                                        tune = tn, nfolds = 10, nlambda = 100,
                                        lambda_refresh = 25L,
                                        tol = 1e-5, iter.max = 300, seed = 2025)
    el <- proc.time()[["elapsed"]] - t0; g <- gc()
    timing <- rbind(timing, data.frame(Tune = tn, Method = mth, Time = el,
                                       PeakMb = sum(g[, ncol(g)]),
                                       Iter = fits[[tn]][[mth]]$iter))
    cat(sprintf("[%3s] %-14s %6.2fs  iter=%3d  nonzero=%3d\n", tn, mth, el,
                fits[[tn]][[mth]]$iter, sum(abs(fits[[tn]][[mth]]$beta) > 1e-6)))
  }
}
cat("\n--- selection count under each tuning rule ---\n")
print(data.frame(Method = penalties,
  min_CV = vapply(fits[["min"]], function(f) sum(abs(f$beta) > 1e-6), integer(1)),
  one_SE = vapply(fits[["1se"]], function(f) sum(abs(f$beta) > 1e-6), integer(1)),
  row.names = NULL))

TUNE_MAIN <- "min"
fit_list  <- fits[[TUNE_MAIN]]

## ---- 3. selected sets ------------------------------------------------------
vn <- colnames(X_ord)
selected <- lapply(fit_list, function(f) vn[which(abs(f$beta) > 1e-6)])
genes    <- lapply(selected, function(s) setdiff(s, "TIME"))

sel_tab <- data.frame(
  Method    = penalties,
  n_genes   = vapply(genes, length, integer(1)),
  TIME      = vapply(selected, function(s) "TIME" %in% s, logical(1)),
  row.names = NULL)
cat("\n--- number of genes selected ---\n"); print(sel_tab)

## ---- 4. overlap between selected gene sets [R1-7] --------------------------
K <- length(penalties)
ov <- jac <- matrix(0, K, K, dimnames = list(penalties, penalties))
for (a in seq_len(K)) for (b in seq_len(K)) {
  A <- genes[[a]]; B <- genes[[b]]
  ov[a, b]  <- length(intersect(A, B))
  jac[a, b] <- if (length(union(A, B)) == 0) NA else
                 length(intersect(A, B)) / length(union(A, B))
}
cat("\n--- pairwise overlap (counts; diagonal = set size) ---\n"); print(ov)
cat("\n--- pairwise Jaccard similarity ---\n"); print(round(jac, 3))

core   <- Reduce(intersect, genes)
allsel <- sort(unique(unlist(genes)))
uniq   <- lapply(seq_len(K), function(a)
            setdiff(genes[[a]], unlist(genes[-a])))
names(uniq) <- penalties
cat("\n--- genes selected by ALL four penalties (", length(core), ") ---\n", sep = "")
print(core)
cat("\n--- genes unique to one penalty ---\n"); print(uniq)
cat("\n--- union of all selected genes:", length(allsel), "---\n")

## how often each gene is picked, across the four penalties
freq <- sort(table(unlist(genes)), decreasing = TRUE)
cat("\n--- selection frequency across the four penalties ---\n"); print(freq)

## ---- 5. post-selection lme4 + variance components --------------------------
dat_lmer <- data.frame(y_std = y_ord, Strain = id_ord,
                       TIME = Z_ord[, "TIME"],
                       X_ord[, setdiff(vn, "TIME"), drop = FALSE],
                       check.names = TRUE)
lmer_fits <- list(); varcomp <- NULL
for (mth in penalties) {
  sv <- make.names(setdiff(selected[[mth]], "TIME"))
  fp <- paste(c(sv, "TIME"), collapse = " + ")
  fm <- try(lmer(as.formula(paste0("y_std ~ ", fp, " + (1 + TIME | Strain)")),
                 data = dat_lmer, REML = TRUE,
                 control = lmerControl(check.conv.singular = "ignore")),
            silent = TRUE)
  if (inherits(fm, "try-error")) { cat("lmer failed for", mth, "\n"); next }
  lmer_fits[[mth]] <- fm
  vc <- VarCorr(fm); Dm <- as.matrix(vc[["Strain"]])
  varcomp <- rbind(varcomp, data.frame(Method = mth,
    sigma_int2 = Dm[1, 1], sigma_time2 = Dm[2, 2],
    sigma_eps2 = attr(vc, "sc")^2))
}
cat("\n--- post-selection variance components ---\n"); print(varcomp)

## ---- 6. 20-fold CV by strain ----------------------------------------------
set.seed(2025)
Kf <- 20; subj <- levels(id_ord)
fold <- setNames(sample(rep(1:Kf, length.out = length(subj))), subj)
cv <- NULL
for (k in 1:Kf) {
  te_s <- names(fold)[fold == k]; te <- which(id_ord %in% te_s); tr <- setdiff(seq_along(y_ord), te)
  if (!length(te)) next
  njt <- as.numeric(table(droplevels(id_ord[tr])))
  for (mth in penalties) {
    f <- try(EM_LMM_Complete(y_ord[tr], X_ord[tr, , drop = FALSE],
                             Z_ord[tr, , drop = FALSE], nj = njt,
                             penalty = mth, tune = TUNE_MAIN, nfolds = 10,
                             lambda_refresh = 25L,
                             tol = 1e-5, iter.max = 300, seed = 2025), silent = TRUE)
    if (inherits(f, "try-error")) next
    pred <- as.vector(X_ord[te, , drop = FALSE] %*% f$beta)
    cv <- rbind(cv, data.frame(Fold = k, Method = mth,
                               MSE = mean((y_ord[te] - pred)^2)))
  }
}
cv_sum <- cv %>% group_by(Method) %>%
  summarize(Mean = mean(MSE), SD = sd(MSE), Median = median(MSE),
            Min = min(MSE), Max = max(MSE), .groups = "drop")
cat("\n--- 20-fold CV MSE (fixed-effects prediction, new strains) ---\n")
print(as.data.frame(cv_sum))

cat("\n--- timing / memory ---\n"); print(timing)

saveRDS(list(fits = fit_list, fits_both = fits, tune_main = TUNE_MAIN, selected = selected, genes = genes,
             sel_tab = sel_tab, overlap = ov, jaccard = jac, core = core,
             unique = uniq, freq = freq, varcomp = varcomp,
             cv = cv, cv_sum = cv_sum, timing = timing,
             lmer = lmer_fits),
        "results/riboflavin/riboflavin.rds")
cat("\nSaved results/riboflavin/riboflavin.rds\n")
