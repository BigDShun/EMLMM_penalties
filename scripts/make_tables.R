# =============================================================================
#  Build LaTeX table bodies from results/*.rds
# =============================================================================
suppressPackageStartupMessages({library(dplyr)})
source("R/sim_run.R")
## RESULTS_DIR: results/simulation/ holds the stored production run (Z = (1, t));
## TABLES_DIR receives one .tex fragment per table.
RES <- Sys.getenv("RESULTS_DIR", "results/simulation")
OUT <- Sys.getenv("TABLES_DIR", "tables"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

METHODS <- c("lasso", "AdaptiveLasso", "SCAD", "MCP")
MLAB    <- c(lasso = "EMLMLasso", AdaptiveLasso = "ALasso", SCAD = "SCAD", MCP = "MCP")
f3 <- function(x) formatC(round(as.numeric(x), 3), format = "f", digits = 3)

## Turn an internal job tag into a printable LaTeX label (no underscores!)
pretty_tag <- function(tag) {
  ## the second covariance is the manuscript's D_2 in Scenarios 1-2 and D_3 in
  ## Scenario 3 (same variances as D_1, correlation 0.85); both are tagged "D2"
  d  <- if (!grepl("_D2_", tag)) "\\bD_1" else if (grepl("^S3_", tag)) "\\bD_3" else "\\bD_2"
  if (grepl("^S3_", tag)) {
    p  <- sub("^S3_p([0-9]+)_.*$", "\\1", tag)
    ps <- sub("^S3_p[0-9]+_s([0-9]+)_.*$", "\\1", tag)
    lab <- sprintf("$p=%s$, $p^{*}=%s$, $%s$", p, ps, d)
    if (grepl("_block", tag))
      lab <- sprintf("%s, $\\rho=%s$", lab,
                     sub("^.*_block([0-9]+)$", "0.\\1", tag))
    if (grepl("_het$", tag)) lab <- paste0(lab, ", het.")
    return(lab)
  }
  sc <- substr(tag, 1, 2)
  nn <- if (grepl("_c1_", tag)) "$m=30,n_i=5$" else "$m=60,n_i=10$"   # m subjects, n_i observations each
  lab <- sprintf("%s, %s, $%s$", sc, nn, d)
  if (grepl("_het$", tag))  lab <- paste0(lab, ", het.")
  if (grepl("_min$", tag))  lab <- paste0(lab, ", min-CV")
  lab
}


load_tag <- function(tag) {
  f <- file.path(RES, paste0(tag, ".rds"))
  if (!file.exists(f)) return(NULL)
  readRDS(f)
}

## One table = two case-columns (c1, c2) x four methods.
## Rows: per-coefficient correct-classification, then summary rows.
sim_table <- function(tag_c1, tag_c2, label = NULL) {
  r1 <- load_tag(tag_c1); r2 <- load_tag(tag_c2)
  if (is.null(r1) || is.null(r2)) { message("missing: ", tag_c1, " / ", tag_c2); return(invisible(NULL)) }

  bt <- r1$beta_true; p <- length(bt)
  getrow <- function(r, j) sapply(METHODS, function(m) {
    v <- r$perbeta$Correct[r$perbeta$Method == m & r$perbeta$j == j]; if (length(v)) v else NA })
  sm <- function(r) summarise_sim(r$metrics) %>% arrange(match(Method, METHODS))

  lines <- character(0)
  for (j in seq_len(p)) {
    nm <- sprintf("$\\beta_{%d}=%s$", j,
                  formatC(bt[j], format = "f", digits = if (bt[j] %% 1 == 0) 0 else 1))
    lines <- c(lines, paste0(nm, " & ",
      paste(c(f3(getrow(r1, j)), f3(getrow(r2, j))), collapse = " & "), " \\\\"))
  }
  s1 <- sm(r1); s2 <- sm(r2)
  addrow <- function(nm, col) paste0(nm, " & ",
    paste(c(f3(s1[[col]]), f3(s2[[col]])), collapse = " & "), " \\\\")
  lines <- c(lines, "\\midrule",
             addrow("Sensitivity", "Sensitivity"),
             addrow("Specificity", "Specificity"),
             addrow("Accuracy",    "Accuracy"),
             "\\midrule",
             addrow("RMSE($\\hat{\\bbeta}$)", "RMSE_beta"),
             addrow("RMSE(pred.)",            "RMSE"),
             addrow("$R^2$",                  "R2"))
  out <- paste(lines, collapse = "\n")
  if (!is.null(label)) writeLines(out, file.path(OUT, paste0(label, ".tex")))
  cat("\n===== ", label %||% tag_c1, " =====\n", out, "\n", sep = "")
  invisible(out)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

## Compact summary table: one row per (scenario, method)
summary_table <- function(tags, label, cols = c("Sensitivity","Specificity",
                                                "Accuracy","RMSE_beta","RMSE","R2")) {
  rs <- lapply(tags, load_tag); names(rs) <- tags
  rs <- rs[!vapply(rs, is.null, logical(1))]
  if (!length(rs)) { message("no results for ", label); return(invisible(NULL)) }
  d <- bind_rows(lapply(rs, function(r) summarise_sim(r$metrics)))
  d <- d %>% arrange(Scenario, match(Method, METHODS))
  lines <- apply(d, 1, function(row)
    paste0(pretty_tag(row[["Scenario"]]), " & ", MLAB[[row[["Method"]]]], " & ",
           paste(f3(row[cols]), collapse = " & "), " \\\\"))
  out <- paste(lines, collapse = "\n")
  writeLines(out, file.path(OUT, paste0(label, ".tex")))
  cat("\n===== ", label, " =====\n", out, "\n", sep = "")
  invisible(out)
}

## Timing / memory table
timing_table <- function(tags, label = "timing") {
  rs <- lapply(tags, load_tag); rs <- rs[!vapply(rs, is.null, logical(1))]
  if (!length(rs)) { message("no results for timing"); return(invisible(NULL)) }
  d <- bind_rows(lapply(rs, function(r) r$metrics)) %>%
    group_by(Scenario, Method) %>%
    summarize(MedTime = median(Time), MeanTime = mean(Time),
              MedIter = median(Iter), MedMem = median(MemMiB),
              .groups = "drop") %>%
    arrange(Scenario, match(Method, METHODS))
  lines <- apply(d, 1, function(row)
    paste0(pretty_tag(row[["Scenario"]]), " & ", MLAB[[row[["Method"]]]], " & ",
           formatC(as.numeric(row[["MedTime"]]), format = "f", digits = 2), " & ",
           formatC(as.numeric(row[["MedIter"]]), format = "f", digits = 0), " & ",
           formatC(as.numeric(row[["MedMem"]]),  format = "f", digits = 1), " \\\\"))
  out <- paste(lines, collapse = "\n")
  writeLines(out, file.path(OUT, paste0(label, ".tex")))
  cat("\n===== ", label, " =====\n", out, "\n", sep = "")
  invisible(out)
}

if (!interactive()) {
  avail <- sub("\\.rds$", "", list.files(RES, pattern = "\\.rds$"))
  cat("available results:\n"); print(avail)
  sim_table("S1_c1_D1_const", "S1_c2_D1_const", "tab_S1_D1_const")
  summary_table(grep("^S3_", avail, value = TRUE), "tab_block")
  sim_table("S2_c1_D1_const", "S2_c2_D1_const", "tab_S2_D1_const")
  sim_table("S1_c1_D2_const", "S1_c2_D2_const", "tab_S1_D2_const")
  sim_table("S2_c1_D2_const", "S2_c2_D2_const", "tab_S2_D2_const")
  sim_table("S1_c1_D1_het",   "S1_c2_D1_het",   "tab_S1_D1_het")
  sim_table("S2_c1_D1_het",   "S2_c2_D1_het",   "tab_S2_D1_het")
  summary_table(grep("_min$", avail, value = TRUE), "tab_tune_min")
  ## Representative configurations only: the full 33-job timing list is far too
  ## long for the paper.  One low-dimensional case, then the high-dimensional
  ## ladder in p and p*, which is where the cost differences actually appear.
  timing_table(intersect(c("S1_c1_D1_const", "S2_c1_D1_const",
                           "S3_p50_s10_D1_const", "S3_p500_s5_D1_const",
                           "S3_p500_s20_D1_const", "S3_p1000_s10_D1_const",
                           "S3_p1000_s50_D1_const"), avail), "tab_timing")
}

## ---------------------------------------------------------------------------
## Scenario 3 (and its block / heterogeneous variants): one block of four rows
## per (p, p*, D) configuration, matching the layout of Table~\ref{tab:highdim}.
## ---------------------------------------------------------------------------
highdim_table <- function(tags, label) {
  tags <- tags[file.exists(file.path(RES, paste0(tags, ".rds")))]
  if (!length(tags)) { cat("no results for", label, "\n"); return(invisible(NULL)) }
  out <- character(0)
  for (k in seq_along(tags)) {
    tg <- tags[k]
    d  <- summarise_sim(readRDS(file.path(RES, paste0(tg, ".rds")))$metrics)
    p  <- sub("^S3_p([0-9]+)_.*$", "\\1", tg)
    ps <- sub("^S3_p[0-9]+_s([0-9]+)_.*$", "\\1", tg)
    dd <- if (grepl("_D2_", tg)) "$\\bD_3$" else "$\\bD_1$"   # Scenario 3: the manuscript's D_3
    if (k > 1) out <- c(out, "\\midrule")
    for (i in seq_along(METHODS)) {
      r <- d[d$Method == METHODS[i], ]
      if (!nrow(r)) next
      lead <- if (i == 1) sprintf("%s & %s & %s", p, ps, dd) else "     &      &        "
      out <- c(out, sprintf("%s & %-10s & %s & %s & %s & %s \\\\",
                            lead, MLAB[[METHODS[i]]],
                            f3(r$Sensitivity), f3(r$Specificity),
                            f3(r$Accuracy), f3(r$RMSE_beta)))
    }
  }
  writeLines(out, file.path(OUT, paste0(label, ".tex")))
  cat("=====", label, "=====\n"); cat(head(out, 10), sep = "\n"); cat("\n")
}

s3 <- grep("^S3_", avail, value = TRUE)
ord <- function(v) v[order(as.integer(sub("^S3_p([0-9]+)_.*$","\\1",v)),
                           as.integer(sub("^S3_p[0-9]+_s([0-9]+)_.*$","\\1",v)))]
highdim_table(ord(grep("_const$",  s3, value = TRUE)), "tab_S3_const")
highdim_table(ord(grep("_block50$", s3, value = TRUE)), "tab_S3_block50")
highdim_table(ord(grep("_block80$", s3, value = TRUE)), "tab_S3_block80")
highdim_table(ord(grep("^S3_.*_het$", s3, value = TRUE)), "tab_S3_het")
