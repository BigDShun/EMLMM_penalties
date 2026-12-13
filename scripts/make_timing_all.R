# =============================================================================
#  Computing time in every configuration of the simulation study, from the
#  stored results (no simulation is run).  Writes tables/tab_timing_all.tex:
#  the median wall-clock time of one fit for each penalty and the wall-clock
#  time of the whole configuration (500 replications of the four fits, nine
#  workers), for the 29 configurations reported in the paper.  It then prints
#  the summary figures quoted with that table.
#
#  The per-fit times are in the .rds files.  The time of a whole job is not:
#  results/wall_clock.csv holds it, copied from the run logs.
#    Rscript scripts/make_timing_all.R        (from the repository root)
# =============================================================================
RES <- Sys.getenv("RESULTS_DIR", "results/simulation")
OUT <- Sys.getenv("TABLES_DIR", "tables"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
METHODS <- c("lasso", "AdaptiveLasso", "SCAD", "MCP")
f2 <- function(x) formatC(signif(x, 7), format = "f", digits = 2)   # as tab_timing.tex, so shared cells agree
f1 <- function(x) formatC(x, format = "f", digits = 1)

wall <- read.csv("results/wall_clock.csv", stringsAsFactors = FALSE)
wsim <- setNames(wall$minutes[wall$study == "simulation"], wall$job[wall$study == "simulation"])

## the 29 reported configurations (the four minimum-CV checks, *_min, are not reported)
tags <- sub("\\.rds$", "", list.files(RES, pattern = "^S.*\\.rds$"))
tags <- tags[!grepl("_min$", tags)]
stat <- do.call(rbind, lapply(tags, function(tg) {
  d <- readRDS(file.path(RES, paste0(tg, ".rds")))$metrics
  do.call(rbind, lapply(METHODS, function(m) {
    s <- d[d$Method == m, ]; cap <- s$Iter >= 300
    data.frame(config = tg, method = m, reps = nrow(s), med = median(s$Time),
               med_conv = median(s$Time[!cap]), pct_cap = 100 * mean(cap),
               wall = unname(wsim[tg]), p = if (grepl("^S3_", tg))
                 as.integer(sub("^S3_p([0-9]+)_.*$", "\\1", tg)) else 10L,
               stringsAsFactors = FALSE)
  }))
}))
stopifnot(length(tags) == 29, all(stat$reps == 500), !anyNA(stat$wall))
med <- function(tg, m) stat$med[stat$config == tg & stat$method == m]

## ---- the table --------------------------------------------------------------
out <- character(0)
grp <- function(title) out <<- c(out, sprintf("\\multicolumn{6}{l}{\\emph{%s}} \\\\", title))
add <- function(tg, label) out <<- c(out, sprintf("%s & %s & %s & %s & %s & %s \\\\", label,
  f2(med(tg, "lasso")), f2(med(tg, "AdaptiveLasso")), f2(med(tg, "SCAD")), f2(med(tg, "MCP")), f1(wsim[[tg]])))
mid <- function() out <<- c(out, "\\midrule")
for (S in c("S1", "S2")) {
  grp(if (S == "S1") "Scenario~1 ($p=10$, $p^{*}=4$, independent covariates)" else
                     "Scenario~2 ($p=10$, $p^{*}=4$, binary and AR(1) covariates)")
  add(paste0(S, "_c1_D1_const"), "$m=30$, $n_i=5$, $\\bD_1$")
  add(paste0(S, "_c2_D1_const"), "$m=60$, $n_i=10$, $\\bD_1$")
  add(paste0(S, "_c1_D2_const"), "$m=30$, $n_i=5$, $\\bD_2$")
  add(paste0(S, "_c2_D2_const"), "$m=60$, $n_i=10$, $\\bD_2$")
  add(paste0(S, "_c1_D1_het"),   "$m=30$, $n_i=5$, $\\bD_1$, heterogeneous")
  add(paste0(S, "_c2_D1_het"),   "$m=60$, $n_i=10$, $\\bD_1$, heterogeneous")
  mid()
}
msub <- function(p) if (as.integer(p) == 50) 30 else 100
grp("Scenario~3 (independent covariates, equal signals; $n_i=5$)")
for (x in list(c(50, 5, "D1"), c(50, 5, "D2"), c(50, 10, "D1"), c(50, 10, "D2"), c(500, 5, "D1"),
               c(500, 20, "D1"), c(500, 20, "D2"), c(1000, 10, "D1"), c(1000, 50, "D1"), c(1000, 50, "D2")))
  add(sprintf("S3_p%s_s%s_%s_const", x[1], x[2], x[3]),
      sprintf("$p=%s$, $p^{*}=%s$, $m=%s$, $\\bD_%s$", x[1], x[2], msub(x[1]),
              if (x[3] == "D1") 1 else 3))        # the files' D2 tag is the paper's D_3 in Scenario 3
mid()
grp("Scenario~3, heterogeneous signals ($\\bD_1$)")
for (x in list(c(50, 5), c(50, 10), c(500, 20)))
  add(sprintf("S3_p%s_s%s_D1_het", x[1], x[2]), sprintf("$p=%s$, $p^{*}=%s$, $m=%s$", x[1], x[2], msub(x[1])))
mid()
grp("Scenario~3, block-correlated covariates ($\\bD_1$)")
for (x in list(c(50, 5, 80), c(50, 10, 80), c(500, 20, 80), c(500, 20, 50)))
  add(sprintf("S3_p%s_s%s_D1_block%s", x[1], x[2], x[3]),
      sprintf("$p=%s$, $p^{*}=%s$, $m=%s$, $\\rho=%s$", x[1], x[2], msub(x[1]), x[3] / 100))
stopifnot(sum(!grepl("multicolumn|midrule", out)) == 29)
writeLines(out, file.path(OUT, "tab_timing_all.tex"))
cat("wrote", file.path(OUT, "tab_timing_all.tex"), "\n\n")

## ---- the figures quoted with the table ----------------------------------------
lo <- stat[stat$p <= 50, ]; hi <- stat[stat$p >= 500, ]
ratio <- function(d, m) sapply(unique(d$config), function(tg) med(tg, m) / med(tg, "lasso"))
cat(sprintf("p <= 50  (%d configurations): median time of a fit %s to %s s; whole run %s to %s min\n",
            length(unique(lo$config)), f2(min(lo$med)), f2(max(lo$med)), f1(min(lo$wall)), f1(max(lo$wall))))
cat(sprintf("p >= 500 (%d configurations): SCAD and MCP cost %s to %s times EMLMLasso; whole run %s to %s min\n",
            length(unique(hi$config)), f1(min(ratio(hi, "SCAD"), ratio(hi, "MCP"))),
            f1(max(ratio(hi, "SCAD"), ratio(hi, "MCP"))), f1(min(hi$wall)), f1(max(hi$wall))))
cat(sprintf("Adaptive Lasso costs %s to %s times EMLMLasso over the 29 configurations\n",
            f1(min(ratio(stat, "AdaptiveLasso"))), f1(max(ratio(stat, "AdaptiveLasso")))))
tot <- function(study, keep = TRUE) sum(wall$minutes[wall$study == study & keep]) / 60
cat(sprintf("wall-clock on nine workers: %s h for the 29 configurations, %s h unbalanced study, %s h burn-in study\n",
            f1(tot("simulation", !grepl("_min$", wall$job))), f1(tot("unbalanced")), f1(tot("burnin"))))
cat(sprintf("fits stopped at the 300-iteration cap: %s%% of %d\n",
            f1(100 * sum(stat$pct_cap / 100 * stat$reps) / sum(stat$reps)), sum(stat$reps)))
big <- stat[stat$pct_cap > 20, ]
if (nrow(big)) {
  cat("cells with more than 20% of fits at the cap (median over all fits / over the fits that met the stopping rule):\n")
  for (i in seq_len(nrow(big)))
    cat(sprintf("  %-26s %-13s %4.1f%% at cap, median %s s vs %s s (+%.0f%%)\n", big$config[i], big$method[i],
                big$pct_cap[i], f2(big$med[i]), f2(big$med_conv[i]), 100 * (big$med[i] / big$med_conv[i] - 1)))
}
