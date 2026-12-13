# =============================================================================
#  Per-coefficient selection frequencies under heterogeneous signals
#  (Scenarios 1 and 2, beta = (2, 1.5, 1, 0.5, 0, ..., 0)), from the stored
#  results.  Writes tables/tab_perbeta.tex.
#    Rscript scripts/make_perbeta.R        (from the repository root)
# =============================================================================
RES <- Sys.getenv("RESULTS_DIR", "results/simulation")
OUT <- Sys.getenv("TABLES_DIR", "tables"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
cfg <- list(c("S1_c1_D1_het", "Scenario~1, $m=30$, $n_i=5$"),  c("S1_c2_D1_het", "Scenario~1, $m=60$, $n_i=10$"),
            c("S2_c1_D1_het", "Scenario~2, $m=30$, $n_i=5$"),  c("S2_c2_D1_het", "Scenario~2, $m=60$, $n_i=10$"))
lab <- c(lasso = "EMLMLasso", AdaptiveLasso = "ALasso", SCAD = "SCAD", MCP = "MCP")
f <- function(x) sprintf("%.3f", x)
L <- c("\\begin{table}[htp]", "\\centering\\small\\setlength{\\tabcolsep}{4pt}",
 "\\caption{Per-coefficient selection frequencies under heterogeneous signals, $\\bbeta=(2,1.5,1,0.5,0,\\ldots,0)$, $\\bD_1$, 500 replications. True values in parentheses; the last column averages the selection frequency over the six null coefficients.}",
 "\\label{tab:perbeta}", "\\begin{tabular}{lccccc}", "\\hline",
 "Penalty & $\\beta_1$ & $\\beta_2$ & $\\beta_3$ & $\\beta_4$ & null \\\\",
 "& $(2)$ & $(1.5)$ & $(1)$ & $(0.5)$ & $(0)$ \\\\", "\\hline")
for (cc in cfg) {
  r <- readRDS(file.path(RES, paste0(cc[1], ".rds"))); pb <- r$perbeta
  stopifnot(all(r$beta_true[1:4] == c(2, 1.5, 1, 0.5)), all(r$beta_true[-(1:4)] == 0), length(r$beta_true) == 10)
  L <- c(L, sprintf("\\multicolumn{6}{l}{\\textit{%s}} \\\\", cc[2]))
  for (m in names(lab)) {
    s <- pb[pb$Method == m, ]; a <- s$SelFreq[match(1:4, s$j)]; nul <- mean(s$SelFreq[s$j > 4])
    L <- c(L, sprintf("%s & %s & %s & %s & %s & %s \\\\", lab[m], f(a[1]), f(a[2]), f(a[3]), f(a[4]), f(nul)))
  }
  L <- c(L, "\\hline")
}
L <- c(L, "\\end{tabular}", "\\end{table}")
writeLines(L, file.path(OUT, "tab_perbeta.tex")); cat("wrote", file.path(OUT, "tab_perbeta.tex"), "\n")
