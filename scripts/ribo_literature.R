# =============================================================================
#  [R1-7] Comparison of the selected gene sets with genes previously reported
#  for the riboflavin data in the literature.
#
#  Benchmarks (all reported on the FULL p = 4088 riboflavin data):
#   * Buhlmann, Kalisch and Meier (2014), stability selection with the Lasso:
#       LYSC_at, YOAB_at, YXLD_at
#   * Buhlmann, Kalisch and Meier (2014), genes selected in at least 50 of 100
#     subsampled Lasso fits:
#       XTRA_at, YCKE_at, YDAR_at, YOAB_at, YWFO_at, YXLC_at, YXLD_at, YXLE_at
#  Only a subset of these genes survives into the riboflavinV100 screen, so the
#  comparison is made against that subset.
# =============================================================================
res <- readRDS("results/riboflavin/riboflavin.rds")
raw <- read.csv("data/riboflavinv100.csv", header = TRUE)
avail <- as.character(raw[[1]])[-1]          # drop the response row q_RIBFLV

stab <- c("LYSC_at", "YOAB_at", "YXLD_at")
subs <- c("XTRA_at", "YCKE_at", "YDAR_at", "YOAB_at",
          "YWFO_at", "YXLC_at", "YXLD_at", "YXLE_at")
lit  <- sort(unique(c(stab, subs)))

lit_in  <- intersect(lit, avail)
lit_out <- setdiff(lit, avail)
cat("Literature-reported genes:", length(lit), "\n")
cat("  present in riboflavinV100 (", length(lit_in), "): ",
    paste(lit_in, collapse = ", "), "\n", sep = "")
cat("  not in the V100 screen  (", length(lit_out), "): ",
    paste(lit_out, collapse = ", "), "\n", sep = "")

cat("\nRecovery of the ", length(lit_in), " available benchmark genes:\n", sep = "")
tab <- data.frame(Method = names(res$genes),
  n_selected = vapply(res$genes, length, integer(1)),
  n_benchmark_recovered = vapply(res$genes, function(g) length(intersect(g, lit_in)), integer(1)),
  recovered = vapply(res$genes, function(g)
      paste(intersect(g, lit_in), collapse = ", "), character(1)),
  row.names = NULL)
print(tab)

cat("\nBenchmark gene x method incidence:\n")
inc <- sapply(res$genes, function(g) as.integer(lit_in %in% g))
rownames(inc) <- lit_in
print(inc)

saveRDS(list(lit = lit, lit_in = lit_in, lit_out = lit_out,
             recovery = tab, incidence = inc), "results/riboflavin/ribo_literature.rds")
