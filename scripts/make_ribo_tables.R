# =============================================================================
#  LaTeX fragments for the riboflavin application (the referee, comments 6 & 7)
# =============================================================================
res <- readRDS("results/riboflavin/riboflavin.rds")
lit <- readRDS("results/riboflavin/ribo_literature.rds")
OUT <- Sys.getenv("TABLES_DIR", "tables"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MLAB <- c(lasso = "EMLMLasso", AdaptiveLasso = "ALasso", SCAD = "SCAD", MCP = "MCP")
pens <- names(MLAB)
tt   <- function(g) paste0("\\texttt{", gsub("_", "\\\\_", g), "}")
f3   <- function(x) formatC(round(as.numeric(x), 3), format = "f", digits = 3)

## --- counts under both tuning rules ----------------------------------------
nz <- function(f) sum(abs(f$beta) > 1e-6)
cnt <- sapply(pens, function(m) c(
  min = nz(res$fits_both[["min"]][[m]]),
  se  = nz(res$fits_both[["1se"]][[m]])))
timesel <- vapply(pens, function(m) "TIME" %in% res$selected[[m]], logical(1))
writeLines(vapply(pens, function(m) sprintf("%s & %d & %d & %s \\\\",
    MLAB[[m]], cnt["min", m], cnt["se", m],
    if (timesel[[m]]) "yes" else "no"), character(1)),
  file.path(OUT, "tab_ribo_counts.tex"))

## --- selected gene lists ----------------------------------------------------
wrap <- function(v, per = 7) {
  if (!length(v)) return("---")
  chunks <- split(v, ceiling(seq_along(v) / per))
  paste(vapply(chunks, function(cc) paste(tt(cc), collapse = ", "), character(1)),
        collapse = ",\\\\\n  & ")
}
writeLines(vapply(pens, function(m)
    sprintf("%s\n& %s \\\\[3pt]", MLAB[[m]], wrap(res$selected[[m]])), character(1)),
  file.path(OUT, "tab_ribo_genes.tex"))

## --- overlap matrix: lower = counts, upper = Jaccard, diag = set size -------
ov <- res$overlap; jc <- res$jaccard
rows <- character(0)
for (a in seq_along(pens)) {
  cells <- character(length(pens))
  for (b in seq_along(pens)) {
    cells[b] <- if (a == b) sprintf("\\textbf{%d}", ov[a, a])
                else if (b < a) sprintf("%d", ov[a, b])
                else f3(jc[a, b])
  }
  rows <- c(rows, paste0(MLAB[[pens[a]]], " & ", paste(cells, collapse = " & "), " \\\\"))
}
writeLines(rows, file.path(OUT, "tab_ribo_overlap.tex"))

## --- literature recovery ----------------------------------------------------
rec <- lit$recovery
writeLines(vapply(pens, function(m) {
  r <- rec[rec$Method == m, ]
  sprintf("%s & %d & %d of %d & %s \\\\", MLAB[[m]], r$n_selected,
          r$n_benchmark_recovered, length(lit$lit_in),
          if (nzchar(r$recovered)) paste(tt(strsplit(r$recovered, ", ")[[1]]), collapse = ", ") else "---")
}, character(1)), file.path(OUT, "tab_ribo_lit.tex"))

## --- variance components ----------------------------------------------------
vc <- res$varcomp
writeLines(c(
  paste0("Intercept ($\\widehat{D}_{11}$) & ",
         paste(f3(vc$sigma_int2[match(pens, vc$Method)]), collapse = " & "), " \\\\"),
  paste0("Time slope ($\\widehat{D}_{22}$) & ",
         paste(f3(vc$sigma_time2[match(pens, vc$Method)]), collapse = " & "), " \\\\"),
  paste0("Residual ($\\hat{\\sigma}^2_\\varepsilon$) & ",
         paste(f3(vc$sigma_eps2[match(pens, vc$Method)]), collapse = " & "), " \\\\")),
  file.path(OUT, "tab_ribo_varcomp.tex"))

## --- CV MSE -----------------------------------------------------------------
cs <- as.data.frame(res$cv_sum)
writeLines(vapply(pens, function(m) {
  r <- cs[cs$Method == m, ]
  if (!nrow(r)) return(sprintf("%s & --- & --- & --- & --- & --- \\\\", MLAB[[m]]))
  sprintf("%s & %s & %s & %s & %s & %s \\\\", MLAB[[m]],
          f3(r$Mean), f3(r$SD), f3(r$Median), f3(r$Min), f3(r$Max))
}, character(1)), file.path(OUT, "tab_ribo_cv.tex"))

## --- application timing [R1-6] ---------------------------------------------
tm <- res$timing[res$timing$Tune == res$tune_main, ]
writeLines(vapply(pens, function(m) {
  r <- tm[tm$Method == m, ]
  sprintf("%s & %s & %d & %s \\\\", MLAB[[m]],
          formatC(r$Time, format = "f", digits = 2), as.integer(r$Iter),
          formatC(r$PeakMb, format = "f", digits = 1))
}, character(1)), file.path(OUT, "tab_ribo_timing.tex"))

cat("wrote riboflavin LaTeX fragments to", OUT, "\n")
for (f in list.files(OUT, pattern = "^tab_ribo", full.names = TRUE)) {
  cat("\n---", basename(f), "---\n"); cat(readLines(f), sep = "\n"); cat("\n")
}
