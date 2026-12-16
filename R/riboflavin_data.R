# =============================================================================
#  The riboflavinV100 data.  They are not part of this repository.  They are taken
#  from the R package hdi (Meier, Dezeure, Meinshausen, Maechler, Buehlmann;
#  licence GPL), which ships the full data of Buehlmann, Kalisch and Meier (2014):
#  71 samples, 4088 genes.  hdi is in the CRAN archive, so its source file (2.1 MB)
#  is downloaded once, the 100 genes with the largest empirical variance are kept,
#  and the result is stored in data/, where git ignores it.  See data/README.md.
#
#  load_riboflavin() returns one row per variable (first the response q_RIBFLV,
#  the log riboflavin production rate, then the genes by decreasing variance) and
#  one column per sample, after a first column X with the variable names.
# =============================================================================
HDI_SOURCE <- "https://cran.r-project.org/src/contrib/Archive/hdi/hdi_0.1-10.tar.gz"

load_riboflavin <- function(cache = "data/riboflavinV100.rds", source = HDI_SOURCE) {
  if (file.exists(cache)) return(readRDS(cache))
  tmp <- tempfile("hdi"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE))
  tgz <- file.path(tmp, "hdi.tar.gz"); rda <- "hdi/data/riboflavin.RData"
  utils::download.file(source, tgz, mode = "wb", quiet = TRUE)
  utils::untar(tgz, files = rda, exdir = tmp)
  e <- new.env(); load(file.path(tmp, rda), envir = e)
  x <- unclass(e$riboflavin$x); y <- as.numeric(e$riboflavin$y)
  samples <- if (is.null(rownames(x))) rownames(e$riboflavin) else rownames(x)
  stopifnot(identical(dim(x), c(71L, 4088L)), length(y) == 71,
            length(samples) == 71, grepl("Fbat[0-9]+_?PT[0-9]+", samples))
  x   <- x[, order(apply(x, 2, var), decreasing = TRUE)[1:100]]
  out <- data.frame(X = c("q_RIBFLV", colnames(x)), rbind(y, t(x)))
  names(out)[-1] <- make.names(samples); rownames(out) <- NULL
  dir.create(dirname(cache), showWarnings = FALSE); saveRDS(out, cache)
  out
}
