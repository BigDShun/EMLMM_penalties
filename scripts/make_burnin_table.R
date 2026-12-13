# Burn-in study -> LaTeX fragment. For each configuration and each K0:
# cost (iterations, cap hits, time) and the largest deviation from the
# never-freeze baseline (K0 = Inf) over the four penalties.
suppressPackageStartupMessages(library(dplyr))
OUT <- Sys.getenv("TABLES_DIR", "tables"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
M <- c("lasso","AdaptiveLasso","SCAD","MCP")
f3 <- function(x) formatC(round(x,3), format="f", digits=3)
rows <- character(0); summ <- NULL
for (cf in c("p10","p50","p500")) {
  fs <- list.files("results/burnin", pattern=paste0("^",cf,"_K.*[.]rds$"), full.names=TRUE)
  if (!length(fs)) next
  dat <- lapply(fs, readRDS); names(dat) <- sapply(dat, function(d) as.character(d$K0))
  if (!"Inf" %in% names(dat)) { cat("no baseline yet for", cf, "\n"); next }
  base <- dat[["Inf"]]$metrics %>% group_by(Method) %>%
          summarize(spec=mean(Specificity), rmse=mean(RMSE_beta), .groups="drop")
  ks <- suppressWarnings(as.numeric(names(dat))); ord <- order(ks, na.last=TRUE)
  lab <- switch(cf, p10="$p=10$, $p^{*}=4$, $m=30$",
                    p50="$p=50$, $p^{*}=10$, $m=30$",
                    p500="$p=500$, $p^{*}=20$, $m=100$")
  rows <- c(rows, sprintf("\\multicolumn{6}{l}{\\emph{%s}} \\\\", lab))
  for (i in ord) {
    d <- dat[[i]]; m <- d$metrics
    a <- m %>% group_by(Method) %>% summarize(spec=mean(Specificity), rmse=mean(RMSE_beta), .groups="drop")
    j <- match(base$Method, a$Method)
    dspec <- max(abs(a$spec[j]-base$spec)); drmse <- max(abs(a$rmse[j]-base$rmse))
    kk <- if (is.finite(d$K0)) as.character(d$K0) else "$\\infty$ (no freeze)"
    rows <- c(rows, sprintf("%s & %.0f & %.0f & %.1f & %s & %s \\\\", kk,
              mean(m$Iter), 100*mean(m$Iter>=300), median(m$Time),
              if (is.finite(d$K0)) f3(dspec) else "---",
              if (is.finite(d$K0)) f3(drmse) else "---"))
    summ <- rbind(summ, data.frame(config=cf, K0=d$K0, iters=mean(m$Iter),
             cap=100*mean(m$Iter>=300), time=median(m$Time), dspec=dspec, drmse=drmse,
             speedup=NA_real_, nsim=d$nsim))
  }
  rows <- c(rows, "\\midrule")
}
if (length(rows)) {
  rows <- rows[-length(rows)]
  writeLines(rows, file.path(OUT, "tab_burnin.tex"))
  cat("wrote", file.path(OUT,"tab_burnin.tex"), "\n\n")
  for (cf in unique(summ$config)) { s <- summ[summ$config==cf,]
    s$speedup <- s$time[!is.finite(s$K0)] / s$time
    print(s[order(s$K0),], row.names=FALSE, digits=3) }
}
