# =============================================================================
#  The three figures of the riboflavin application, regenerated from
#  data/riboflavinv100.csv and results/riboflavin/riboflavin.rds.
#    Rscript scripts/make_figures.R        (from the repository root)
#  Writes figures/Figure6_Descriptive.pdf, figures/Figure_CV_MSE_riboflavin.pdf
#  and figures/Figure_QQplots_riboflavin.pdf.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(gridExtra); library(lme4) })
OUT <- Sys.getenv("FIGURES_DIR", "figures"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
res <- readRDS("results/riboflavin/riboflavin.rds")
LAB <- c(lasso = "EMLMLasso", AdaptiveLasso = "ALasso", SCAD = "SCAD", MCP = "MCP")

## ---- data, prepared exactly as in scripts/riboflavin.R ----------------------
ribo_raw <- read.csv("data/riboflavinv100.csv", header = TRUE)
ribo     <- as.data.frame(t(ribo_raw)); colnames(ribo) <- ribo[1, ]; ribo <- ribo[-1, ]
sample_names <- rownames(ribo)
time_raw  <- as.numeric(sub(".*PT([0-9]+).*", "\\1", sample_names))
strain_id <- factor(sub(".*Fbat([0-9]+).*", "\\1", sample_names))
y_std     <- as.numeric(scale(as.numeric(ribo[, 1])))
df <- data.frame(Strain = strain_id, Time_Raw = time_raw, Y_std = y_std)

## ---- Figure: descriptive (two panels) ----------------------------------------
p1 <- ggplot(df, aes(x = Strain, y = Y_std)) +
  geom_boxplot(fill = "lightblue", outlier.size = 0.5) + theme_bw(base_size = 12) +
  labs(title = "(a) Production Heterogeneity by Strain", y = "Std. Log-Riboflavin") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7))
p2 <- ggplot(df, aes(x = Time_Raw, y = Y_std, group = Strain)) +
  geom_line(alpha = 0.5, color = "darkblue") + geom_point(size = 0.8) +
  stat_smooth(aes(group = 1), method = "loess", formula = y ~ x, color = "red",
              se = FALSE, linetype = "dashed") +
  theme_bw(base_size = 12) +
  labs(title = "(b) Longitudinal Profiles", x = "Time (hours)", y = "Std. Log-Riboflavin")
pdf(file.path(OUT, "Figure6_Descriptive.pdf"), width = 10, height = 5)
grid.arrange(p1, p2, ncol = 2); invisible(dev.off())

## ---- Figure: 20-fold cross-validated MSE by penalty --------------------------
cv <- res$cv
cv$Method <- factor(LAB[cv$Method], levels = LAB)
nf <- length(unique(cv$Fold))
set.seed(1)                                  # jitter of the fold points only
p_cv <- ggplot(cv, aes(x = Method, y = MSE)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.6, colour = "grey30") +
  theme_bw(base_size = 12) +
  labs(x = "Penalty", y = "Fold-wise MSE, held-out strains")
ggsave(file.path(OUT, "Figure_CV_MSE_riboflavin.pdf"), p_cv, width = 6, height = 4)

## ---- Figure: Q-Q plots for the post-selection MCP fit -----------------------
mod <- res$lmer[["MCP"]]
re  <- ranef(mod)[[1]]                       # one grouping factor: strain
pdf(file.path(OUT, "Figure_QQplots_riboflavin.pdf"), width = 10, height = 4)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
for (k in 1:3) {
  x <- list(re[, 1], re[, 2], resid(mod))[[k]]
  qqnorm(x, main = c("Random intercepts", "Random slopes (time)", "Conditional residuals")[k], pch = 16)
  qqline(x, col = "red")
}
invisible(dev.off())
cat("figures written to", OUT, "\n")
