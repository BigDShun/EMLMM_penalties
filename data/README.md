# Data

`riboflavinv100.csv` — the *riboflavinV100* data set: log riboflavin production
rate (first row, `y`) and the expression of the 100 genes with the largest
empirical variance (rows 2–101) for 71 samples of *Bacillus subtilis* (columns;
the header carries the sample names). The sample name encodes the strain
(`Fbat<id>`) and the sampling time in hours (`PT<24|30|48|52>`), which the
scripts parse to build the 28 strains × 2–4 time points longitudinal structure.

The data were made publicly available by DSM Nutritional Products in the
supplementary material of Bühlmann, Kalisch and Meier (2014), *High-dimensional
statistics with a view toward applications in biology*, Annual Review of
Statistics and Its Application 1, 255–278, and are distributed in the R package
`hdi` as `riboflavinV100` (there with samples as rows). This file is the same
data in the transposed orientation used by the original *EMLMLasso* code of
Oliveira et al. The `y` values and gene expressions are as published; only the
layout differs.
