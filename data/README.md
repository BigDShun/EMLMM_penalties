# Data

The application uses the *riboflavinV100* data: the log riboflavin production
rate and the log expression of 100 genes for 71 samples of *Bacillus subtilis*.
**The data are not part of this repository.**

**How the scripts get them.** `load_riboflavin()` in `R/riboflavin_data.R`
downloads the source file of the R package `hdi` (version 0.1-10, licence GPL)
from the CRAN archive once (2.1 MB), takes the full data from it (4088 genes),
keeps the 100 genes with the largest empirical variance, and stores the result in
this folder, where git ignores it. Nothing has to be installed. The sample names
encode the strain (`Fbat<id>`) and the sampling time in hours
(`PT<24|30|48|52>`), which the scripts parse to build the structure of 28 strains
with 2–4 time points.

**Source.** The data were provided by DSM (Kaiseraugst, Switzerland) and made
publicly available by Bühlmann, Kalisch and Meier (2014), *High-dimensional
statistics with a view toward applications in biology*, Annual Review of
Statistics and Its Application 1, 255–278,
doi:10.1146/annurev-statistics-022513-115545. The supplementary material of that
article contains the full data and the 100-gene subset. The package `hdi`
(doi:10.32614/CRAN.package.hdi) is by Lukas Meier, Ruben Dezeure, Nicolai
Meinshausen, Martin Maechler and Peter Bühlmann.

**Terms.** The MIT licence of this repository covers the code and the stored
results, not the data. If you use the data, please cite Bühlmann, Kalisch and
Meier (2014).
