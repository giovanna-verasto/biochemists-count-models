# Who Publishes, and How Much? Zero-inflated and hurdle models for publication counts

Reproducible R code for an applied regression analysis of the number of articles published by
915 biochemistry PhD students (`bioChemists` data set), comparing linear, Poisson, negative
binomial, zero-inflated and hurdle regression models.

## Contents

- `analysis.R`: full analysis (exploratory analysis, model fitting, model comparison, diagnostics,
  figures and LaTeX tables). Running it prints all numerical results to the console.
- `data/bioChemists.csv`: copy of the data set (also available as `pscl::bioChemists`).
- `sessionInfo.txt`: R and package versions used.

## How to run

Requires R and the packages `pscl`, `MASS` and `ggplot2`.

```r
install.packages(c("pscl", "MASS", "ggplot2"))
```

From the repository folder:

```bash
Rscript analysis.R
```

The script creates the folders `figures/` and `tables/` with all figures (PDF) and tables
(LaTeX fragments) used in the article. Random elements (randomized quantile residuals and
cross-validation folds) use a fixed seed (`set.seed(2026)`).

## Data

The `bioChemists` data set is distributed with the R package `pscl`
(`data("bioChemists", package = "pscl")`); its documentation cites
Long, J. S. (1990), The origins of sex differences in science, *Social Forces*, 68, 1297-1316.
Variables: `art` (articles in the last 3 years of the PhD), `fem` (gender), `mar` (married),
`kid5` (children under 6), `phd` (prestige of the PhD program) and `ment` (articles by the mentor).
