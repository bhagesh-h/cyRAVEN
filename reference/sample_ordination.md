# Where whole samples lie relative to one another

A principal component analysis of the samples (classical MDS on
Euclidean distances, which is the same thing): once on each sample's
centred log-ratio composition of the exclusive labels, once on its
per-population marker medians, as the standard first look of the
reference cytometry workflow (Nowicka et al. 2017). An outlier sample,
or a batch that separates the cohort, shows before any test is read.
Descriptive only: no test.

## Usage

``` r
sample_ordination(clr_tab = NULL, mfi = NULL, min_cells = 20L)
```

## Arguments

- clr_tab:

  table from
  [`clr_frequencies()`](https://bhagesh-h.github.io/cyRAVEN/reference/clr_frequencies.md),
  or NULL.

- mfi:

  population_marker_mfi table, or NULL.

- min_cells:

  per-sample floor for a median to count. Default 20L.

## Value

data.frame(sample_id, basis, PC1, PC2, pct_var_PC1, pct_var_PC2,
n_features), or NULL.

## Details

Features missing in any sample (a population too small to have a median
there) are left out rather than imputed.
