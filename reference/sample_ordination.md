# Where whole samples lie relative to one another

A principal component analysis of the samples (classical MDS on
Euclidean distances is the same): once on each sample's centred
log-ratio composition of the exclusive labels, once on its marker
medians per population, as in the CyTOF workflow of Nowicka et al.
(2017). It shows outlier samples and batches that separate the cohort.
It is descriptive and contains no test.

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

Features missing in any sample, such as the median of a population that
is too small there, are left out.
