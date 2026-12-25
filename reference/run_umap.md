# Build the UMAP input matrix and run the embedding

Scales each feature of the transformed matrix and returns UMAP
coordinates. The matrix should hold gated cells only; debris would
otherwise determine the scaling. The default is the percentile range;
see
[`umap_scale_method()`](https://bhagesh-h.github.io/cyRAVEN/reference/umap_scale_method.md)
for the choice of method.

## Usage

``` r
run_umap(
  mat,
  scale_method = "range",
  n_neighbors = 30L,
  min_dist = 0.3,
  metric = "euclidean",
  n_epochs = 200L,
  seed = 42L,
  n_threads = 2L,
  ret_model = FALSE,
  fast = FALSE
)
```

## Arguments

- mat:

  numeric matrix, cells x features, already asinh-transformed.

- scale_method:

  "range" (percentile range), "robust" (median/MAD), "zscore", or
  "none". See
  [`scale_features()`](https://bhagesh-h.github.io/cyRAVEN/reference/scale_features.md).

- n_neighbors, min_dist, metric, n_epochs:

  uwot parameters.

- seed:

  RNG seed for reproducible coordinates. It is handed to uwot, which
  calls [`set.seed()`](https://rdrr.io/r/base/Random.html) with it, so
  the session's random stream is reset.

- n_threads:

  threads for uwot, 2 by default.

- ret_model:

  if TRUE, uwot keeps the trained model, so that later batches can be
  projected into this embedding (see
  [`save_umap_model()`](https://bhagesh-h.github.io/cyRAVEN/reference/save_umap_model.md)
  and
  [`project_umap()`](https://bhagesh-h.github.io/cyRAVEN/reference/project_umap.md)).
  Default FALSE.

  The coordinates differ between TRUE and FALSE for the same seed,
  because uwot builds the nearest-neighbour index in a different way (on
  3,000 x 6 synthetic cells: correlation 0.96 per axis). Both are
  reproducible and equally valid. Adding `--save-umap-model` to a
  finished analysis therefore redraws the UMAP, so decide on it at the
  start of a study.

- fast:

  run the SGD on `n_threads` with `batch = TRUE`: faster and
  reproducible with a seed, but not the default layout (`--umap-fast`).

## Value

list(coords = 2-column matrix, params = list of settings used)

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4, n_cells = 500)
m <- as.matrix(x$cells[, c("CD3", "CD4", "CD8", "CD19", "CD14")])
u <- run_umap(m, n_neighbors = 15, n_epochs = 50, n_threads = 1)
head(u$coords)
#>          umap_1    umap_2
#> [1,] -0.3562467  1.373989
#> [2,] -4.9041646  3.460277
#> [3,]  2.3880755  3.697135
#> [4,]  4.7473222 -3.371908
#> [5,] -6.8567251  1.063267
#> [6,]  3.8328609  2.900547
```
