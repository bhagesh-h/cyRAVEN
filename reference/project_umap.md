# Project new cells into a saved embedding

Stops when a marker of the model is missing from the new cells. Filling
the gap with zeros would give coordinates without a meaning.

## Usage

``` r
project_umap(saved, mat, n_threads = 1L, transform = NULL)
```

## Arguments

- saved:

  A model loaded by
  [`load_umap_model()`](https://bhagesh-h.github.io/cyRAVEN/reference/load_umap_model.md).

- mat:

  Numeric matrix, cells x features.

- n_threads:

  Number of threads. Default `1L`.

- transform:

  this run's transform; where it differs from the one the model stored,
  each feature is carried onto the stored one first.

## Value

a matrix with the columns `umap_1` and `umap_2`, one row per row of
`mat`, or `NULL` when the projection was refused; the reason is logged.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4, n_cells = 500)
features <- c("CD3", "CD4", "CD8", "CD19", "CD14")
m <- as.matrix(x$cells[, features])
old <- x$cells$sample_id != "S04"
u <- run_umap(
    m[old, ],
    n_neighbors = 15,
    n_epochs = 50,
    n_threads = 1,
    ret_model = TRUE
)
file <- tempfile(fileext = ".uwot")
save_umap_model(u$model, file, u$scale_params, features)
#> [12:21:22]   saved UMAP model to file1b1d552e2f73.uwot (+ .meta.rds)
# place the cells of S04 on the map of the other samples
head(project_umap(load_umap_model(file), m[!old, ]))
#> [12:21:22]   NOTE the saved model does not record its transform; the projection is comparable with its training run only if this run's transform (cofactor or logicle widths) is the same
#>           umap_1    umap_2
#> [1,]   0.6552434 -4.203099
#> [2,]   4.2619190  3.801581
#> [3,]   3.2689402  4.032937
#> [4,] -10.5713882  2.246831
#> [5,]   1.5442681 -5.542647
#> [6,]  -0.7157180 -2.653776
```
