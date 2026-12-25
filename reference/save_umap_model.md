# Save a trained UMAP model plus the scaling needed to reproduce its input

The scaling parameters travel WITH the model. Re-deriving median/MAD
from a new batch would scale it against itself, so the projection would
land in a space subtly different from the one the model was trained in,
a silent error that looks like a batch effect.

## Usage

``` r
save_umap_model(
  model,
  path,
  scale_params,
  features,
  meta = list(),
  transform = NULL
)
```

## Arguments

- model:

  A trained uwot model.

- path:

  File path.

- scale_params:

  Scaling constants that must accompany the model for a projection to
  land in the same space.

- features:

  Character vector of feature names the model was trained on.

- meta:

  Named list of metadata stored alongside the model. Default
  [`list()`](https://rdrr.io/r/base/list.html).

- transform:

  the run's transform from
  [`make_transform()`](https://bhagesh-h.github.io/cyRAVEN/reference/make_transform.md),
  whose method and parameters are stored so a projection can carry a
  later run onto it.

## Value

invisibly, `path`, or `NULL` when `model` is `NULL`.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4, n_cells = 500)
features <- c("CD3", "CD4", "CD8", "CD19", "CD14")
m <- as.matrix(x$cells[, features])
u <- run_umap(
    m,
    n_neighbors = 15,
    n_epochs = 50,
    n_threads = 1,
    ret_model = TRUE
)
file <- tempfile(fileext = ".uwot")
save_umap_model(u$model, file, u$scale_params, features)
#> [12:22:16]   saved UMAP model to file1b1d6f16d969.uwot (+ .meta.rds)
file.exists(file)
#> [1] TRUE
```
