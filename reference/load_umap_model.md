# Load a saved UMAP model

Load a saved UMAP model

## Usage

``` r
load_umap_model(path)
```

## Arguments

- path:

  File path.

## Value

a list with `model` (the uwot model), `scale_params`, `features`, `meta`
and `transform`, or `NULL` when the model or the `.meta.rds` file beside
it cannot be read.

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
#> [12:21:00]   saved UMAP model to file1b1d53f84720.uwot (+ .meta.rds)
load_umap_model(file)$features
#> [1] "CD3"  "CD4"  "CD8"  "CD19" "CD14"
```
