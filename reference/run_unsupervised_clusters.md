# Unsupervised clustering of the embedded cells

Clusters the marker matrix and not the UMAP coordinates, as FlowSOM and
Phenograph do. UMAP does not preserve distances or density, and part of
the gaps between its islands comes from `min_dist`.

## Usage

``` r
run_unsupervised_clusters(
  cells,
  markers,
  n_clusters = 12L,
  grid = 10L,
  epochs = 10L,
  scale_method = "range",
  seed = 42L,
  max_cells = 200000L
)
```

## Arguments

- cells:

  embedding cell table

- markers:

  marker columns to cluster on (normally the UMAP feature set)

- n_clusters:

  number of metaclusters

- grid:

  SOM grid side length; grid^2 nodes

- epochs:

  Number of SOM training epochs. Default `10L`.

- scale_method:

  matched to run_umap()'s default so clusters and the embedding see the
  same geometry

- seed:

  Random seed. The RNG stream is restored afterwards, so this cannot
  perturb later sampling. Default `42L`.

- max_cells:

  Ceiling on the number of cells used. Default `200000L`.

## Value

list(cluster = integer per cell, method, codes, node)

## Examples

``` r
set.seed(1)
x <- example_cohort()
if (requireNamespace("FlowSOM", quietly = TRUE)) {
    cl <- run_unsupervised_clusters(
        x$cells,
        c("CD3", "CD4", "CD8", "CD19", "CD14"),
        n_clusters = 6,
        grid = 5
    )
    table(x$cells$population_label, cl$cluster)
}
#> [12:22:09]   unsupervised clustering: FlowSOM 2.22.0 (SOM 5x5 + consensus metaclustering) -> 6 clusters over 12919 cells
#>              
#>                  1    2    3    4    5    6
#>   B cells        0    0    0 1859    0    0
#>   CD4 T cells 3547    0    0    0    0    0
#>   CD8 T cells    0    0 2708    0    0    0
#>   Monocytes      0 3368    0    0    0    0
#>   Other CD45+    0    0    0    0 1427   10
```
