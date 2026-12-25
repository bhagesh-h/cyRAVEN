# Propose gating strategies for clusters the spec does not describe

[`cluster_gate_agreement()`](https://bhagesh-h.github.io/cyRAVEN/reference/cluster_gate_agreement.md)
finds clusters whose cells have no population label, or whose main label
covers only part of them. This runs
[`explain_cluster()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_cluster.md)
on the largest of them, at most `max_clusters`, and logs how many were
left out.

## Usage

``` r
explain_unmatched_clusters(
  cells,
  cluster,
  features,
  agreement,
  max_clusters = 4L,
  min_cells = 200L,
  purity_max = 80,
  ...
)
```

## Arguments

- cells:

  embedding cell table carrying the marker columns

- cluster:

  integer vector from
  [`run_unsupervised_clusters()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_unsupervised_clusters.md)

- features:

  marker columns to gate on

- agreement:

  the list returned by
  [`cluster_gate_agreement()`](https://bhagesh-h.github.io/cyRAVEN/reference/cluster_gate_agreement.md)

- max_clusters:

  ceiling on how many strategies to derive

- min_cells:

  smallest cluster worth explaining

- purity_max:

  only explain clusters no cleaner than this (percent)

- ...:

  passed to
  [`explain_cluster()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_cluster.md)

## Value

list(summary, polygons, strategies), or NULL

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4, n_cells = 1500)
features <- c("CD3", "CD4", "CD8", "CD19", "CD14")
cluster <- kmeans(x$cells[, features], 4)$cluster
a <- cluster_gate_agreement(x$cells, cluster)
e <- explain_unmatched_clusters(
    x$cells,
    cluster,
    features,
    a,
    max_clusters = 1,
    purity_max = 100
)
#> [12:18:42]   gate proposals: 4 cluster(s) qualify; deriving strategies for the 1 largest and skipping 3 smaller one(s)
#> [12:18:47]   gate proposals: cluster 3 -> CD14/CD3  (held-out F1 1.000 at depth 1)
e$summary
#>   depth marker_x marker_y lambda holdout_precision holdout_recall holdout_f1
#> 1     1     CD14      CD3      0                 1              1          1
#>   insample_f1 hull_holdout_f1 cumulative_precision cumulative_recall
#> 1           1          0.9774                    1                 1
#>   cumulative_f1 cells_in_gate targets_in_gate cluster dominant_gate_label
#> 1             1          1357            1357       3           Monocytes
#>   cluster_purity_pct
#> 1                100
```
