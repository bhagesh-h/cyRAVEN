# Learn a hierarchical gating strategy for one labelled population

Picks the two most discriminating markers among the remaining cells,
fits a convex gate in their plane, keeps the cells inside, and repeats.
The result has the form of a manual gating strategy and can be drawn by
hand.

## Usage

``` r
explain_cluster(X, y, max_depth = 4L, min_gain = 0.02, markers = NULL, ...)
```

## Arguments

- X:

  n x m matrix of marker values (arcsinh scale)

- y:

  0/1 or logical target indicator

- max_depth:

  maximum gates in the strategy

- min_gain:

  minimum held-out F1 improvement to justify another level

- markers:

  optional restriction of the marker set

- ...:

  passed to
  [`learn_convex_gate()`](https://bhagesh-h.github.io/cyRAVEN/reference/learn_convex_gate.md)

## Value

list(levels = list of gates, summary = data.frame, best_depth), or NULL

## Details

Each level can only lower recall, so the strategy stops when F1 improves
by less than `min_gain`. It also stops when a level cannot be fitted,
and returns the levels before it.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4, n_cells = 1500)
X <- as.matrix(x$cells[, c("CD3", "CD4", "CD8", "CD19")])
strategy <- explain_cluster(X, x$cells$population_label == "CD4 T cells")
strategy$summary
#>   depth marker_x marker_y lambda holdout_precision holdout_recall holdout_f1
#> 1     1      CD4      CD3      0                 1              1          1
#>   insample_f1 hull_holdout_f1 cumulative_precision cumulative_recall
#> 1           1          0.9895                    1                 1
#>   cumulative_f1 cells_in_gate targets_in_gate
#> 1             1          1280            1280
```
