# Apply a learned gating strategy to new cells

Runs the polygons in order, each on the cells the previous one kept.
This is what makes a proposal executable: the same function scores the
cells the gate was fitted on, a held-out donor, and next year's cohort.

## Usage

``` r
apply_gate_strategy(X, strategy, depth = NULL)
```

## Arguments

- X:

  marker matrix carrying at least the columns each level names

- strategy:

  the list returned by
  [`explain_cluster()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_cluster.md)

- depth:

  stop after this many levels; NULL uses all of them

## Value

logical vector, TRUE for cells inside every gate

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4, n_cells = 1500)
X <- as.matrix(x$cells[, c("CD3", "CD4", "CD8")])
target <- x$cells$population_label == "CD4 T cells"
strategy <- explain_cluster(X, target)
inside <- apply_gate_strategy(X, strategy)
table(target, inside)
#>        inside
#> target  FALSE TRUE
#>   FALSE  3557    0
#>   TRUE      0 1280
```
