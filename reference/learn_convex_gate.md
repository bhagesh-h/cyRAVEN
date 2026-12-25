# Learn a convex two-marker gate for a labelled set of cells

Fits an intersection of half-planes that separates the `y == 1` cells
from the rest in the plane of two markers, and reports how well it does
on held-out cells.

## Usage

``` r
learn_convex_gate(
  X,
  y,
  n_planes = 8L,
  s_schedule = 800,
  lambda_grid = c(0, 0.5, 1, 2, 4, 8),
  holdout = 0.3,
  n_target_total = NULL,
  max_cells = 20000L,
  seed = 42L
)
```

## Arguments

- X:

  n x 2 numeric matrix of marker values (arcsinh scale)

- y:

  0/1 or logical target indicator, length n

- n_planes:

  total half-planes; 4 are PC-aligned and fixed, the rest free

- s_schedule:

  sigmoid steepness. Supplying several increasing values anneals: each
  fit warm-starts the next. The default is a single value, because
  annealing measured no reliable improvement (+0.002 to +0.007 F1 on the
  cases tried, inside the seed-to-seed spread) for roughly twice the
  runtime. It is left available for a dataset where the fit does get
  stuck

- lambda_grid:

  tightness values to search

- holdout:

  fraction of cells reserved for evaluation, stratified by label; half
  of them choose the penalty and the other half give the reported
  held-out metrics

- n_target_total:

  recall denominator; defaults to the targets supplied

- max_cells:

  subsample ceiling for the fit

- seed:

  RNG seed; the stream is restored on exit

## Value

list with `polygon`, `hull`, `metrics`, `metrics_hull`,
`metrics_insample`, `lambda`, `W`, `b`, `markers`, or NULL if no gate
could be fitted

## Details

The tightness `lambda` is chosen by the function: it fits at each value
of `lambda_grid`, scores every fit on held-out cells, keeps the best and
refines once around it.

Two polygons are returned. `polygon` is the fitted intersection. `hull`
is the convex hull of the target cells inside it: tighter and usually
more precise, but it follows the training cells more closely. Both have
their own held-out metrics.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4, n_cells = 1500)
X <- as.matrix(x$cells[, c("CD3", "CD4")])
gate <- learn_convex_gate(X, x$cells$population_label == "CD4 T cells")
gate$polygon
#>            CD3      CD4
#>  [1,] 3.201179 3.497967
#>  [2,] 4.316615 2.392522
#>  [3,] 5.668447 3.198225
#>  [4,] 5.996453 3.523292
#>  [5,] 5.996453 5.601283
#>  [6,] 5.970899 5.643393
#>  [7,] 5.550080 6.060442
#>  [8,] 3.700451 6.060442
#>  [9,] 3.503631 5.943136
#> [10,] 2.388195 4.837691
gate$metrics
#> precision    recall        f1        tp        fp n_in_gate 
#>         1         1         1       192         0       192 
```
