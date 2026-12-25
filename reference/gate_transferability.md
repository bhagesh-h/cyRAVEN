# Test a learned gate on donors it was not fitted to

Refits the whole strategy with one donor withheld and scores it on that
donor, once per donor. Returns the scores per donor and their spread.
Read the minimum: a gate transfers when its worst donor is acceptable,
and the mean can hide a donor on which it fails.

## Usage

``` r
gate_transferability(
  X,
  y,
  donor,
  min_donors = 3L,
  max_donors = 8L,
  max_cells = 20000L,
  seed = 42L,
  ...
)
```

## Arguments

- X:

  marker matrix

- y:

  0/1 target indicator

- donor:

  grouping vector, one entry per row of `X`

- min_donors:

  refuse below this many donors, where the statistic would be an
  anecdote

- max_donors:

  ceiling on folds

- max_cells:

  ceiling on training rows per fold

- seed:

  seed for the local RNG stream

- ...:

  passed to
  [`explain_cluster()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_cluster.md)

## Value

list(per_donor = data.frame, summary = data.frame), or NULL

## Details

Every fold refits the whole strategy, so the time grows with the number
of donors and labels. `max_donors` limits the number of folds; the
donors are drawn at random with the seed and not by size, which would
favour the result. `max_cells` limits the training rows of each fold,
stratified by label. The withheld donor is always scored in full. Both
limits are logged when they apply.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4, n_cells = 1500)
X <- as.matrix(x$cells[, c("CD3", "CD4", "CD8")])
g <- gate_transferability(
    X,
    x$cells$population_label == "CD4 T cells",
    donor = x$cells$patient_id,
    max_donors = 3
)
#> [12:20:36]   transferability: 4 donors, scoring 3 drawn at random (--transfer-max-donors); the summary describes those 3, not the cohort
g$summary
#>     n_donors_in_cohort n_donors n_scored f1_min f1_median f1_max f1_iqr seconds
#> 75%                  4        3        3      1         1      1      0       7
```
