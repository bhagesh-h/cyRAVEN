# Batch-mixing diagnostic with a permutation null and a confounding check

Batch-mixing diagnostic with a permutation null and a confounding check

## Usage

``` r
batch_mixing_report(
  cells,
  batch_col,
  group_col = "cohort",
  k = 30L,
  max_cells = 4000L,
  n_perm = 20L,
  seed = 42L
)
```

## Arguments

- cells:

  embedding cell table with umap_1/umap_2

- batch_col:

  column naming the batch (acquisition date, run, operator)

- group_col:

  one or more columns to test batch against; one row of the confounding
  table per column. On a repeated-measures design pass the study group
  and the timepoint.

- k:

  neighbourhood size

- max_cells:

  subsample ceiling; LISI is a local statistic and converges quickly, so
  a few thousand cells is ample and keeps this from dominating the
  runtime of the whole pipeline

- n_perm:

  permutations for the null

- seed:

  Random seed. The RNG stream is restored afterwards, so this cannot
  perturb later sampling. Default `42L`.

## Value

list(summary = data.frame, per_cell = numeric, confounding = data.frame)

## Examples

``` r
set.seed(1)
x <- example_cohort()
r <- batch_mixing_report(
    x$cells,
    batch_col = "day",
    max_cells = 1000,
    n_perm = 5
)
r$summary
#>   batch_column n_cells_scored  k n_batches ilisi_observed_median
#> 1          day           1000 30         2                 1.965
#>   ilisi_null_median ilisi_max_possible mixing_fraction n_permutations
#> 1             1.965                  2               1              5
#>   p_empirical                                        verdict
#> 1           1 no detectable batch structure in the embedding
r$confounding
#>   batch_column group_column n_batches n_groups cramers_v
#> 1          day       cohort         2        2     0.038
#>                                       verdict
#> 1 low - batch and group are largely separable
```
