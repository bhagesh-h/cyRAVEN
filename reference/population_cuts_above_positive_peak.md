# Populations whose cut lies above a main peak that is probably positive

Names, per sample and population, the cuts without a density minimum
that lie above the marker's main peak while that peak lies more than
`sd_max` SDs above zero signal; see
[`main_peak_above_zero()`](https://bhagesh-h.github.io/cyRAVEN/reference/main_peak_above_zero.md).
The marker's share of positive cells is then probably far too low.

## Usage

``` r
population_cuts_above_positive_peak(
  freq,
  spec,
  thr,
  scoped = NULL,
  sd_max = 3.5
)
```

## Arguments

- freq:

  frequency table with `sample_id` and `population`.

- spec:

  resolved specification (attribute `cut_scope`).

- thr:

  cuts on the CD45+ cells: `sample_id`, `marker`, `source`.

- scoped:

  cuts within parents: `sample_id`, `marker`, `within`, `source`; or
  NULL.

- sd_max:

  limit in SDs. Default 3.5, the distance the tail gate itself takes as
  the edge of a negative population.

## Value

character per row of `freq`, `""` where no cut is named.
