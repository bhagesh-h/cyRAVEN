# Drift of cuts, frequencies and intensities with acquisition date, in one group

For each feature, over the samples
[`drift_reference_samples()`](https://bhagesh-h.github.io/cyRAVEN/reference/drift_reference_samples.md)
selects: Spearman's rho with date, the Theil-Sen slope per 30 days with
a percentile bootstrap interval, and the change over the whole span
expressed in the feature's SD across those samples. Features are each
marker's cut (`thresholds_used.csv`), each population's abundance, and
each population x marker median intensity on the analysis scale where
the population's median cell count is at least `min_cells`.

## Usage

``` r
drift_over_time(
  dates,
  thr = NULL,
  freq = NULL,
  mfi = NULL,
  group_of = NULL,
  reference = NULL,
  timepoint_of = NULL,
  group_is_timepoint = FALSE,
  min_samples = 5L,
  min_dates = 3L,
  min_cells = 50L,
  n_boot = 999L,
  seed = 42L
)
```

## Arguments

- dates:

  named `Date` vector, sample id to acquisition date

- thr:

  thresholds table (sample_id, marker, threshold), or NULL

- freq:

  population frequency table, or NULL

- mfi:

  population x marker intensity table (`median_asinh`), or NULL

- group_of, reference, timepoint_of, group_is_timepoint:

  see
  [`drift_reference_samples()`](https://bhagesh-h.github.io/cyRAVEN/reference/drift_reference_samples.md)

- min_samples, min_dates:

  the least a feature needs before it is described

- min_cells:

  median population size below which its intensities are left out

- n_boot:

  bootstrap replicates for the slope interval

- seed:

  RNG seed; the global stream is restored on exit

## Value

list(table, samples, outside, rule, date_range); `table` is NULL, and
`reason` says why, when there is too little to describe
