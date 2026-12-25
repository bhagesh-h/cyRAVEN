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

## Examples

``` r
set.seed(1)
x <- example_cohort()
dates <- setNames(
    as.Date("2024-01-01") + 7 * seq_along(x$group_of),
    names(x$group_of)
)
d <- drift_over_time(dates, thr = x$thresholds, n_boot = 99)
d$table
#>   feature_type population marker          units n_samples n_dates first_date
#> 1          cut       <NA>    CD4 analysis scale         8       8 2024-01-08
#> 2          cut       <NA>   CD19 analysis scale         8       8 2024-01-08
#> 3          cut       <NA>    CD8 analysis scale         8       8 2024-01-08
#> 4          cut       <NA>    CD3 analysis scale         8       8 2024-01-08
#> 5          cut       <NA>   CD38 analysis scale         8       8 2024-01-08
#> 6          cut       <NA>   CD14 analysis scale         8       8 2024-01-08
#>    last_date span_days spearman_rho slope_per_30d slope_ci_low slope_ci_high
#> 1 2024-02-26        49        0.143      0.125800     -0.09291        0.3307
#> 2 2024-02-26        49        0.429      0.121100     -0.35890        0.3317
#> 3 2024-02-26        49        0.429      0.071960     -0.18620        0.3878
#> 4 2024-02-26        49        0.119      0.037220     -0.34610        0.3640
#> 5 2024-02-26        49        0.119      0.014160     -0.20300        0.1385
#> 6 2024-02-26        49        0.119      0.008099     -0.73160        0.2405
#>   interval_excludes_zero     sd change_over_span_sd
#> 1                  FALSE 0.1242                1.65
#> 2                  FALSE 0.1563                1.27
#> 3                  FALSE 0.1237                0.95
#> 4                  FALSE 0.1571                0.39
#> 5                  FALSE 0.1088                0.21
#> 6                  FALSE 0.1983                0.07
```
