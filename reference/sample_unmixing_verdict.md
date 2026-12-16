# Name the samples with sample-specific residual spillover

Name the samples with sample-specific residual spillover

## Usage

``` r
sample_unmixing_verdict(
  per_sample,
  min_samples = 5L,
  z = 3.5,
  min_pairs = 3L,
  dates = NULL
)
```

## Arguments

- per_sample:

  the `per_sample` table of
  [`run_residual_spillover_report()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_residual_spillover_report.md)

- min_samples:

  fewest samples of a panel with a measured slope for a pair to be
  compared between samples

- z:

  limit in scaled MAD, for a pair's slope and for a sample's count

- min_pairs:

  fewest sample-specific pairs that name a sample

- dates:

  optional named `Date` vector, sample id to acquisition date

## Value

list(samples, per_sample), or NULL. `samples` has one row per sample;
`per_sample` is the input with `trend_z`, `verdict`, `slope_deviation`
and `sample_specific` added
