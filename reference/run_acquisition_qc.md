# Run acquisition-time QC across a cohort

Run acquisition-time QC across a cohort

## Usage

``` r
run_acquisition_qc(reads, pops = NULL, n_bins = 40L, mad_k = 5)
```

## Arguments

- reads:

  named list of
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)
  results

- pops:

  per-sample scoring results, used for the transformed matrix

- n_bins, mad_k:

  detector settings

## Value

list(summary, bins, flagged) where `flagged` is a named list of
per-event logical vectors

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 2, n_cells = 4000)
# make CD3 brighter for a tenth of the measurement of S02
x$pops$S02$tmat[1601:2000, "CD3"] <- x$pops$S02$tmat[1601:2000, "CD3"] + 1
qc <- run_acquisition_qc(x$reads, x$pops, n_bins = 20)
qc$summary
#>   sample_id n_events n_bins n_bins_flagged pct_events_flagged worst_channel
#> 1       S01     4000     20              0              0.000          <NA>
#> 2       S02     4000     20              2              9.825           CD3
#>   max_rate_z max_channel_z  verdict
#> 1       1.39          3.34   stable
#> 2       2.66          7.50 unstable
```
