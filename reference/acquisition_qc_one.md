# Acquisition-time QC for one sample

Runs before gating, so it judges the marker channels as stored,
compensated and linear, rather than on the fitted analysis transform,
which does not exist yet. The test uses ranks, so a monotone transform
would not change it.

## Usage

``` r
acquisition_qc_one(rd, tmat = NULL, n_bins = 40L, mad_k = 5)
```

## Arguments

- rd:

  a list from
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)

- tmat:

  transformed marker matrix for the same events. When NULL, the marker
  columns as stored are used.

- n_bins, mad_k:

  passed to
  [`detect_time_anomalies()`](https://bhagesh-h.github.io/cyRAVEN/reference/detect_time_anomalies.md)

## Value

list(summary = one-row data.frame, bins, flagged)
