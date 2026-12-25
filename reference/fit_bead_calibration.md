# Fit a channel-units to assigned-units calibration from a bead acquisition

Beads carry no antibody, so the channels of a bead file have detector
names (`FITC-A`) and not marker names (`CD3`). The table of assigned
values may use either. With `channel_names` supplied, a detector name is
looked up there, and the detector of each row is returned in `channel`,
so that the fit is applied to the samples by detector (`$PnN`, Spidlen
et al. 2010).

## Usage

``` r
fit_bead_calibration(
  bead_exprs,
  channel_cols,
  assigned,
  min_r2 = 0.98,
  channel_names = NULL
)
```

## Arguments

- bead_exprs:

  the bead file's expression matrix, linear units

- channel_cols:

  named integer vector, marker or channel name to column

- assigned:

  data.frame with a `marker` column and one column per bead population,
  or a long form carrying `marker`, `peak` and `value`

- min_r2:

  fit quality below which a channel is reported as not calibrated

- channel_names:

  the bead file's `$PnN` values, as read, or NULL.

## Value

a data.frame, one row per channel

## Examples

``` r
set.seed(1)
# five bead populations with known values, on a detector with gain 20
assigned <- c(100, 1000, 5000, 20000, 80000)
beads <- cbind(
    PE = unlist(lapply(assigned * 20, function(m) rnorm(400, m, m * 0.03)))
)
known <- data.frame(
    marker = "CD8",
    p1 = 100,
    p2 = 1000,
    p3 = 5000,
    p4 = 20000,
    p5 = 80000
)
fit_bead_calibration(beads, c(CD8 = 1L), known)
#>   marker channel n_assigned n_peaks      slope intercept r_squared
#> 1    CD8    <NA>          5       5 0.04991015 -34.96195         1
#>   max_residual_pct    verdict
#> 1            34.22 calibrated
```
