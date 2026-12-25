# What ordinary least-squares unmixing left unexplained

What ordinary least-squares unmixing left unexplained

## Usage

``` r
unmixing_residual(raw, unmixed, top = NULL, max_events = 50000L, tol = 0.001)
```

## Arguments

- raw:

  events x detectors, raw values

- unmixed:

  events x unmixed channels, the same events in the same order. Every
  unmixed channel belongs in it, extracted autofluorescence included

- top:

  optional top of range per detector. Events at it in any detector are
  left out, because a clipped value is not a sum of spectra

- max_events:

  events used, evenly spaced

- tol:

  largest relative error at which `raw %*% U` counts as returning the
  unmixed values

## Value

list with `status`, and where the unmixing was one linear map `spectra`
(channels x detectors), `rmse` (per event), `summary` (one row) and
`dyes` (one row per unmixed channel) with `residual_spectra`

## Details

`dyes$residual_share` is the size of a dye's leftover spectrum against
its reference spectrum. `readable` is FALSE where it says nothing: the
dye's 99th percentile is below 100 times the median RMSE, or the share
is within three standard errors of zero. The 100 is a convention, set on
two public Aurora sets in which dyes absent from the cells stayed below
it.

## References

Kmet R, Novo D (2026), https://doi.org/10.1002/cytoa.70005, the recovery
of the matrix from the two files.

## Examples

``` r
set.seed(1)
# three dyes on twelve detectors; the reference of dye 2 is slightly wrong
spectrum <- function(peak) exp(-(1:12 - peak)^2 / 4)
used <- rbind(spectrum(3), spectrum(6), spectrum(10))
true <- rbind(spectrum(3), spectrum(6.5), spectrum(10))
amount <- matrix(rexp(12000, 1 / 20000) * rbinom(12000, 1, 0.4), ncol = 3)
raw <- amount %*% true + rnorm(4000 * 12, sd = 60)
colnames(raw) <- paste0("CH", 1:12, "-A")
unmixed <- raw %*% t(used) %*% solve(used %*% t(used))
colnames(unmixed) <- c("dye1-A", "dye2-A", "dye3-A")
r <- unmixing_residual(raw, unmixed)
r$status
#> [1] "computed"
r$dyes
#>   channel peak_detector p99_signal signal_to_rmse residual_share
#> 1  dye1-A         CH3-A      76090           1262         0.0002
#> 2  dye2-A         CH6-A      71580           1188         0.2091
#> 3  dye3-A        CH10-A      66680           1106         0.0001
#>   residual_share_se worst_detector worst_pct_of_peak readable
#> 1             1e-04          CH8-A              0.01    FALSE
#> 2             2e-04          CH8-A             17.58     TRUE
#> 3             1e-04          CH9-A             -0.01    FALSE
```
