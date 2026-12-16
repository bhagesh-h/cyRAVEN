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

Kmet P, Novo D (2026), the recovery of the matrix from the two files.
