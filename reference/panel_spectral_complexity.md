# Expected spreading from the panel's reference spectra

Maps each marker's channel to a fluorochrome, takes that fluorochrome's
reference spectrum for the files' cytometer, and computes the
similarity, hotspot and complexity index AutoSpectral computes.

## Usage

``` r
panel_spectral_complexity(channels, markers, descs = NULL, ref)
```

## Arguments

- channels:

  `$PnN` of the marker channels

- markers:

  marker names, same length

- descs:

  `$PnS` of the same channels, or NULL

- ref:

  output of
  [`read_reference_spectra()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_reference_spectra.md)

## Value

list(pairs, unmatched, condition_number, instrument, n_matched), or
list(reason) when fewer than two fluorochromes match
