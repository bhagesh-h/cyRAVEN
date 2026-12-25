# What the samples' headers say about their detectors

What the samples' headers say about their detectors

## Usage

``` r
sample_detectors(paths, ignore = NULL)
```

## Arguments

- paths:

  FCS files.

- ignore:

  channels the run ignores.

## Value

list of `detectors` (all fluorescence detectors, `make.names` form),
`labelled` (those carrying a marker name in `$PnS` in any file),
`original` (their `$PnN` as written), `settings`, and
`not_conventional`: a text when the files are spectral, unmixed or
already compensated, else NULL.
