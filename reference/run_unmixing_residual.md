# Unmixing residuals of every sample with a raw file

Unmixing residuals of every sample with a raw file

## Usage

``` r
run_unmixing_residual(paths, raw_dir, max_events = 50000L)
```

## Arguments

- paths:

  named unmixed files, by sample id

- raw_dir:

  directory of the raw files, searched with its subdirectories

- max_events:

  see
  [`unmixing_residual()`](https://bhagesh-h.github.io/cyRAVEN/reference/unmixing_residual.md)

## Value

list(samples, dyes, residual_spectra). `samples` has one row per file
with the raw file found, the status and `matrix_id`, equal where the
recovered spectra agree within 1% of the peak in every detector
