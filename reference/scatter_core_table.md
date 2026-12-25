# Scatter-core areas for every file, with a bead-like flag

Scatter-core areas for every file, with a bead-like flag

## Usage

``` r
scatter_core_table(reads, controls = character(0), fold = 10)
```

## Arguments

- reads:

  named list of
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)
  results.

- controls:

  declared control sample ids.

- fold:

  how many times tighter than the samples' median core a file must be to
  be called bead-like. Default 10.

## Value

data.frame(sample_id, log10_core_area, is_control, bead_like).
