# Join the screens of several samples

Join the screens of several samples

## Usage

``` r
mass_spillover_tables(screens)
```

## Arguments

- screens:

  named list of
  [`mass_spillover_check()`](https://bhagesh-h.github.io/cyRAVEN/reference/mass_spillover_check.md)
  results, NULLs allowed.

## Value

list(pairs, positive): per pair the medians over the samples in which it
was read, and the per-sample counts with `sample_id`; or NULL.
