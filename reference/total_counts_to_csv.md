# Normalize any –total-counts input down to one CSV on disk

Works like
[`absolute_counts_to_csv()`](https://bhagesh-h.github.io/cyRAVEN/reference/absolute_counts_to_csv.md):
the input is converted once and the result is written to outdir, where
it can be opened.

## Usage

``` r
total_counts_to_csv(path, outdir)
```

## Arguments

- path:

  File path.

- outdir:

  Directory to write outputs to.

## Value

the path of the CSV file written.
