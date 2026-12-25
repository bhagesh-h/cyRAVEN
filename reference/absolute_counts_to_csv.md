# Normalize any –absolute-counts input to one CSV file

Spreadsheets with counts have an irregular layout (blank rows, a column
with units). Every input format is therefore converted to one CSV first,
and only that CSV is parsed. It is written to `outdir`, so it can be
opened when a match or a number looks wrong.

## Usage

``` r
absolute_counts_to_csv(path, outdir)
```

## Arguments

- path:

  File path.

- outdir:

  Directory to write outputs to.

## Value

the path of the CSV file written.
