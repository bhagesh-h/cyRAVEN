# The flat path a file in the layout was written under

The inverse of
[`output_relpath()`](https://bhagesh-h.github.io/cyRAVEN/reference/output_relpath.md),
so that code listing a results folder can keep asking for `"gating_qc/"`
or a name pattern whatever the layout.

## Usage

``` r
output_flat_relpath(phys)
```

## Arguments

- phys:

  paths relative to the results folder as they are on disk.

## Value

a character vector of relative paths.
