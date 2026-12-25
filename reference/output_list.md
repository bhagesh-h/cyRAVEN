# List a results folder as if it were flat

Same arguments as
[`list.files()`](https://rdrr.io/r/base/list.files.html) for the parts
used here, on the flat paths, so a caller asking for
`list.files(outdir, "^umap_.*[.]png$")` or for the files of `gating_qc/`
gets the same answer before and after
[`organise_outputs()`](https://bhagesh-h.github.io/cyRAVEN/reference/organise_outputs.md).

## Usage

``` r
output_list(outdir, pattern = NULL, dir = NULL, recursive = FALSE)
```

## Arguments

- outdir:

  the results folder.

- pattern:

  regex on the base name, or NULL.

- dir:

  a flat subfolder (`"gating_qc"`, `"by_timepoint/d0"`), or NULL for the
  top.

- recursive:

  include files in deeper flat folders.

## Value

flat relative paths below `dir`, sorted.
