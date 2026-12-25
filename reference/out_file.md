# A path in the results folder, in its place in the layout

Used like [`file.path()`](https://rdrr.io/r/base/file.path.html) for
every file a run writes or reads in its results folder. While a run is
going (option `cyraven.output_root` set to its `--outdir`), a path
inside that folder is returned in its place in the layout
([`output_relpath()`](https://bhagesh-h.github.io/cyRAVEN/reference/output_relpath.md))
and its folder is created; any other path, and every path outside a run,
is returned as [`file.path()`](https://rdrr.io/r/base/file.path.html)
builds it.

## Usage

``` r
out_file(...)
```

## Arguments

- ...:

  path components, as for
  [`file.path()`](https://rdrr.io/r/base/file.path.html).

## Value

the paths.
