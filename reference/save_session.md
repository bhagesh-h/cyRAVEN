# Save the complete analysis state to an .RData file

Figures, thresholds and the embedding can then be redone without reading
the FCS files again. The raw expression matrices are left out by default
because they are large; `keep_exprs = TRUE` includes them. Masks,
thresholds, coordinates, tables and gates are always saved.

## Usage

``` r
save_session(path, state, keep_exprs = FALSE)
```

## Arguments

- path:

  File path.

- state:

  The state.

- keep_exprs:

  The keep exprs. Default `FALSE`.

## Value

invisibly, `path`.
