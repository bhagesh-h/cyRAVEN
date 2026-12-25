# Apply a supplied matrix to a mass cytometry file

Channels are matched by isotope, so `Yb176Di` in the matrix finds
`(Yb176)Di` in the file. Metals only the matrix holds carry no antibody
in this panel and are left out.

## Usage

``` r
compensate_mass(x, sp)
```

## Arguments

- x:

  events x channels, ion counts.

- sp:

  matrix from
  [`read_spillover_file()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_spillover_file.md).

## Value

list(exprs, matrix), or NULL when fewer than two channels match.
