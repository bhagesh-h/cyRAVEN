# The cell and singlet gates of a file, for its platform

The one place that chooses between light scatter and the DNA
intercalator.

## Usage

``` r
cell_and_singlet_gates(rd, k = 3, autofix = FALSE)
```

## Arguments

- rd:

  a list from
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md).

- k:

  see
  [`derive_singlet_band()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_singlet_band.md)
  and
  [`mass_event_gates()`](https://bhagesh-h.github.io/cyRAVEN/reference/mass_event_gates.md).

- autofix:

  see
  [`derive_scatter_gate()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scatter_gate.md).

## Value

list(scatter, singlet).
