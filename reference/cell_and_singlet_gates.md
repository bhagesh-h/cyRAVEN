# The cell and singlet gates of a file, for its platform

The one place that chooses between light scatter and the DNA
intercalator.

## Usage

``` r
cell_and_singlet_gates(
  rd,
  k = 3,
  autofix = FALSE,
  lineage_markers = NULL,
  tf = NULL
)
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

- lineage_markers:

  markers for the debris test where the panel has no CD45; see
  [`scatter_debris_test()`](https://bhagesh-h.github.io/cyRAVEN/reference/scatter_debris_test.md).

- tf:

  `function(marker)` returning that marker's values on the analysis
  scale, or NULL for the raw values.

## Value

list(scatter, singlet).
