# Cells and singlets of a mass cytometry file

Cells and singlets of a mass cytometry file

## Usage

``` r
mass_event_gates(rd, k = 3)
```

## Arguments

- rd:

  a list from
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)
  with `platform = "mass"`.

- k:

  how many spreads from the singlets' median the event length and the
  Gaussian parameters may lie. The spread is taken on each side
  separately, because all of them are skewed.

## Value

list(scatter, singlet) in the form
[`derive_scatter_gate()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scatter_gate.md)
and
[`derive_singlet_band()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_singlet_band.md)
return, so every later step reads them alike. The two plotted axes are
DNA (arcsinh) and log10 event length. `limits` in each is the table of
cuts in ion counts: `channel`, `lo`, `hi`.
