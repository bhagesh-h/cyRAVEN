# Uncertainty terms for the scatter, singlet and viability gates

Each pre-gate's cut is re-derived on bootstrap replicates of the events
it was derived from, by the rule that placed it:

## Usage

``` r
pregate_terms(
  g,
  B = 100L,
  seed_for,
  max_events = 20000L,
  grid = valley_setting_grid()
)
```

## Arguments

- g:

  one sample's gate object from
  [`apply_gate_hierarchy()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_gate_hierarchy.md).

- B, max_events, grid:

  as
  [`threshold_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/threshold_uncertainty.md).

- seed_for:

  `function(key)` giving the seed for one gate.

## Value

list(terms, rows): the terms for
[`population_frequency_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/population_frequency_uncertainty.md),
and rows for `threshold_uncertainty.csv`.

## Details

- scatter: the lowest qualifying valley of log10 FSC-A, with the
  settings
  [`derive_scatter_gate()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scatter_gate.md)
  uses (cube-root rescaling above `max_events`);

- singlets: the median minus 3 MADs of FSC-H/FSC-A on the scatter-gated
  events (square-root rescaling);

- viability:
  [`threshold_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/threshold_uncertainty.md)
  on the dye values of the singlets, under the floor the live cut was
  placed with.

For each, `parent_at(delta)` rebuilds the CD45+ parent with that cut
moved by `delta` and every other gate where it was. Gates that were
skipped carry no term; a gate whose cut could not be resampled carries
`u = NA`.
