# The cut that decides whether a cell of one population is positive for a marker

A cut over all CD45+ cells lies between the lineages that dominate the
mixture. For HLA-DR, CD38, CD25 or CD69 that is the gap below the bright
monocytes and B cells, so activated T cells of low or intermediate
intensity fall below it. Positivity within a subset is therefore gated
on the events of that subset, as in the openCyto templates (Finak et al.
2014), with the same rule as the CD45+ cuts (`resolve`); see
[`derive_scoped_cuts()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scoped_cuts.md).

## Usage

``` r
within_population_cut(
  x,
  cd45_cut,
  defining = FALSE,
  resolve,
  min_events = 200L,
  cd45_detail = NULL
)
```

## Arguments

- x:

  the population's values for the marker, on the analysis scale.

- cd45_cut:

  the marker's CD45+ cut in this sample.

- defining:

  TRUE when the marker is one of the population's own.

- resolve:

  `function(x)` returning a
  [`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)
  result.

- min_events:

  fewest events a within-population cut is derived from. Default 200, as
  [`derive_scoped_cuts()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scoped_cuts.md).

- cd45_detail:

  the CD45+ cut's
  [`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)
  result, for the source and review flag of a fallback to it.

## Value

list(threshold, scope, source, needs_review).

## Details

The CD45+ cut is kept in three cases:

- no minimum is found in the population and its median lies above the
  CD45+ cut, so it is mostly positive;

- the marker belongs to the definition of the population;

- the population has fewer than `min_events` events.

`scope` says which cut was used.
