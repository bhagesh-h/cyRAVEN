# The cut that decides whether a cell of one population is positive for a marker

WHY NOT THE CD45+ CUT. A marker's cut over all CD45+ cells sits wherever
the lineages that dominate that mixture put a valley. For HLA-DR, CD38,
CD25 or CD69 that is the gap between the bright monocytes and B cells
and everything else, not the edge of the T cells' own negative
population, so activated (dim to intermediate) T cells fall below it,
and the share depends on each sample's monocyte and B-cell content.
Positivity within a subset is gated on that subset's own events
(openCyto gating templates; Finak et al. 2014). This applies the rule
the CD45+ cuts use (`resolve`) to the population's events, as
[`derive_scoped_cuts()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scoped_cuts.md)
does for `parent:` definitions.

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

A population that is mostly positive has no negative cells to cut from.
When no minimum is found in it and its median lies above the CD45+ cut,
it keeps the CD45+ cut as well.

A population's own defining markers keep the CD45+ cut: a cut derived on
events already selected by that marker describes nothing. So does a
population with fewer than `min_events` events. `scope` says which
applied.
