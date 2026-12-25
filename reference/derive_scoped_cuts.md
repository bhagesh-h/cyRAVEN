# Derive the cuts a specification places within parent populations

For each parent named in the specification's `cut_scope` (see
[`resolve_population_parents()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_population_parents.md)),
the parent is scored in this sample and every marker a child places
within it is cut on the parent's events alone, with the same rule the
CD45+ cuts use (`resolve`). Bounds for `bright` and `intermediate`
requirements are derived within the parent too. Parents are processed
outermost first, so a parent that is itself scoped is scored with its
own scoped cuts.

## Usage

``` r
derive_scoped_cuts(
  tmat,
  thr,
  parent,
  spec,
  hi_thr = NULL,
  resolve = NULL,
  min_events = 200L,
  small_parent = NULL
)
```

## Arguments

- tmat:

  transformed marker matrix.

- thr:

  named CD45+ cuts.

- parent:

  the CD45+ mask.

- spec:

  resolved specification.

- hi_thr:

  CD45+ upper bounds, from
  [`derive_intermediate_bounds()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_intermediate_bounds.md).

- resolve:

  `function(marker, x)` returning a
  [`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)
  result for values `x`. Default:
  [`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)
  with its defaults. A function of three arguments is passed the
  parent's name as the third.

- min_events:

  fewest parent events a cut is derived from. Default 200, the least the
  tail rule accepts.

- small_parent:

  `function(marker, parent, n)` returning a
  [`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)-like
  result to use where the parent holds fewer than `min_events` events,
  or NULL to leave the cut out. Default NULL.

## Value

list keyed by parent population, each
`list(thr, hi, details, n_parent)`, or NULL when the specification
scopes nothing. Attribute `pair_columns`: for each pair channel cut
within a parent, its
[`pair_projection()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_projection.md)
(the projection of every cell in `values`), which the caller writes into
its marker matrix before scoring. Attribute `contour_columns`: for each
contour channel fitted within a parent, its
[`contour_fit()`](https://bhagesh-h.github.io/cyRAVEN/reference/contour_fit.md)
with the contour level of every cell in `values`.

## Details

A parent with fewer than `min_events` events gives no cut: its children
are reported unavailable in that sample rather than cut on a handful of
cells.

## Examples

``` r
set.seed(1)
x <- example_cohort()
# CD38 is cut within the CD8 T cells, not on all CD45+ cells
spec <- resolve_population_parents(c(
    x$spec,
    list(
        "CD38+ CD8 T cells" = list(parent = "CD8 T cells", CD38 = "above")
    )
))
p <- x$pops$S01
cuts <- derive_scoped_cuts(
    p$tmat,
    p$thresholds,
    x$gates$S01$masks$cd45_pos,
    spec,
    min_events = 100
)
cuts[["CD8 T cells"]]$thr
#>     CD38 
#> 1.661197 
```
