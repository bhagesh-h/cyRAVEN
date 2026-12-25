# Propagate threshold uncertainty into one sample's population frequencies

For every marker in the definition of a population, the frequency is
scored again with the threshold moved up and down by its standard
uncertainty. Half the difference is the contribution of that marker. The
contributions are added in quadrature, as the GUM does for independent
terms.

## Usage

``` r
population_frequency_uncertainty(
  tmat,
  thr,
  parent,
  spec,
  u,
  cd45_x = NULL,
  cd45_live = NULL,
  cd45_threshold = NA_real_,
  cd45_u = NA_real_,
  cd45_or = NULL,
  lod_events = 20L,
  loq_events = 50L,
  scoped = NULL,
  scoped_u = NULL,
  gate_terms = NULL,
  pair_terms = NULL,
  contour_terms = NULL
)
```

## Arguments

- tmat:

  transformed marker matrix for one sample

- thr:

  named threshold vector for that sample

- parent:

  logical parent-gate mask

- spec:

  population specification

- u:

  named vector of standard uncertainties, one per marker

- cd45_x:

  CD45 values for the sample, or NULL when the gate was skipped

- cd45_live:

  logical mask of live cells, the parent of the CD45 gate

- cd45_threshold:

  the CD45 cut

- cd45_u:

  standard uncertainty of the CD45 cut

- cd45_or:

  the granulocyte condition the CD45 gate added in mass data
  (`g$cd45_or`, see
  [`cd45_parent_pass()`](https://bhagesh-h.github.io/cyRAVEN/reference/cd45_parent_pass.md)),
  or NULL

- lod_events:

  events below which a population is not called detected

- loq_events:

  events below which a population is detected but not quantified

- scoped:

  cuts derived within parent populations, from
  [`derive_scoped_cuts()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scoped_cuts.md),
  or NULL.

- scoped_u:

  standard uncertainties of the scoped cuts, a list keyed by parent
  population of named numeric vectors (marker -\> u), or NULL. Each
  finite one adds a term `within <parent>: <marker>` to the populations
  whose definition takes that marker's cut from that parent.

- gate_terms:

  the pre-gates' terms: a list of `list(name, u, parent_at)`,
  `parent_at(delta)` returning the CD45+ parent with that gate's cut
  moved by `delta` and every other gate held where it was. Each adds a
  term named `name` to every population. A term whose `u` is NA is
  counted missing.

- pair_terms:

  the direction terms of `pair:` cuts: a list of
  `list(name, key, tmat_lo, tmat_hi, thr_lo, thr_hi, scoped_lo, scoped_hi)`,
  the line turned by minus and plus the standard uncertainty of its
  direction
  ([`pair_angle_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_angle_uncertainty.md),
  [`pair_rotated()`](https://bhagesh-h.github.io/cyRAVEN/reference/pair_rotated.md)).
  Each adds a term `name` to every population whose definition reads
  `key`. An entry with `missing = TRUE` is counted missing, one with
  `zero = TRUE` is not.

- contour_terms:

  the fit terms of `contour:` conditions: a list of
  `list(name, key, u)`, `u` each population's bootstrap standard
  deviation from refitting the mixture
  ([`contour_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/contour_uncertainty.md)).
  Each adds a term `name` to every population whose definition reads
  `key`; the contour's level itself is declared and adds none. An entry
  with `missing = TRUE` is counted missing.

## Value

list(per_population = data.frame, budget = data.frame)

## Details

The CD45 parent gate is included. Moving its cut changes the denominator
of every population, and it is often the largest term.

Markers whose uncertainty is NA contribute nothing and are counted in
`n_terms_missing`.

`u_pct_points` covers the placement of the gates,
`u_counting_pct_points` the number of events, and `u_total_pct_points`
is their quadrature sum. The two are not fully independent, because
moving a cut also changes the count.

## Examples

``` r
set.seed(1)
x <- example_cohort()
p <- x$pops$S01
u <- setNames(rep(0.6, length(p$thresholds)), names(p$thresholds))
r <- population_frequency_uncertainty(
    p$tmat,
    p$thresholds,
    x$gates$S01$masks$cd45_pos,
    x$spec,
    u
)
r$per_population
#>    population pct_of_cd45_pos u_pct_points n_terms n_terms_missing n_cells
#> 1 CD4 T cells        35.11307       0.4397       3               0     559
#> 2 CD8 T cells        17.39950       0.2827       3               0     277
#> 3     B cells        14.07035       0.5064       2               0     224
#> 4   Monocytes        24.05779       0.7086       2               0     383
#>   n_parent_events u_counting_pct_points u_total_pct_points lod_pct loq_pct
#> 1            1592                1.1960             1.2743  1.2563  3.1407
#> 2            1592                0.9501             0.9913  1.2563  3.1407
#> 3            1592                0.8715             1.0080  1.2563  3.1407
#> 4            1592                1.0711             1.2843  1.2563  3.1407
#>    detection
#> 1 quantified
#> 2 quantified
#> 3 quantified
#> 4 quantified
```
