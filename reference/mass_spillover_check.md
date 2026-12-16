# Positive cells that metal spillover could explain

Positive cells that metal spillover could explain

## Usage

``` r
mass_spillover_check(
  counts,
  cuts,
  marker_of,
  parent = NULL,
  masks = list(),
  spec = NULL,
  corrected = NULL,
  min_positive = 50L
)
```

## Arguments

- counts:

  events x channels, ion counts as measured, columns named by isotope.
  Every metal channel belongs in it, with a marker or without.

- cuts:

  named cuts in counts, by isotope.

- marker_of:

  named character: the marker each isotope carries.

- parent:

  logical, the cells to look at.

- masks:

  named list of population masks.

- spec:

  the specification, to mark the positive requirements.

- corrected:

  the same cells after correction with a measured matrix, or NULL. With
  it the cells that fell below the cut are counted and no bound is
  needed.

- min_positive:

  positive cells below which a row is not written.

## Value

list(pairs, positive) or NULL. `pairs`: `source`, `receiver`, `route`,
`route_max`, `slope`, `bound`. `positive`: `population`, `marker`,
`required`, `n_positive`, `n_explained`, `pct_explained`, `main_source`,
`basis`.
