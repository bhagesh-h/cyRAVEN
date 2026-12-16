# Positive cells that lie within the spreading they receive

Positive cells that lie within the spreading they receive

## Usage

``` r
spread_positive_check(
  linear,
  cuts,
  ssm,
  parent = NULL,
  masks = list(),
  spec = NULL,
  kappa = 2,
  min_positive = 50L
)
```

## Arguments

- linear:

  events x markers, compensated or unmixed values on the linear scale.
  Every stained marker belongs in it: one without a cut is not counted
  but still spreads into the others

- cuts:

  named cuts on the linear scale

- ssm:

  result of
  [`spillover_spreading_matrix()`](https://bhagesh-h.github.io/cyRAVEN/reference/spillover_spreading_matrix.md)
  with `source_marker` and `receiver_marker`

- parent:

  logical, the cells to count

- masks:

  named list of population masks

- spec:

  the specification, used to mark the positive requirements

- kappa:

  width of the zone above the cut, in standard deviations of the
  received spreading

- min_positive:

  positive cells below which a row is not written

## Value

data.frame, one row per marker and population: `n_positive`,
`n_within_spread`, `pct_within_spread`, `main_source` (the dye adding
most of the variance in those cells), `required` (the population's
definition asks for the marker above its cut); or NULL
