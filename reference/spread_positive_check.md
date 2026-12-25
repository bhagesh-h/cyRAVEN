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

## Examples

``` r
set.seed(1)
# B receives spreading from A: its variance grows by 4 per unit of A
a <- ifelse(runif(5000) < 0.5, 50000, 0) + rnorm(5000, sd = 100)
b <- rnorm(5000, sd = sqrt(100^2 + 4 * pmax(a, 0)))
ssm <- data.frame(
    source_marker = "A",
    receiver_marker = "B",
    ss = 2,
    ss_scatter_matched = NA
)
spread_positive_check(cbind(A = a, B = b), c(A = 10000, B = 300), ssm)
#>   population marker required n_positive n_within_spread pct_within_spread
#> 1      CD45+      B       NA        648             637              98.3
#>   main_source
#> 1           A
```
