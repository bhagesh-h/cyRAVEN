# Defining cuts with no density minimum on a channel that receives spreading

A tail gate lies at a fixed distance above the negative mode. Spillover
spreading from another channel widens the negative population, more so
with increasing intensity in the source channel (Nguyen et al. 2013,
https://doi.org/10.1002/cyto.a.22251), and some negative cells then lie
above the cut. For an `above` condition on such a cut, read the
frequency as an upper bound. In one open data set the plasmacytoid
dendritic cells came out at 2.4% of events, where 0.1 to 0.5% of PBMC is
usual, because CD123 received spreading from HLA-DR and CD4.

## Usage

``` r
population_cuts_on_spread_receivers(freq, spec, receivers)
```

## Arguments

- freq:

  frequency table with `panel`, `population` and the column
  `cuts_without_minimum` from
  [`population_cuts_without_minimum()`](https://bhagesh-h.github.io/cyRAVEN/reference/population_cuts_without_minimum.md).

- spec:

  resolved specification.

- receivers:

  `spreading_receivers.csv`: `panel`, `receiver`,
  `n_substantial_sources`, `worst_source`.

## Value

character per row of `freq`: `"marker (above; from source)"` joined with
`"; "`, or `""`.
