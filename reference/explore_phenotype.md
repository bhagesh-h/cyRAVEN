# Phenotype string for each cluster

`CD19+ HLA-DR+ CD3- CD14-`, from the positivity fractions. A marker is
`+` above `hi` and `-` below `lo`. In between it is left out, because
the cluster is mixed for it.

## Usage

``` r
explore_phenotype(pos, hi = 0.65, lo = 0.2, max_markers = 6L)
```

## Arguments

- pos:

  Matrix from
  [`explore_positivity()`](https://bhagesh-h.github.io/cyRAVEN/reference/explore_positivity.md).

- hi, lo:

  Fractions bounding a positive and a negative call.

- max_markers:

  Most markers to name, highest \|evidence\| first.

## Value

Character vector, one phenotype per cluster.
