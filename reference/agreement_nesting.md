# Nesting of populations for [`cluster_gate_agreement()`](https://bhagesh-h.github.io/cyRAVEN/reference/cluster_gate_agreement.md)

B is nested in A when B carries every condition of A with the same
value, and more. That covers `parent:` (whose conditions are merged into
the child) and populations written out in full.

## Usage

``` r
agreement_nesting(labs, spec = NULL, cluster_markers = NULL)
```

## Arguments

- labs:

  population labels present among the clustered cells.

- spec:

  resolved specification, or NULL.

- cluster_markers:

  markers the clustering used, or NULL.

## Value

list(desc, sib, untestable), each named by label.
