# Draw a proposed gating strategy, one panel per gate

The target cells are drawn last, on top of the other cells in grey. The
subtitle gives the metrics on held-out cells.

## Usage

``` r
fig_gate_strategy(
  X,
  y,
  strategy,
  outfile,
  label = "cluster",
  colors = fcs_colors(),
  dpi = 300
)
```

## Arguments

- X:

  marker matrix used to derive the strategy

- y:

  0/1 target indicator

- strategy:

  the list returned by
  [`explain_cluster()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_cluster.md)

- outfile:

  path to write to

- label:

  name of the population being explained

- colors:

  Named list of colours; defaults to the package palette. Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

- dpi:

  Raster resolution. Default `300`.

## Value

the assembled plot, invisibly

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4, n_cells = 1500)
X <- as.matrix(x$cells[, c("CD3", "CD4", "CD8")])
target <- x$cells$population_label == "CD4 T cells"
strategy <- explain_cluster(X, target)
out <- tempfile(fileext = ".png")
fig_gate_strategy(X, target, strategy, out, label = "CD4 T cells", dpi = 100)
#> [12:19:33] [fig] wrote /tmp/RtmpBfYHbu/file1b1d1a39d28b.png (1 gate(s))
file.exists(out)
#> [1] TRUE
```
