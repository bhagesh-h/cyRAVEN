# Where each population's uncertainty comes from

The contribution of each term, as the median across samples in
percentage points. The terms are the markers in the definition of the
population and the CD45 parent gate, which sets the denominator of every
population.

## Usage

``` r
fig_uncertainty_budget(budget, outfile, dpi = 200, colors = fcs_colors())
```

## Arguments

- budget:

  the `budget` element of
  [`run_gate_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_gate_uncertainty.md)

- outfile:

  Path to write the figure to.

- dpi:

  Resolution in dots per inch. Default `200`.

- colors:

  Named list of colours; defaults to the package palette. Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Details

The figure shows which gate to check. If one marker dominates, look at
its threshold in gating_qc.png. If the parent term dominates in most
populations, check the CD45 gate.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 2, n_cells = 1000)
u <- run_gate_uncertainty(
    x$pops,
    x$gates,
    x$verdicts,
    x$panel_of,
    x$spec,
    B = 10
)
out <- tempfile(fileext = ".png")
fig_uncertainty_budget(u$budget, out, dpi = 100)
#> [12:20:20] [fig] wrote /tmp/RtmpBfYHbu/file1b1d727b5f74.png
file.exists(out)
#> [1] TRUE
```
