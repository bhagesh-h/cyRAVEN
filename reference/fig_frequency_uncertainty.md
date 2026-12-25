# Population frequencies with the uncertainty of the gate that produced them

One row per population and one point per sample. The bar is plus and
minus the standard uncertainty of the frequency that comes from the
position of the thresholds.

## Usage

``` r
fig_frequency_uncertainty(
  ufreq,
  outfile,
  group_of = NULL,
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- ufreq:

  the `frequencies` element of
  [`run_gate_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_gate_uncertainty.md)

- outfile:

  Path to write the figure to.

- group_of:

  Named character vector mapping sample_id to group label.

- dpi:

  Resolution in dots per inch. Default `200`.

- colors:

  Named list of colours; defaults to the package palette. Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Details

Compare the spread between samples with the length of the bars. Where
the bars are as wide as the spread, the variation may come from the
gate, and a group difference in that population should not be
interpreted, whatever its p-value.

Controls and samples that failed QC are left out, because their
percentages refer to a different parent.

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
fig_frequency_uncertainty(
    u$frequencies,
    out,
    group_of = x$group_of,
    dpi = 100
)
#> [12:19:26] [fig] wrote /tmp/RtmpBfYHbu/file1b1d230c8136.png
file.exists(out)
#> [1] TRUE
```
