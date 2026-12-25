# Number of samples in which each population can be measured

One bar per population, divided into samples with enough events to
quantify it, enough to detect it, or neither.

## Usage

``` r
fig_detection_limits(ufreq, outfile, dpi = 200, colors = fcs_colors())
```

## Arguments

- ufreq:

  the `frequencies` element of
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

A population below the limit of quantification in most samples cannot be
measured in this cohort. Other gates do not help; more acquired events
or a higher `--max-events-per-file` do. Where only part of the samples
are above the limit, a group difference may depend on which samples
these are.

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
fig_detection_limits(u$frequencies, out, dpi = 100)
#> [12:19:20] [fig] wrote /tmp/RtmpBfYHbu/file1b1d7dfc89ad.png
file.exists(out)
#> [1] TRUE
```
