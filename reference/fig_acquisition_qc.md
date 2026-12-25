# Event rate across the acquisition, with the flagged intervals marked

One panel per sample. The line is the number of events in each time
interval. The marked points are intervals whose rate or whose channel
signal differs from the rest of the file.

## Usage

``` r
fig_acquisition_qc(
  bins,
  outfile,
  summary = NULL,
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- bins:

  the `bins` element of
  [`run_acquisition_qc()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_acquisition_qc.md)

- outfile:

  Path to write the figure to.

- summary:

  the `summary` element, used for the subtitle

- dpi:

  Resolution in dots per inch. Default `200`.

- colors:

  Named list of colours; defaults to the package palette. Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Details

A stable acquisition gives a roughly flat line. A trough is often a
partial clog, a spike a bubble, and a step a change of settings during
the tube. Only the rate is drawn, because it has the same axis in every
panel. The channel behind each flag is named in `acquisition_qc.csv`.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 2, n_cells = 4000)
# make CD3 brighter for a tenth of the measurement of S02
x$pops$S02$tmat[1601:2000, "CD3"] <- x$pops$S02$tmat[1601:2000, "CD3"] + 1
qc <- run_acquisition_qc(x$reads, x$pops, n_bins = 20)
out <- tempfile(fileext = ".png")
fig_acquisition_qc(qc$bins, out, summary = qc$summary, dpi = 100)
#> [12:18:57] [fig] wrote /tmp/RtmpBfYHbu/file1b1d2b3c8634.png
file.exists(out)
#> [1] TRUE
```
