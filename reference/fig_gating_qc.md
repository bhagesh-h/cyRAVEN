# Per-gate QC figure: every applied gate shown per sample with its threshold

Draws every cut on the distribution it was derived from, so that the
gating can be checked without running anything again.

## Usage

``` r
fig_gating_qc(
  recon,
  outfile,
  dpi = 200,
  colors = fcs_colors(),
  x_label = "transformed intensity",
  per_sample = TRUE
)
```

## Arguments

- recon:

  The recon.

- outfile:

  Path to write the figure to.

- dpi:

  Resolution in dots per inch. May be reduced automatically to respect
  the raster ceiling; see
  [`safe_ggsave()`](https://bhagesh-h.github.io/cyRAVEN/reference/safe_ggsave.md).
  Default `200`.

- colors:

  Named list of colours; defaults to the package palette. See
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).
  Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

- x_label:

  Axis label naming the scale the cuts are on, e.g. the run's
  `transform$label`. Default `"transformed intensity"`.

- per_sample:

  Also write one page per sample into a folder named after `outfile`
  (`gating_qc/` for `gating_qc.png`). Default `TRUE`.

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Details

The density curves are computed here from every cell with
stats::density() (512 points, bandwidth `bw.nrd0`, as geom_density()
uses), and only the curves are passed to ggplot. Passing the cells
instead needs about ten million rows for 25 samples and 13 markers and
exhausts the memory. Drawing a subsample of 5,000 cells changes the
height of the curve by up to 21% of its peak and usually hides a
population of 2%. No random numbers are used.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4)
out <- tempfile(fileext = ".png")
fig_gating_qc(x$recon, out, dpi = 100)
#> [12:19:34] [fig] wrote /tmp/RtmpBfYHbu/file1b1d30787f9f.png
#> [12:19:36] [fig] wrote 4 per-sample page(s) in file1b1d30787f9f/
file.exists(out)
#> [1] TRUE
```
