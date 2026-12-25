# QC heatmap for –absolute-counts: one tile per sample x population

The colour is log10(cells/uL), with one row per matched sample and one
column per population. A blank tile means that the source file has no
value there; it does not mean zero.

## Usage

``` r
fig_absolute_counts_qc(
  ac,
  outfile,
  group_of = NULL,
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- ac:

  The ac.

- outfile:

  Path to write the figure to.

- group_of:

  Named character vector mapping sample_id to group label.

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

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`.

## Details

The counts come from outside the pipeline. Check this figure for typing
errors, wrong units and unmatched samples before reading
absolute_counts.png. Controls and samples that failed QC are labelled
and stay in the figure.

## Examples

``` r
set.seed(1)
x <- example_cohort()
counts <- data.frame(
    sample_id = x$freq$sample_id,
    population = x$freq$population,
    cells_per_ul = 20 * x$freq$pct_of_cd45_pos
)
out <- tempfile(fileext = ".png")
fig_absolute_counts_qc(counts, out, group_of = x$group_of, dpi = 100)
#> [12:18:57] [fig] wrote /tmp/RtmpBfYHbu/file1b1d69fec46d.png
file.exists(out)
#> [1] TRUE
```
