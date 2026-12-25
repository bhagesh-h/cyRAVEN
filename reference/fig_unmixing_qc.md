# Heatmap of each sample's slopes against the panel's

One row per sample, the most deviating first, and one column per marker
pair that is sample-specific somewhere. Colour is the slope's distance
from the pair's median in scaled MAD, clipped at 10; a dot marks the
pairs that are sample-specific by
[`sample_unmixing_verdict()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_unmixing_verdict.md).

## Usage

``` r
fig_unmixing_qc(
  v,
  outfile,
  max_pairs = 45L,
  dpi = 200,
  colors = fcs_colors(),
  sep = separation_word(NULL)
)
```

## Arguments

- v:

  result of
  [`sample_unmixing_verdict()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_unmixing_verdict.md)

- outfile:

  PNG to write

- max_pairs:

  most pairs drawn, those deviating furthest

- dpi:

  resolution

- colors:

  palette from
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md)

- sep:

  the word for what was done to the data: "unmixing", "compensation" or
  "compensation or unmixing"

## Value

the plot, invisibly, or NULL when no pair is sample-specific

## Examples

``` r
set.seed(1)
x <- example_cohort()
# in S03, 3% of CD8 is left in CD19 and CD14, and 3% of CD4 in CD38
p <- x$pops$S03$tmat
linear <- function(m) x$transform$inv(p[, m], m)
for (pair in list(c("CD8", "CD19"), c("CD8", "CD14"), c("CD4", "CD38"))) {
    y <- linear(pair[2]) + 0.03 * linear(pair[1])
    x$pops$S03$tmat[, pair[2]] <- x$transform$fn(y, pair[2])
}
r <- run_residual_spillover_report(
    x$pops,
    x$gates,
    list(panel_1 = x$transform),
    x$panel_of
)
out <- tempfile(fileext = ".png")
fig_unmixing_qc(sample_unmixing_verdict(r$per_sample), out, dpi = 100)
#> [12:20:22] [fig] wrote /tmp/RtmpBfYHbu/file1b1d3c9a6766.png
file.exists(out)
#> [1] TRUE
```
