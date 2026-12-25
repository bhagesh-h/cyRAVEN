# Between-group differences for every population in one figure

One point per population, with the effect on the x-axis and the p-value
on the y-axis. Use it to find the populations to look at in
`group_comparison.png`, which shows every sample.

## Usage

``` r
fig_group_volcano(
  stats,
  outfile,
  effect = c("cliff", "log2fc"),
  p_source = c("raw", "BH"),
  label_n = 8L,
  title_noun = "Population abundance",
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- stats:

  output of
  [`stats_group_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_group_comparison.md).

- outfile:

  path.

- effect:

  `"cliff"` (default) or `"log2fc"`.

- p_source:

  `"raw"` or `"BH"`, which p-value on the y-axis.

- label_n:

  how many of the strongest populations to name on the figure.

- title_noun:

  the subject of the title, e.g. "Population abundance".

- dpi:

  resolution.

- colors:

  palette.

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Details

The default effect is Cliff's delta, the effect size that belongs to the
rank test. It lies in `[-1, 1]`. A value of 0.5 means that, without
ties, the comparison group is higher in three quarters of the pairs of
samples. A fold change has no upper limit and becomes very large when
the reference median is near zero; `effect = "log2fc"` draws it.

There are two horizontal lines. One is p = 0.05. The other is the
smallest p that these group sizes can give (see
[`rank_sum_p_floor()`](https://bhagesh-h.github.io/cyRAVEN/reference/rank_sum_p_floor.md)).
If that limit is larger than 0.05, no population can be significant in
this design.

## Examples

``` r
set.seed(1)
x <- example_cohort()
s <- stats_group_comparison(x$freq, x$group_of, reference = "control")
out <- tempfile(fileext = ".png")
fig_group_volcano(s, out, dpi = 100)
#> [12:19:40] [fig] wrote /tmp/RtmpBfYHbu/file1b1d59d10352.png
file.exists(out)
#> [1] TRUE
```
