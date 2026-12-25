# Ordered effect sizes with bootstrap intervals for one clinical variable

One row per population or marker, ordered by effect. The point is
Spearman's rho or Cliff's delta, the bar its 95% percentile bootstrap
interval and the dashed line no effect. A variable with three or more
levels is drawn as epsilon-squared, which has no sign, so its axis
starts at zero and it has no interval.

## Usage

``` r
fig_clinical_forest(
  assoc,
  key_col,
  var_name,
  outfile,
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- assoc:

  data frame from
  [`stats_clinical_association()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_clinical_association.md).

- key_col:

  "population" or "marker".

- var_name:

  which clinical variable to draw.

- outfile:

  path.

- dpi:

  resolution.

- colors:

  palette.

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Details

The rows are ordered by effect and not by p-value, because a p-value
also depends on the number of samples.

## Examples

``` r
set.seed(1)
x <- example_cohort()
clin <- list(age_years = setNames(x$samples$age_years, x$samples$sample_id))
a <- stats_clinical_association(x$freq, clin = clin)
out <- tempfile(fileext = ".png")
fig_clinical_forest(a$populations, "population", "age_years", out, dpi = 100)
#> [12:19:05] [fig] wrote /tmp/RtmpBfYHbu/file1b1d5dbf753f.png
file.exists(out)
#> [1] TRUE
```
