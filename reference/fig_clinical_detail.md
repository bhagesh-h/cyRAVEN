# Per-population detail against one clinical variable

The heatmap says which associations are worth looking at; this shows the
data behind them, because a rank correlation of 0.8 on nine points can
be one outlier and the scatter is the only place that is visible.

## Usage

``` r
fig_clinical_detail(
  freq,
  clin_values,
  var_name,
  outfile,
  value_col = NULL,
  ncol = 4L,
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- freq:

  population_frequencies table.

- clin_values:

  named vector sample_id -\> value.

- var_name:

  the variable's name.

- outfile:

  path.

- value_col:

  frequency column.

- ncol:

  panels per row.

- dpi:

  resolution.

- colors:

  palette.

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Examples

``` r
set.seed(1)
x <- example_cohort()
age <- setNames(x$samples$age_years, x$samples$sample_id)
out <- tempfile(fileext = ".png")
fig_clinical_detail(x$freq, age, "age_years", out, dpi = 100)
#> [12:19:03] [fig] wrote /tmp/RtmpBfYHbu/file1b1d540f819c.png
file.exists(out)
#> [1] TRUE
```
