# Heatmap of clinical association across populations or markers

The colour is the signed effect, Spearman's rho or Cliff's delta. A
Kruskal-Wallis result has no sign and is drawn grey with its p-value.
Significance is marked on the tile and does not change the colour, so a
large effect that is not significant can still be seen.

## Usage

``` r
fig_clinical_heatmap(
  assoc,
  key_col,
  outfile,
  title = "Clinical association",
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- assoc:

  data frame from
  [`clin_associate()`](https://bhagesh-h.github.io/cyRAVEN/reference/clin_associate.md).

- key_col:

  "population" or "marker".

- outfile:

  path.

- title:

  figure title.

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
id <- x$samples$sample_id
clin <- list(
    age_years = setNames(x$samples$age_years, id),
    crp = setNames(rnorm(8, 40, 10), id)
)
a <- stats_clinical_association(x$freq, clin = clin)
out <- tempfile(fileext = ".png")
fig_clinical_heatmap(a$populations, "population", out, dpi = 100)
#> [12:19:07] [fig] wrote /tmp/RtmpBfYHbu/file1b1dcbc7aa8.png
file.exists(out)
#> [1] TRUE
```
