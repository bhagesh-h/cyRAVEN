# Spearman correlation between the clinical variables themselves

[`stats_clinical_association()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_clinical_association.md)
adjusts p-values within each variable. If two variables are correlated,
an association found with both may be one finding. This figure shows
which variables are correlated.

## Usage

``` r
fig_clinical_correlogram(clin, outfile, dpi = 200, colors = fcs_colors())
```

## Arguments

- clin:

  named list of clinical variables, sample_id -\> value.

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

It includes numeric variables and two-level variables coded 0/1. For the
latter Spearman is the point-biserial correlation of the ranks. This is
smaller than the rank-biserial correlation: two perfectly separated
groups of five give 0.87 and not 1, so it cannot be compared with a
Cliff's delta. Variables with three or more unordered levels have no
order to correlate; they are left out and named in the caption.

## Examples

``` r
set.seed(1)
x <- example_cohort()
id <- x$samples$sample_id
clin <- list(
    age_years = setNames(x$samples$age_years, id),
    crp = setNames(rnorm(8, 40, 10), id),
    lactate = setNames(rnorm(8, 2, 0.5), id)
)
out <- tempfile(fileext = ".png")
fig_clinical_correlogram(clin, out, dpi = 100)
#> [12:19:01] [fig] wrote /tmp/RtmpBfYHbu/file1b1d61c4adea.png
file.exists(out)
#> [1] TRUE
```
