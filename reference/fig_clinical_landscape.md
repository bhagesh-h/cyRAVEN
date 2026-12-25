# Populations, samples and clinical variables in one figure

One column per sample, ordered by the clinical variable named in
`order_by`. The strips at the top show the clinical variables. Below
them is one row per population, filled with the z-score of the sample
within that population, so that rare and frequent populations can both
be read.

## Usage

``` r
fig_clinical_landscape(
  freq,
  clin,
  outfile,
  order_by = NULL,
  value_col = NULL,
  max_vars = Inf,
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- freq:

  population_frequencies table.

- clin:

  named list of clinical variables, sample_id -\> value.

- outfile:

  path.

- order_by:

  which clinical variable orders the columns; the first numeric one by
  default.

- value_col:

  frequency column.

- max_vars:

  most clinical strips to draw. `Inf` by default, so every variable
  passed to `--clinical-columns` appears; the figure grows taller with
  each strip rather than dropping the later ones.

- dpi:

  resolution.

- colors:

  palette.

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Details

The figure contains no test. The tests are in
`clinical_association.csv`.

## Examples

``` r
set.seed(1)
x <- example_cohort()
id <- x$samples$sample_id
clin <- list(
    age_years = setNames(x$samples$age_years, id),
    cohort = x$group_of
)
out <- tempfile(fileext = ".png")
fig_clinical_landscape(x$freq, clin, out, order_by = "age_years", dpi = 100)
#> [12:19:09] [fig] wrote /tmp/RtmpBfYHbu/file1b1d30818300.png
file.exists(out)
#> [1] TRUE
```
