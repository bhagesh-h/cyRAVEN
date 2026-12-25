# Population abundance per batch

Shows whether the reported frequencies differ between batches. The other
batch diagnostics look at the embedding instead. If a population differs
between batches, its difference between groups may come from the
acquisition.

## Usage

``` r
fig_populations_by_batch(
  freq,
  batch_of,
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

- batch_of:

  named vector sample_id -\> batch.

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
out <- tempfile(fileext = ".png")
fig_populations_by_batch(x$freq, x$batch_of, out, dpi = 100)
#> [12:20:01] [fig] wrote /tmp/RtmpBfYHbu/file1b1d52d7e2e3.png
file.exists(out)
#> [1] TRUE
```
