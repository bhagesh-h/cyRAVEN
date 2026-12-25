# Well-separated colours for a small set of categories

`population_colours()` returns two similar greens at three levels.
`study_palette` holds a few clearly different colours and is used here
for batches and clinical categories.

## Usage

``` r
clin_cat_palette(levels, colors = fcs_colors())
```

## Arguments

- levels:

  category labels.

- colors:

  palette.

## Value

a character vector of colours named by `levels`.
