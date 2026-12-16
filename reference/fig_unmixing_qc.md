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
