# One large UMAP coloured by population, with the names on the map

A single panel. Every population has its own colour and its name at its
median position. The key beside the panel gives the share of the
embedded cells in each population.

## Usage

``` r
fig_umap_populations(
  cells,
  outfile,
  panel_label = "",
  width = 11,
  height = 8.5,
  dpi = 300,
  colors = fcs_colors()
)
```

## Arguments

- cells:

  Embedded cell table with `umap_1`, `umap_2`, `population_label`.

- outfile:

  Path to write the figure to.

- panel_label:

  Panel name for the title. Default `""`.

- width, height:

  Size in inches. Defaults `11` and `8.5`.

- dpi:

  Resolution. Default `300`.

- colors:

  Named list of colours. Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

## Value

The ggplot object, invisibly.
