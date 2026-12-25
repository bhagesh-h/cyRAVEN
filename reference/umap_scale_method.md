# The marker scaling the embedding and the clustering use

`--umap-scale` when it names a method. Under `auto`, the default: no
scaling where the transform already puts every marker on one scale
(logicle, or arcsinh with per-marker cofactors), and the percentile
range otherwise.

## Usage

``` r
umap_scale_method(opt)
```

## Arguments

- opt:

  The run's option list.

## Value

"none", "range", "robust" or "zscore".

## Details

On a shared scale, dividing each marker by its spread (MAD) only
enlarges the noise of markers that are mostly negative. On 40,000 cells
of one cohort, unscaled logicle values kept 97.0% of each cell's 15
nearest neighbours in its own cluster, and median/MAD scaling 94.8%.
FlowSOM does not scale by default either.

With one cofactor for the panel the markers need scaling, but the MAD of
a mostly negative marker is again the width of its negative population,
so median/MAD scaling enlarges background and spreading (Mazza et al.
2018). Dividing by the 0.5th to 99.5th percentile range gives every
marker the same span whatever share of cells is positive. `robust`
remains available by name.
