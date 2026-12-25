# Derive the arcsinh cofactor from the data

For each marker, finds by bisection the cofactor at which the
inter-quartile range of the transformed background equals `target_iqr`.
The cofactor of the panel is the median over the markers.

## Usage

``` r
derive_cofactor(
  ex,
  marker_cols,
  target_iqr = 0.5,
  lo = 1,
  hi = 5000,
  max_markers = 40L,
  rows = NULL
)
```

## Arguments

- ex:

  Numeric expression matrix, events x channels.

- marker_cols:

  Named integer vector mapping marker symbol to column index.

- target_iqr:

  Interquartile range the transformed background is bisected towards.
  Default `0.5`.

- lo:

  Lower bound of the search interval. Default `1`.

- hi:

  Upper bound of the search interval. Default `5000`.

- max_markers:

  Ceiling on the number of markers used. Default `40L`.

- rows:

  Logical or integer index of the events to estimate from, or NULL for
  every event. The pipeline passes the scatter- and singlet-gated cells,
  so debris does not set the background.

## Value

one number, the pooled cofactor, with two attributes: `per_marker` (the
cofactor of each marker) and `per_marker_negative` (the cofactor from
the negative values of each marker, `NA` below 100 of them).

## Details

The cofactor sets how far the region near zero is expanded. Unmixed
spectral data have a wide negative population, and a small cofactor such
as 5 expands its noise.

For a marker whose events are mostly negative, N(0, sigma), the
background band is the 5th to 60th percentile with an inter-quartile
range of about 0.79 sigma. A target of 0.5 after asinh(x / c) gives c
near 1.6 sigma. A symmetric negative population keeps one mode as long
as c \>= sigma. The width rule of the logicle follows the same idea
(Parks et al. 2006). The criterion is a heuristic and not a published
rule.

A cofactor per marker is also derived. Detectors differ widely in the
width of their negative population, and a cofactor per channel is
recommended (den Braanker et al. 2021; flowVS, Azad et al. 2016). For a
marker that most cells carry, such as CD45, the 5th to 60th percentile
holds positive cells. The negative population of each marker is
therefore reconstructed from its values below zero, mirrored about zero,
and the bisection is run on that. The result is the attribute
`per_marker_negative`, NA where fewer than 100 values lie below zero, as
in uncompensated or linearised log data.

## Examples

``` r
set.seed(1)
x <- example_cohort()
rd <- x$reads$S01
derive_cofactor(rd$exprs, rd$marker_cols)
#> [1] 99.32658
#> attr(,"per_marker")
#> Viability      CD45       CD3       CD4       CD8      CD19      CD14      CD38 
#>  98.10006   1.00000 178.88836 121.84203  94.35883 100.55309 106.94320  92.25157 
#> attr(,"per_marker_negative")
#> Viability      CD45       CD3       CD4       CD8      CD19      CD14      CD38 
#>  88.39001        NA  80.69239  87.86451  83.69514  90.18129  85.92638  87.02487 
```
