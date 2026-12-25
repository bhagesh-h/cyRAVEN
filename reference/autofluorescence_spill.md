# Markers that move with the extracted autofluorescence

Markers that move with the extracted autofluorescence

## Usage

``` r
autofluorescence_spill(
  reads,
  gates,
  pops,
  transforms,
  panel_of,
  cofactors,
  exclude = character(0),
  cores = 1L
)
```

## Arguments

- reads, gates, pops:

  see
  [`autofluorescence_levels()`](https://bhagesh-h.github.io/cyRAVEN/reference/autofluorescence_levels.md)

- transforms:

  transforms per panel

- panel_of:

  named vector, sample to panel

- cofactors:

  arcsinh cofactor per panel, used for the AF channel

- exclude:

  samples left out (controls, failed QC)

- cores:

  samples screened at once, by forking

## Value

list(pairs, per_sample), or NULL. `pairs` has one row per AF channel and
marker with the medians over samples and a verdict

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 2, n_cells = 8000)
# a spectral file has its autofluorescence channel in `af`; here CD38 keeps
# 1% of it
for (s in names(x$reads)) {
    af <- rlnorm(nrow(x$reads[[s]]$exprs), log(3000), 0.9)
    x$reads[[s]]$af <- cbind("AF color 1" = af)
    cd38 <- x$transform$inv(x$pops[[s]]$tmat[, "CD38"], "CD38")
    x$pops[[s]]$tmat[, "CD38"] <- x$transform$fn(cd38 + 0.01 * af, "CD38")
}
s <- autofluorescence_spill(
    x$reads,
    x$gates,
    x$pops,
    list(panel_1 = x$transform),
    x$panel_of,
    list(panel_1 = x$transform$params$cofactor)
)
s$pairs[, c("marker", "median_ssi", "median_trend_z", "verdict")]
#>   marker median_ssi median_trend_z
#> 1   CD38      1.008          20.43
#> 2   CD19      0.064          -0.41
#> 3   CD14      0.049           0.03
#> 4    CD4     -0.033           0.69
#> 5    CD3     -0.014           0.47
#> 6    CD8      0.007           1.09
#>                                                                        verdict
#> 1 rises with autofluorescence: left in the marker, or expressed by these cells
#> 2                                                                     no shift
#> 3                                                                     no shift
#> 4                                                                     no shift
#> 5                                                                     no shift
#> 6                                                                     no shift
```
