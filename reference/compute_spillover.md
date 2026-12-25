# Spillover matrix from single-stain controls

Row i holds the share of dye i's signal that every other detector
receives. Each coefficient is the slope of a robust linear regression of
the receiver on the dye's own detector, on the main scatter population
(AutoSpill's first step, Roca et al. 2021), or on all events where fewer
than `min_events` lie in that population. Events saturated in a
fluorescence detector must have been removed, as
[`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)
does.

## Usage

``` r
compute_spillover(
  stains,
  required = NULL,
  unstained = NULL,
  settings = NULL,
  tolerance = 0.05,
  min_events = 200L,
  n_max = 20000L
)
```

## Arguments

- stains:

  named list of reads from
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md),
  not compensated, named by file.

- required:

  detectors that need a control; NULL for every detector of the
  controls.

- unstained:

  name, in `stains`, of an unstained control, or NULL.

- settings:

  data.frame of the samples' detector settings (`detector`, `voltage`,
  `gain`), or NULL. A control recorded at other settings is refused: a
  coefficient is a ratio of two detectors' signals and changes with the
  gain of either.

- tolerance:

  largest difference between the estimates. Default 0.05.

- min_events:

  fewest events for an estimate. Default 200L.

- n_max:

  events used per control, evenly spaced. Default 20000L.

## Value

list of `matrix` (square, detectors in rows and columns; the row of a
refused control holds its unconfirmed estimate, that of a missing one
zeros), `complete`, `missing` (required detectors without an accepted
control), `controls` (one row per control) and `pairs` (one row per
control and receiver).

## Details

A control is accepted when three estimates agree within `tolerance` for
every receiver: the regression on the main scatter population, the
regression on all events, and the difference of the medians of positives
and negatives. At least 1 - `tolerance` of its variation on its own
detector must also be signal: noise there lowers a slope by its share of
the variance (attenuation), equally in all three estimates, so a control
without any stain gives coefficients of zero that agree. The matrix is
`complete` when every detector in `required` has an accepted control.

The dye's own detector is the one the file name states, and otherwise
the brightest (highest 99th percentile, less the unstained control's).

## Examples

``` r
set.seed(1)
# 5% of FITC reaches the PE detector and 1% of PE the FITC detector
truth <- rbind("FITC-A" = c(1, 0.05), "PE-A" = c(0.01, 1))
control <- function(dye, file) {
    bright <- ifelse(runif(2000) < 0.5, 20000, 0) * exp(rnorm(2000, 0, 0.3))
    signal <- cbind(
        if (dye == 1) bright else 0,
        if (dye == 2) bright else 0
    ) %*%
        truth
    ex <- cbind(
        rnorm(2000, 9e4, 5e3),
        rnorm(2000, 3e4, 3e3),
        signal + rnorm(4000, 0, 50)
    )
    colnames(ex) <- c("FSC-A", "SSC-A", "FITC-A", "PE-A")
    flowCore::write.FCS(flowCore::flowFrame(ex), file)
}
dir <- tempfile("controls")
dir.create(dir)
files <- file.path(dir, c("FITC.fcs", "PE.fcs"))
for (i in 1:2) {
    suppressWarnings(control(i, files[i]))
}
stains <- lapply(files, read_fcs_resolved)
names(stains) <- basename(files)
s <- compute_spillover(stains)
s$matrix
#>             FITC.A       PE.A
#> FITC.A 1.000000000 0.05003382
#> PE.A   0.009931547 1.00000000
s$controls
#>    control detector detector_from n_events n_main_population
#> 1 FITC.fcs   FITC.A     file name     2000              1386
#> 2   PE.fcs     PE.A     file name     2000              1348
#>   n_saturated_removed brightness_over_unstained signal_share
#> 1                   0                        NA            1
#> 2                   0                        NA            1
#>             estimate_used largest_difference difference_in status reason
#> 1 main scatter population              2e-04          PE.A   used       
#> 2 main scatter population              1e-04        FITC.A   used       
#>   warnings
#> 1         
#> 2         
```
