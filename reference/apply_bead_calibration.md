# Apply a fitted calibration to a sample's linear channel values

Only channels whose fit was accepted are converted. A channel that was
not calibrated is returned untouched, and the caller must not present
the two as the same units.

## Usage

``` r
apply_bead_calibration(exprs, channel_cols, calib, channel_names = NULL)
```

## Arguments

- exprs:

  a sample's expression matrix, linear units

- channel_cols:

  named integer vector, marker to column

- calib:

  the table from
  [`fit_bead_calibration()`](https://bhagesh-h.github.io/cyRAVEN/reference/fit_bead_calibration.md)

- channel_names:

  the sample's `$PnN` values, as read, or NULL. Where given and `calib`
  records the detector each fit came from, the fit is applied to the
  sample's channel of that detector.

## Value

list(exprs = converted matrix, applied = character vector of markers)

## Examples

``` r
set.seed(1)
assigned <- c(100, 1000, 5000, 20000, 80000)
beads <- cbind(
    PE = unlist(lapply(assigned * 20, function(m) rnorm(400, m, m * 0.03)))
)
known <- data.frame(
    marker = "CD8",
    p1 = 100,
    p2 = 1000,
    p3 = 5000,
    p4 = 20000,
    p5 = 80000
)
fit <- fit_bead_calibration(beads, c(CD8 = 1L), known)
cells <- cbind(PE = c(2000, 20000, 200000))
apply_bead_calibration(cells, c(CD8 = 1L), fit)
#> $exprs
#>              PE
#> [1,]   64.85836
#> [2,]  963.24114
#> [3,] 9947.06893
#> 
#> $applied
#> [1] "CD8"
#> 
```
