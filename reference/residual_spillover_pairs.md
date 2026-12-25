# Residual spillover screen for every ordered marker pair of one sample

Residual spillover screen for every ordered marker pair of one sample

## Usage

``` r
residual_spillover_pairs(
  tmat,
  thr,
  parent = NULL,
  inv = NULL,
  min_events = 50L,
  sources = NULL
)
```

## Arguments

- tmat:

  transformed marker matrix for one sample

- thr:

  named threshold vector (analysis scale)

- parent:

  logical mask of the cells to use, normally CD45+

- inv:

  inverse transform, `function(y, marker)`, to the linear scale; NULL
  skips the residual slope

- min_events:

  see
  [`ssi_pair()`](https://bhagesh-h.github.io/cyRAVEN/reference/ssi_pair.md)

- sources:

  columns of `tmat` to read as sources instead of every marker. They are
  then not receivers, and do not enter the separation band

## Value

data.frame, one row per ordered (source, receiver) pair, or NULL

## Examples

``` r
set.seed(1)
x <- example_cohort()
p <- x$pops$S01
# 3% of CD8 is left in the CD38 channel
tmat <- p$tmat
cd38 <- x$transform$inv(tmat[, "CD38"], "CD38") +
    0.03 * x$transform$inv(tmat[, "CD8"], "CD8")
tmat[, "CD38"] <- x$transform$fn(cd38, "CD38")
r <- residual_spillover_pairs(
    tmat,
    p$thresholds,
    x$gates$S01$masks$cd45_pos,
    inv = x$transform$inv
)
r[r$source == "CD8", ]
#>    source receiver band ssi_last_segment ssi_first_segment n_pos_last_segment
#> 11    CD8      CD3 0.25               NA                NA                  0
#> 12    CD8      CD4 0.25           -0.013            -0.053                117
#> 13    CD8     CD19 0.25            0.013             0.026                117
#> 14    CD8     CD14 0.25           -0.098             0.047                117
#> 15    CD8     CD38 0.25            1.238             0.894                 78
#>    n_source_neg residual_slope residual_slope_se coverage
#> 11          755             NA                NA    0.000
#> 12          755     -9.623e-04          0.000735    1.000
#> 13         1088      1.085e-04          0.000747    1.000
#> 14          930     -7.486e-05          0.000713    1.000
#> 15         1312      2.980e-02          0.000813    0.763
#>    slope_within_positives slope_within_positives_se
#> 11                     NA                        NA
#> 12             -0.0005154                   0.00194
#> 13              0.0037440                   0.00223
#> 14             -0.0024730                   0.00185
#> 15              0.0285300                   0.00234
```
