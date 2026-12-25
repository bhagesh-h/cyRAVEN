# Spreading received by each marker from each other marker

Spreading received by each marker from each other marker

## Usage

``` r
spreading_pairs(tmat, thr, parent = NULL, min_cells = 200L)
```

## Arguments

- tmat:

  transformed marker matrix for one sample

- thr:

  named threshold vector for the same markers

- parent:

  logical mask of the cells to use, normally the parent gate

- min_cells:

  smallest group of cells that can support a spread estimate

## Value

a data.frame with one row per ordered (source, receiver) pair, or NULL

## Examples

``` r
set.seed(1)
x <- example_cohort()
p <- x$pops$S01
head(spreading_pairs(p$tmat, p$thresholds, x$gates$S01$masks$cd45_pos))
#>   source receiver n_source_neg n_source_pos spread_source_neg spread_source_pos
#> 1   CD19      CD3          532          224            0.4757            0.5085
#> 2   CD14      CD3          373          383            0.4741            0.5083
#> 3    CD3      CD4          756          277            0.4898            0.4868
#> 4    CD8      CD4          756          277            0.4898            0.4868
#> 5   CD19      CD4          809          224            0.4718            0.5403
#> 6   CD14      CD4          650          383            0.4927            0.4854
#>   spreading spreading_ratio spreading_ratio_given_source trend_rho
#> 1    0.0328           1.069                        0.951     0.010
#> 2    0.0342           1.072                        0.977    -0.001
#> 3   -0.0030           0.994                        0.961     0.023
#> 4   -0.0030           0.994                        1.009    -0.022
#> 5    0.0685           1.145                        1.150    -0.062
#> 6   -0.0073           0.985                        0.943     0.029
```
