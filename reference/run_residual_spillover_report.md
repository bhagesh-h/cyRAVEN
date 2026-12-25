# Residual spillover across a cohort

Runs
[`residual_spillover_pairs()`](https://bhagesh-h.github.io/cyRAVEN/reference/residual_spillover_pairs.md)
on every sample, or on up to `max_samples` evenly spaced ones, and
aggregates per panel and pair: median SSI of the brightest and the
dimmest segment, how many samples cross -1 and +1, median residual
slope, slope among the source-positives and its z, coverage, and the
verdict from
[`residual_spillover_verdict()`](https://bhagesh-h.github.io/cyRAVEN/reference/residual_spillover_verdict.md).

## Usage

``` r
run_residual_spillover_report(
  pops,
  gates,
  transforms = NULL,
  panel_of = NULL,
  exclude = character(0),
  max_samples = Inf,
  cores = 1L
)
```

## Arguments

- pops:

  per-sample scoring results, carrying `tmat` and `thresholds`

- gates:

  per-sample gate objects

- transforms:

  named list of transforms per panel, each with `$inv`

- panel_of:

  named vector, sample to panel

- exclude:

  sample ids kept out (controls, QC failures)

- max_samples:

  cap on samples screened.
  [`sample_unmixing_verdict()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_unmixing_verdict.md)
  can only name a sample that was screened

- cores:

  samples screened at once, by forking

## Value

list(pairs, per_sample), or NULL

## Examples

``` r
set.seed(1)
x <- example_cohort()
r <- run_residual_spillover_report(
    x$pops,
    x$gates,
    list(panel_1 = x$transform),
    x$panel_of
)
head(r$pairs)
#>      panel source receiver n_samples median_ssi n_samples_ssi_below_minus1
#> 17 panel_1   CD38     CD19         8     -0.082                          0
#> 19 panel_1   CD38      CD4         8      0.056                          0
#> 5  panel_1   CD14      CD8         8     -0.046                          0
#> 10 panel_1   CD19      CD8         8     -0.041                          0
#> 2  panel_1   CD14      CD3         8     -0.040                          0
#> 8  panel_1   CD19     CD38         8      0.037                          0
#>    n_samples_ssi_above_1 median_ssi_first_segment median_residual_slope
#> 17                     0                   -0.018            -0.0014250
#> 19                     0                    0.024             0.0002898
#> 5                      0                    0.014            -0.0002300
#> 10                     0                   -0.010             0.0001264
#> 2                      0                    0.020            -0.0007116
#> 8                      0                    0.013             0.0004356
#>    median_slope_within_positives median_trend_z median_coverage     verdict
#> 17                    -0.0023220          -0.61               1 no residual
#> 19                     0.0010440           0.21               1 no residual
#> 5                      0.0000842           0.06               1 no residual
#> 10                    -0.0007725          -0.41               1 no residual
#> 2                     -0.0006478          -0.44               1 no residual
#> 8                      0.0005420           0.29               1 no residual
```
