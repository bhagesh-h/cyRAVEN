# Spillover spreading across a cohort

Aggregates
[`spreading_pairs()`](https://bhagesh-h.github.io/cyRAVEN/reference/spreading_pairs.md)
over the samples and adds how the threshold of each receiving marker was
obtained. A marker that receives much spreading and whose cut fell back
to a quantile may be resolved better by a change of the panel.

## Usage

``` r
run_spreading_report(
  pops,
  gates,
  thr_all = NULL,
  panel_of = NULL,
  max_samples = 8L,
  flag_ratio = 1.25,
  trend_flag = 0.3,
  exclude = character(0)
)
```

## Arguments

- pops:

  per-sample scoring results, carrying `tmat` and `thresholds`

- gates:

  per-sample gate objects

- thr_all:

  the thresholds table, used for the fallback rate per marker

- panel_of:

  named character vector mapping sample to panel

- max_samples:

  cap on samples contributing, since the ranking stabilises long before
  every sample is used

- flag_ratio:

  spreading ratio at or above which a pair is called substantial

- trend_flag:

  absolute rank correlation at or above which a pair is flagged as a
  possible compensation or unmixing error. Default 0.3, a conventional
  moderate correlation, not a validated cut. A negative trend on a pair
  whose receiver is `flag_ratio` times wider at a given source level is
  reported as `trend_unresolved` instead, since truncation at the
  receiver's cut produces one from spreading alone.

- exclude:

  sample ids kept out: declared controls and staining-QC failures, which
  are not samples of the cohort.

## Value

list(pairs, receivers), each a data.frame, or NULL

## Examples

``` r
set.seed(1)
x <- example_cohort()
r <- run_spreading_report(x$pops, x$gates, x$thresholds, x$panel_of)
r$receivers
#>     panel receiver n_sources worst_source worst_ratio total_spreading
#> 5 panel_1      CD4         5         CD38       1.056          0.0701
#> 2 panel_1     CD19         5          CD8       1.048          0.0521
#> 4 panel_1     CD38         5          CD8       1.049          0.0325
#> 1 panel_1     CD14         5         CD19       1.031          0.0199
#> 6 panel_1      CD8         4         CD14       1.029          0.0182
#> 3 panel_1      CD3         2         CD14       1.003          0.0007
#>   n_substantial_sources n_trend_flags n_trend_unresolved fallback_rate
#> 5                     0             0                  0             0
#> 2                     0             0                  0             0
#> 4                     0             0                  0             0
#> 1                     0             0                  0             0
#> 6                     0             0                  0             0
#> 3                     0             0                  0             0
#>                             verdict
#> 5 no substantial spreading detected
#> 2 no substantial spreading detected
#> 4 no substantial spreading detected
#> 1 no substantial spreading detected
#> 6 no substantial spreading detected
#> 3 no substantial spreading detected
```
