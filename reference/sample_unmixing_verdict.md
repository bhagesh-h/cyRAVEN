# Name the samples with sample-specific residual spillover

Name the samples with sample-specific residual spillover

## Usage

``` r
sample_unmixing_verdict(
  per_sample,
  min_samples = 5L,
  z = 3.5,
  min_pairs = 3L,
  dates = NULL
)
```

## Arguments

- per_sample:

  the `per_sample` table of
  [`run_residual_spillover_report()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_residual_spillover_report.md)

- min_samples:

  fewest samples of a panel with a measured slope for a pair to be
  compared between samples

- z:

  limit in scaled MAD, for a pair's slope and for a sample's count

- min_pairs:

  fewest sample-specific pairs that name a sample

- dates:

  optional named `Date` vector, sample id to acquisition date

## Value

list(samples, per_sample), or NULL. `samples` has one row per sample;
`per_sample` is the input with `trend_z`, `verdict`, `slope_deviation`
and `sample_specific` added

## Examples

``` r
set.seed(1)
x <- example_cohort()
# in S03, 3% of CD8 is left in CD19 and CD14, and 3% of CD4 in CD38
p <- x$pops$S03$tmat
linear <- function(m) x$transform$inv(p[, m], m)
for (pair in list(c("CD8", "CD19"), c("CD8", "CD14"), c("CD4", "CD38"))) {
    y <- linear(pair[2]) + 0.03 * linear(pair[1])
    x$pops$S03$tmat[, pair[2]] <- x$transform$fn(y, pair[2])
}
r <- run_residual_spillover_report(
    x$pops,
    x$gates,
    list(panel_1 = x$transform),
    x$panel_of
)
v <- sample_unmixing_verdict(r$per_sample)
v$samples
#>   sample_id   panel n_pairs_measured n_pairs_compared n_over_subtracted
#> 1       S03 panel_1               27               26                 0
#> 2       S01 panel_1               26               26                 0
#> 3       S02 panel_1               26               26                 0
#> 4       S04 panel_1               26               26                 0
#> 5       S05 panel_1               26               26                 0
#> 6       S06 panel_1               26               26                 0
#> 7       S07 panel_1               26               26                 0
#> 8       S08 panel_1               26               26                 0
#>   n_over_sample_specific n_under_sample_specific worst_over
#> 1                      0                       3           
#> 2                      0                       0           
#> 3                      0                       0           
#> 4                      0                       0           
#> 5                      0                       0           
#> 6                      0                       0           
#> 7                      0                       0           
#> 8                      0                       0           
#>                             worst_under
#> 1 CD4 -> CD38; CD8 -> CD14; CD8 -> CD19
#> 2                                      
#> 3                                      
#> 4                                      
#> 5                                      
#> 6                                      
#> 7                                      
#> 8                                      
#>                                                           verdict
#> 1 check: too little subtracted in several pairs, or co-expression
#> 2                                     no sample-specific residual
#> 3                                     no sample-specific residual
#> 4                                     no sample-specific residual
#> 5                                     no sample-specific residual
#> 6                                     no sample-specific residual
#> 7                                     no sample-specific residual
#> 8                                     no sample-specific residual
```
