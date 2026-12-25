# Compare a between-group difference against the gate uncertainty behind it

Adds to a group comparison table the typical uncertainty within a
sample, and the ratio of the observed difference to it.

## Usage

``` r
annotate_gate_uncertainty(gstats, ufreq, freq = NULL)
```

## Arguments

- gstats:

  a table from
  [`stats_group_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_group_comparison.md)

- ufreq:

  the `frequencies` element of
  [`run_gate_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_gate_uncertainty.md)

- freq:

  the frequency table the comparison was run on, needed only when
  `gstats` compared something other than `pct_of_cd45_pos`.

## Value

`gstats` with `gate_u_pct_points`, `difference_over_gate_u`,
`total_u_pct_points` and `difference_over_total_u` appended, unchanged
if the uncertainty table is missing

## Details

Use the ratio as a screen and not as a test. Part of the uncertainty is
common to all samples of a run and cancels in a difference, so the ratio
is conservative. Below 1, the groups differ by less than the cut itself
can move; look at threshold_uncertainty.csv before interpreting the
result.

`difference_over_gate_u` uses the uncertainty of the gates only,
`difference_over_total_u` the gates and the counting together. They
differ for rare populations, where the number of events is small; the
second is then the one to use.

The ratio is taken in the units of the test. The uncertainty is computed
in percentage points of CD45+. For a comparison in cells/uL (`measure`
is `cells_per_ul`) it is converted with each sample's own factor,
cells_per_ul / pct_of_cd45_pos, before the median is taken. The
`*_pct_points` columns remain in percentage points. Without `freq`, or
for a measure without such a factor, the ratios are NA.

The uncertainty describes how repeatable a cut is and not whether it is
in the right place. A tail gate above the positive cells of a marker is
repeatable and wrong. `cuts_without_minimum` and
`cut_above_positive_peak` in the frequency table point to such cuts.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 6, n_cells = 800)
u <- run_gate_uncertainty(
    x$pops,
    x$gates,
    x$verdicts,
    x$panel_of,
    x$spec,
    B = 5
)
stats <- stats_group_comparison(x$freq, x$group_of, reference = "control")
a <- annotate_gate_uncertainty(stats, u$frequencies)
a[, c("population", "gate_u_pct_points", "difference_over_gate_u")]
#>    population gate_u_pct_points difference_over_gate_u
#> 2 CD4 T cells                 0                     NA
#> 4   Monocytes                 0                     NA
#> 1     B cells                 0                     NA
#> 3 CD8 T cells                 0                     NA
```
