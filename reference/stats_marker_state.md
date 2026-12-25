# Sample-level differential-state test: population x marker x group

For every pair of population and marker, compares each group with the
reference group on the per-sample values of population_marker_mfi.csv.
One row per pair and comparison.

## Usage

``` r
stats_marker_state(
  mfi,
  group_of,
  reference = NULL,
  measures = c("median_asinh", "pct_positive"),
  min_cells = 20L,
  min_n = 3L,
  spec = NULL
)
```

## Arguments

- mfi:

  population_marker_mfi table (sample_id, population, marker, n_cells,
  median_asinh, pct_positive, and, after the deliverable change
  documented in the README, is_control and qc_status)

- group_of:

  named character vector sample_id -\> group label

- reference:

  group every other group is compared against

- measures:

  which per-sample quantities to test

- min_cells:

  per-sample floor on the population's cell count

- min_n:

  minimum samples per group for a test to be attempted

- spec:

  the resolved population specification. When given, each population's
  own defining markers (its conditions, its parent's, and the members of
  an `any_of`) are not tested in it: a marker cannot be read inside a
  gate its own cut drew. Its `pct_positive` there is 100% (or 0%) by
  construction, and its median is truncated at the cut.

## Value

data.frame, one row per population x marker x comparison x measure, or
NULL when nothing is testable

## Details

Two measures are tested and reported separately:

- `median_asinh`, the median intensity of the population. It changes
  when the whole population becomes brighter or dimmer.

- `pct_positive`, the share of the population above the sample's own
  threshold. It changes when a part of the population becomes positive.

If 30% of the cells become bright and the rest do not change,
`pct_positive` rises clearly and the median hardly at all.

Values from fewer than `min_cells` cells are removed before testing,
because a rank test would give a median of 12 cells the same weight as
one of 4,000.

The false discovery rate is controlled over the whole table, since every
marker is tested in every population.

## Examples

``` r
set.seed(1)
x <- example_cohort()
s <- stats_marker_state(x$mfi, x$group_of, reference = "control")
s[s$marker == "CD38" & s$population == "CD8 T cells", ]
#>     population marker      measure reference_group comparison_group n_reference
#> 16 CD8 T cells   CD38 median_asinh         control          patient           4
#> 40 CD8 T cells   CD38 pct_positive         control          patient           4
#>    n_comparison median_reference median_comparison delta_median cells_reference
#> 16            4        0.2333856          3.645184     3.411799            1184
#> 40            4       23.9779874         60.540087    36.562099            1184
#>    cells_comparison cliffs_delta cliffs_delta_ci_low cliffs_delta_ci_high
#> 16             1524            1                   1                    1
#> 40             1524            1                   1                    1
#>                           test    p_value p_omnibus_kruskal  p_adj_BH
#> 16 Wilcoxon rank-sum (samples) 0.02857143                NA 0.3428571
#> 40 Wilcoxon rank-sum (samples) 0.02857143                NA 0.6857143
#>    significant_raw significant_BH
#> 16            TRUE          FALSE
#> 40            TRUE          FALSE
```
