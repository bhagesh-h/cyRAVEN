# Per-patient trajectories across timepoints, split by outcome

One line per patient. Box plots per timepoint would hide the direction
in which each patient changes: two patients that rise and two that fall
look like no change. The figure is descriptive; the test for repeated
measures is in `paired_comparison_stats.csv`.

## Usage

``` r
fig_clinical_trajectory(
  freq,
  time_of,
  patient_of,
  outfile,
  outcome_of = NULL,
  outcome_name = "outcome",
  value_col = NULL,
  ncol = 4L,
  time_levels = NULL,
  dpi = 200,
  colors = fcs_colors()
)
```

## Arguments

- freq:

  population_frequencies table.

- time_of:

  named vector sample_id -\> timepoint.

- patient_of:

  named vector sample_id -\> patient.

- outfile:

  path.

- outcome_of:

  optional named vector sample_id -\> outcome, used to colour the lines
  and to split the mean.

- outcome_name:

  label for the outcome in the key.

- value_col:

  frequency column.

- ncol:

  panels per row.

- time_levels:

  order of the timepoints; sorted unique values by default.

- dpi:

  resolution.

- colors:

  palette.

## Value

invisibly, the figure (a ggplot or patchwork object) that was written to
`outfile`, or `NULL` when there was nothing to draw.

## Examples

``` r
set.seed(1)
x <- example_cohort()
# read the eight samples as four patients, each sampled on two days
patient_of <- setNames(
    rep(c("P1", "P2", "P3", "P4"), each = 2),
    x$samples$sample_id
)
time_of <- setNames(rep(c("d0", "d7"), 4), x$samples$sample_id)
out <- tempfile(fileext = ".png")
fig_clinical_trajectory(x$freq, time_of, patient_of, out, dpi = 100)
#> [12:19:10] [fig] wrote /tmp/RtmpBfYHbu/file1b1d5dd39c8c.png
file.exists(out)
#> [1] TRUE
```
