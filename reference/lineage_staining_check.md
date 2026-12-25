# Whether each lineage marker stained in each sample

The staining verdict looks at CD45 and viability only. If the CD3 stain
of a sample fails, its T-cell populations are reported at almost 0%. The
data cannot show whether the stain failed or the sample has almost no T
cells, so the flag removes nothing. The populations are reported and
tested as measured, and the user decides from the gating pages whether
to exclude the sample.

## Usage

``` r
lineage_staining_check(
  pops,
  gates,
  spec,
  controls = character(0),
  panel = NULL,
  ratio = 10,
  min_cohort_pct = 1,
  min_resolved = 3L,
  z_low = 3.5
)
```

## Arguments

- pops:

  per-sample scoring results (tmat, thresholds, details).

- gates:

  per-sample gate objects.

- spec:

  resolved specification.

- controls:

  declared control sample ids, left out of the reference cut and the
  cohort median.

- panel:

  optional named vector, sample id to panel; the reference cut is taken
  within a panel. Default: one panel.

- ratio:

  how many times below the cohort median counts as absent. Default 10.

- min_cohort_pct:

  smallest cohort median share for a marker to be judged. Default 1.

- min_resolved:

  fewest density-minimum cuts in a panel for a reference; with fewer the
  marker is not judged in that panel. Default 3.

- z_low:

  robust z below which a sample's own density-minimum cut is not taken
  as evidence of staining. Default 3.5.

## Value

data.frame(sample_id, marker, pct_above_cut, cut_source,
cut_low_outlier, reference_cut, pct_above_reference, cohort_median_pct,
suspect_failed_stain), or NULL.

## Details

For every marker that a population requires `above`, the function takes
the share of the sample's CD45+ cells above a reference cut. The
reference is the median of the cuts that lie at a density minimum in the
samples of the panel, without the controls. A sample is flagged when
both conditions hold:

- its own cut has no density minimum (taken from other samples, a tail
  gate or a fixed quantile), or its minimum lies more than `z_low`
  robust SDs below the other minima of the panel (the `scale_outlier`
  rule of `thresholds_used.csv`, MAD at least 0.25);

- its share above the reference is less than `1 / ratio` of the cohort
  median, and that median is at least `min_cohort_pct`.

The share above the sample's own cut is reported as `pct_above_cut` and
does not decide, because a tail gate can lie above the positive cells of
a stain that worked. In whole blood this happened with CD16 on
neutrophils in five samples.
