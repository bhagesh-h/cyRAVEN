# Whether each lineage marker stained in each sample

WHY. The staining verdict judges CD45 and viability only. A sample whose
CD3 stain failed has no CD3-positive cells; its CD3 cut then has no
density minimum to sit in, is borrowed from the other samples or placed
by rule, and its T-cell populations come out at almost 0%. Seen on the
sepsis cohort: five samples with T cells at 0.007-0.26% of CD45+ cells
where the others had 7-59%. Whether such a sample lost the stain or has
almost no T cells cannot be told from the data, so the flag does not
remove anything: the populations are reported and tested as measured (as
cyCONDOR reports every cluster in every sample), and the user decides
from the gating pages whether to exclude the sample.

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

WHAT. For every marker a population requires `above`, the share of each
sample's CD45+ cells above a REFERENCE cut common to the panel: the
median of the cuts that sat at a density minimum in the panel's samples
(controls left out). A sample is flagged for that marker when its own
cut had no density minimum (borrowed from peers, tail rule or fixed
quantile) AND its share above the reference is under `1 / ratio` of the
cohort's median share (the cohort median at least `min_cohort_pct`). A
density minimum, however few cells lie above it, is evidence the stain
worked, so it is not flagged, unless it lies more than `z_low` robust
SDs below the panel's other density-minimum cuts (the `scale_outlier`
rule of `thresholds_used.csv`, MAD floored at 0.25): a split found
inside the cohort's negative range is not the same boundary. On the
sepsis cohort an Otsu split at 0.20 against a reference of 4.06 called
51.5% of one sample's cells CD16-positive; the file's 99th percentile of
raw CD16 was 3,933 against about 100,000 in the others.

The share is not read above the sample's own cut: a tail rule can place
that cut above the positive cells of a stain that worked. On whole blood
the CD16 tail cut went above the neutrophils in five KMT2 samples,
leaving 0-0.2% of cells above it while the manual gating found 47-71%
granulocytes and 2.5-6% NK cells in the same samples. That share is
still reported (`pct_above_cut`), but it does not decide.
