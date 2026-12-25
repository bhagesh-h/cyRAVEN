# Markers a population needs above its cut that are positive in no sample

A defining marker cut above its stained cells in every sample empties
every population that needs it, and per sample that only shows as a cut
flagged for review. On one public mass cytometry data set the CD3 tail
gate sat above every event in all eight files and the T cells came out
at 0%. A marker no cell of the run carries looks the same, so the
message names both readings.

## Usage

``` r
markers_positive_nowhere(
  lst,
  controls = character(0),
  n_cd45 = NULL,
  lod_events = 20L,
  markers = NULL
)
```

## Arguments

- lst:

  [`lineage_staining_check()`](https://bhagesh-h.github.io/cyRAVEN/reference/lineage_staining_check.md)
  result.

- controls:

  control sample ids, left out.

- n_cd45:

  named integer vector, CD45+ events per sample, or NULL. A sample
  without a count counts as negative only with no event above.

- lod_events:

  events above the cut under which a sample counts as negative. Default
  20, as `--lod-events`.

- markers:

  markers to judge, or NULL for all. The pipeline passes the markers
  some population needs above a cut on all cells: a marker cut only
  within a parent (a cytokine within CD4 T cells) is rare among all
  cells by nature, and its all-cell cut is used by no population. On an
  open ICS data set IL2 was flagged although its within-parent cuts
  agreed with the authors' gates.

## Value

data.frame(marker, n_samples, max_pct, sources), one row per such
marker; zero rows when there is none.

## Details

A sample counts as negative for the marker when fewer events than the
limit of detection (`--lod-events`, the count the population tables use)
lie above its cut. A share of CD45+ cells would not do: rare populations
that are really there sit at 0.6-0.7% of CD45+ cells at most in some
open data sets (GL7+ germinal-centre B cells in a mouse spleen, FceRIa+
basophils), and CD34+ progenitors in blood are rarer still, while the
failure this check is for left no event at all above the cut.
