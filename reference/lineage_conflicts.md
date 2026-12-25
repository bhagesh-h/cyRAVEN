# Events above the cuts of markers the configuration keeps apart

Events positive for two lineages the populations exclude from each other
(CD3 and CD19, CD3 and CD66) are cell conjugates, doublets the singlet
gate missed, large autofluorescent cells that unmixing did not resolve,
or a cell type the configuration does not define (CD3+ NK1.1+ NKT
cells). In an open spectral data set of mouse lung, 1.7-2.5% of CD45+
events were above the cuts of three or more of CD3, CD19, Siglec F,
Ly-6G and NK1.1, 80-85% of them saturated in side scatter, against
0.02-0.03% in spleen and brain. Each population of such a pair excludes
the other marker, so these events fall outside both, and they can set a
density minimum on all cells. Nothing is removed: what they are is for
the analyst to judge.

## Usage

``` r
lineage_conflicts(pops, gates, spec, saturated = NULL)
```

## Arguments

- pops:

  per-sample scoring results (tmat, thresholds).

- gates:

  per-sample gate objects.

- spec:

  resolved specification.

- saturated:

  optional named list, sample id to a logical vector over the rows of
  `tmat`, TRUE for events saturated in scatter.

  A cut placed without a density minimum (a tail gate, the background
  floor of ion counts) can lie in the negatives' tail, and the events
  above two such cuts are then negatives, not cells carrying both
  markers: on the open mass cytometry sets 8-31% of events were above
  the CD3 and CD14 or CD66 cuts where those were tail gates or the floor
  of 10 counts. So the share is also given over the pairs whose two cuts
  lie at a density minimum or come from a control
  (`pct_two_plus_measured`), and only that share is judged.

## Value

data.frame(sample_id, n_cd45, pct_two_plus, pct_three_plus, top_pair,
pct_top_pair, pct_two_plus_measured, cuts_not_measured,
pct_scatter_saturated), or NULL when the configuration keeps no markers
apart. `pct_two_plus`: percent of CD45+ events above the cuts of both
markers of at least one such pair; `pct_three_plus`: above the cuts of
three or more markers that are each kept apart from another marker the
event is positive for; `pct_two_plus_measured`: as `pct_two_plus`, over
the pairs whose cuts both lie at a density minimum or come from a
control (NA when there is none); `cuts_not_measured`: the markers of the
pairs whose cut does not; `pct_scatter_saturated`: percent of the
`pct_two_plus` events saturated in scatter.
