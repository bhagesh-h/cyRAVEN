# Each sample's contour, drawn over its cells

One page per contour channel: a panel per sample with the cells the
mixture was fitted on (at most `max_points`, taken evenly), the contour,
and the centre of the chosen cluster. Red when the fit failed.

## Usage

``` r
fig_contour_gates(pops, gates, rows, outdir, max_points = 2000L, dpi = 150)
```

## Arguments

- pops:

  per-sample scoring results (`tmat`, `scored$masks`, `contours`).

- gates:

  per-sample gates (`masks$cd45_pos`).

- rows:

  the `contour_cuts.csv` rows.

- outdir:

  output directory; writes `contour_gates_<channel>.png`.

- max_points:

  cells drawn per sample. Default 2000.

- dpi:

  resolution. Default 150.

## Value

the files written, invisibly.
