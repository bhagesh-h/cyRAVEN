# Each sample's two-marker line, drawn over its cells

One page per pair channel: a panel per sample with the cells the line
was placed on (the CD45+ cells, or the parent's), at most `max_points`
of them taken evenly, and the line. Red when the cut needs review (no
valley along any direction tried, so the cut is a fallback).

## Usage

``` r
fig_pair_gates(pops, gates, rows, outdir, max_points = 2000L, dpi = 150)
```

## Arguments

- pops:

  per-sample scoring results (`tmat`, `scored$masks`).

- gates:

  per-sample gates (`masks$cd45_pos`).

- rows:

  the `pair_cuts.csv` rows.

- outdir:

  output directory; writes `pair_gates_<channel>.png`.

- max_points:

  cells drawn per sample. Default 2000.

- dpi:

  resolution. Default 150.

## Value

the files written, invisibly.
