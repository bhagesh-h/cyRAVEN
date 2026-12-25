# Do the cuts of one marker fall into two groups?

When the valley search picks a different minimum in different files, the
cuts fall into two groups, and the spread of the peers is itself widened
by the split, so the per-sample robust z flags at most one of them: on
an open data set the all-cell CD45RA cuts were 1.58-1.76 in three files
and 2.87-4.37 in seven, and only one of the three was flagged. Here the
sorted cuts are split at their largest gap; a gap of at least `min_gap`
with at least `min_side` samples on each side is reported as two groups,
since then no single sample is the outlier. Over the open data sets the
largest gap between the cuts of one marker had a median of 0.1-0.7 per
set, and the splits that were real (two staining groups, as above)
1.1-1.6. Retested on the final runs of all 19 setups: of 189 panel and
marker pairs with at least four samples, the largest gap with two
samples on each side had a median of 0.2, and 27 reached 1. Of those, 22
separate tissues or a cut without a minimum from minima, and the other 5
separate different minima (CD45RA, CD4 with its monocyte mode, CD66 with
one donor's background): each is a difference the warning should name.

## Usage

``` r
cut_two_groups(v, min_gap = 1, min_side = 2L)
```

## Arguments

- v:

  cuts, named by sample.

- min_gap:

  smallest gap on the analysis scale. Default 1.

- min_side:

  fewest samples on each side. Default 2.

## Value

NULL, or list(low, high, gap) with `low` and `high` the sample names of
the two groups.
