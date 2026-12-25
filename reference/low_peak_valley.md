# A density minimum below a weak bright population

[`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md)
counts a mode only above 2% of the tallest one's height. A rare bright
population beside a broad shoulder of the negatives is then no peak, and
the tail gate that follows lands in the shoulder: on an open spectral
data set CD41 had a flat bright population from 3 to 7 at 0.5% of the
negative mode's height, the tail gate (0.6-1.2) cut into the shoulder,
and megakaryocytes came out 10 to 30 times the authors' counts. This
searches again with modes down to 0.5% of the tallest, and accepts the
minimum only when the events above it are a population: at least
`min_upper` of all events, reaching at least `min_extent` units above
the minimum (their 90th percentile), so a ripple at the end of the
negative tail does not qualify. The noise test of
[`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md)
still applies. The three limits were set on that case: the authors'
megakaryocyte counts are 0.3-1.0% of events, above `min_upper`, and the
plateau reaches 4 units above its minimum. Unchanged, they also placed
the CD25 cut in an open mouse spleen at 2.92, giving 8.8% CD25+ CD127-
cells among CD4 T cells where an ordinary minimum in lymph node of the
same panel gave 10.3%.

## Usage

``` r
low_peak_valley(
  x,
  floor = -Inf,
  prefer = "deepest",
  min_rel_depth = 0.3,
  peak_frac = 0.005,
  min_upper = 0.002,
  min_extent = 1.5
)
```

## Arguments

- x:

  values on the analysis scale.

- floor, prefer, min_rel_depth:

  as
  [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md).

- peak_frac:

  smallest mode height, relative to the tallest. Default 0.005.

- min_upper:

  smallest share of events above the minimum. Default 0.002.

- min_extent:

  smallest reach of the upper population above the minimum, in units of
  the analysis scale. Default 1.5.

## Value

the cut, or `NA_real_`.
