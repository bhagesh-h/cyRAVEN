# Upper limit of a marker's negative population from cells known to lack it

On ion counts the negative population has a long right tail, so a tail
gate from the spread of the mode's core falls inside it. On an open
bone-marrow mass cytometry file CD34 had no density minimum (the bright
mode was 2% of the negative mode's height), the cut fell to the
background limit of 10 counts, and 14.8% of cells were called CD34+
progenitors. Cells that the configuration itself places outside every
population defined as positive for the marker are a negative reference
measured in the same tube: when every population with `marker: above`
requires CD3 `below`, CD3+ cells are negative for the marker. The cut is
the 99.5th percentile of the marker on them, and replaces the sample's
own cut only when it is higher.

## Usage

``` r
negative_reference_cut(
  m,
  x,
  thr,
  spec,
  q = 0.995,
  min_events = 500L,
  current = NULL
)
```

## Arguments

- m:

  the marker.

- x:

  matrix of the parent's events, on the analysis scale, with a column
  for `m` and for each excluding marker.

- thr:

  named cuts of this sample.

- spec:

  resolved specification.

- q:

  quantile of the reference. Default 0.995; see above.

- min_events:

  fewest reference events. Default 500, the fewest values
  [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md)
  places a cut on (see there for the open-data retest). On the 53 open
  mass cuts above, the 99.5th percentile of 500 reference events changed
  the positive share by a median 3.4%, against 2.9% with all of them.

- current:

  the sample's own cut, or NULL (then `accepted` is TRUE).

## Value

NULL, or list(threshold, n, from, ref_share_current, ref_share_raised,
ref_share_below, ref_share_band, negative_frac_band, accepted): `from`
the excluding markers; the shares are the fraction of reference cells
among the events above each cut, below the current cut and between the
two cuts; `negative_frac_band` the estimated fraction of negatives among
the events between the cuts.

## Details

Why the 99.5th and not the 99.9th. Where a marker does have a density
minimum, the 99.9th percentile of such a reference lies nearer to it: on
the final runs of the open mass cytometry sets it was the nearest of
99th, 99.5th and 99.9th for 49 of 53 cuts at a minimum (median 2,640
reference events), changing the positive share by a median 0.8% against
2.9% for the 99.5th. But this rule acts only where there is no minimum,
that is where the negatives' tail runs into the positive cells, and
there the 99.9th cut into them. With it the six open mass sets in which
the rule acts were run again: B cells fell from 4.21% to 3.49% of CD45+
cells (Crowell), CD16+ NK cells from 0.48% to 0.09% and CD16- NK cells
from 2.16% to 0.92% (Levine), NK cells from 0.88% to 0.59% (CytoNorm
controls) and CD16+ NK cells from 0.74% to 0.59% (Figure 2 CyTOF). The
99.5th percentile is kept.

Cell conjugates that pass the singlet gate carry both markers, so the
top of the reference can be the positive population itself: in one
whole-blood donor of the same data set, 0.5-1% of CD3+ or CD66+ singlets
were CD19 bright, the 99.5th percentile rose from 2.0 (99th) to 3.2, and
88% of the events above it were reference cells, which leaves almost no
B cell. So the raised cut is `accepted` only when the events above it
hold a smaller share of reference cells than the events above the
current cut: a cut in the negatives' tail makes the positives purer, a
cut in the conjugates makes them less pure.

A smaller share alone is not enough. In an open whole-blood data set
4-9% of the CD66+ reference cells sat on the CD3+ T-cell mode
(conjugates, or T cells with some CD66 background), so the 99.5th
percentile (about 5) lay inside the T cells in every batch. The share
above the cut fell only from 19% to 18%, and the T cells fell from 22%
to 1.5% of the cells. The events between the two cuts are a mixture of
negatives and positives. Their share of reference cells sits between the
share among the negatives (events below the current cut) and the share
among the positives (events above the raised cut), and its position
estimates the fraction of negatives in that band:
`(band - above) / (below - above)`. The raise is accepted only when that
fraction is at least one half, i.e. it moves more negatives out of the
positive population than positives out of it (the cut with fewest
misclassified events, with both errors weighed the same). Where the
negatives hold no larger share of reference cells than the events above
the raised cut, the mixture cannot be read, and the raise is accepted
only when the band is richer in reference cells than both sides (the
reference's own tail); `negative_frac_band` is then 1.
