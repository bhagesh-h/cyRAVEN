# Cuts within a parent to take from the other samples

The within-parent counterpart of
[`peer_cut_replacements()`](https://bhagesh-h.github.io/cyRAVEN/reference/peer_cut_replacements.md),
for the first case only. Per panel, parent and marker, where at least
`min_peers` and at least `min_peer_frac` of the samples placed the cut
at a density minimum (`valley*`, `otsu`), a sample whose cut has none
takes the median of those minima: a tail gate or quantile (no minimum at
all), or a fallback to the CD45+ cut flagged for review because that cut
leaves 99% of the parent on one side. On open bone-marrow organoid data,
CD41 within lineage-negative CD235a-negative cells had a minimum in 3 of
6 samples (3.86-4.06) and a tail gate at 0.56-0.73 in the others, so
megakaryocytes were 1,700-2,800 or 44,000-54,000 per 350,000 events
depending on the sample; in mouse lung T cells CD4 had a minimum in 2 of
4 lungs and in every spleen, and CD4 T cells were 0% in the other two
lungs.

## Usage

``` r
peer_scoped_replacements(sr, min_peers = 3L, min_peer_frac = 0.5)
```

## Arguments

- sr:

  Data frame of within-parent cuts with `sample_id`, `panel`, `marker`,
  `within`, `threshold`, `source`, `needs_review`, and optionally
  `group`, the sample's tissue.

- min_peers:

  Minimum number of reference cuts. Default 3, the smallest set whose
  median one wrong cut cannot move. On the open data, hiding a sample's
  own density minimum and predicting it from the median of k other
  samples' minima (2,578 cuts in 133 panel, marker and tissue groups)
  gave a median error of 0.298 asinh units for one peer, 0.262 for three
  and 0.251-0.253 for four to six: three peers take most of the gain,
  and more would leave more small tissues without a reference.

- min_peer_frac:

  Minimum share of the panel's samples the reference must cover. Default
  0.5: the minima are taken as the marker's shape only when at least
  half the samples found one. On the open data the share of samples with
  a minimum is U-shaped: of 179 panel and marker pairs with at least
  four samples, 107 lie below 0.1 or above 0.9 and 7 between 0.4 and
  0.6, so the limit sits where few markers are.

## Value

A data frame (`sample_id`, `panel`, `marker`, `within`, `old_threshold`,
`old_source`, `threshold`, `n_peers`, `reason`), or NULL.

## Details

Pair and contour channels, cuts from a background well, a control or the
configuration are not touched. Peers are the samples of the same tissue,
as for
[`peer_cut_replacements()`](https://bhagesh-h.github.io/cyRAVEN/reference/peer_cut_replacements.md),
and all samples of the panel where too few of them have a minimum: that
lung example is one tissue, where 2 of 4 minima are too few.
