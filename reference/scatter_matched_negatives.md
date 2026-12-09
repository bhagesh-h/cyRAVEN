# Negatives matched to the positives on scatter

For each positive event, its `k` nearest negative events in log10 FSC-A
x log10 SSC-A, with repetition, as spectracle and AutoSpectral match
negatives: the positive cells of a cell control are often another cell
type than its negatives, with another autofluorescence, and part of what
an unmatched negative contributes is then cell type, not optics.

## Usage

``` r
scatter_matched_negatives(
  fp,
  sp,
  fn,
  sn,
  k = 5L,
  max_pos = 2000L,
  max_neg = 20000L
)
```

## Arguments

- fp, sp:

  FSC-A and SSC-A of the positives (linear)

- fn, sn:

  FSC-A and SSC-A of the negatives (linear)

- k:

  neighbours per positive

- max_pos, max_neg:

  evenly spaced caps on the events compared

## Value

integer indices into the negatives, or NULL when scatter is unusable
