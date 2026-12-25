# Derive the arcsinh cofactor of a panel from several samples

Derives the cofactor on up to `max_samples` samples and takes the
median, so that one unstained or unusual sample does not set the scale
of the whole panel.

## Usage

``` r
derive_cofactor_pooled(
  reads,
  sids,
  max_samples = 8L,
  warn_ratio = 2,
  cells = TRUE,
  ...
)
```

## Arguments

- reads:

  named list of read objects (each carrying exprs + marker_cols)

- sids:

  sample ids belonging to this panel

- max_samples:

  Ceiling on the number of samples used. Default `8L`.

- warn_ratio:

  Ratio of per-sample values above which a warning is emitted. Default
  `2`.

- cells:

  When `TRUE` (default) each sample's cofactor is estimated on its
  scatter-gated single cells (see
  [`cofactor_rows()`](https://bhagesh-h.github.io/cyRAVEN/reference/cofactor_rows.md));
  `FALSE` uses every event, as earlier versions did.

- ...:

  Passed to derive_cofactor().

## Value

single numeric cofactor, with attributes recording what it came from:
`per_marker_negative`, the median over samples of each marker's
negative-population cofactor (see
[`derive_cofactor()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_cofactor.md)),
among them.

## Details

The spread is reported as well. If the cofactors of the samples differ
by more than `warn_ratio`, the samples do not share one background,
often because a gain or another instrument setting changed.

`--cofactor-from-first-sample` uses the first sample only.

## Examples

``` r
set.seed(1)
x <- example_cohort()
as.numeric(derive_cofactor_pooled(x$reads, names(x$reads)))
#> [1] 115.7242
```
