# Residual spillover screen for every ordered marker pair of one sample

Residual spillover screen for every ordered marker pair of one sample

## Usage

``` r
residual_spillover_pairs(
  tmat,
  thr,
  parent = NULL,
  inv = NULL,
  min_events = 50L,
  sources = NULL
)
```

## Arguments

- tmat:

  transformed marker matrix for one sample

- thr:

  named threshold vector (analysis scale)

- parent:

  logical mask of the cells to use, normally CD45+

- inv:

  inverse transform, `function(y, marker)`, to the linear scale; NULL
  skips the residual slope

- min_events:

  see
  [`ssi_pair()`](https://bhagesh-h.github.io/cyRAVEN/reference/ssi_pair.md)

- sources:

  columns of `tmat` to read as sources instead of every marker. They are
  then not receivers, and do not enter the separation band

## Value

data.frame, one row per ordered (source, receiver) pair, or NULL
