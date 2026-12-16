# The parts every Gating-ML document cyRAVEN writes shares

Dimension naming, compensation references, the transformations and the
spectrum matrix, as documented in
[`write_gating_ml()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_gating_ml.md);
one place, so a gate file of learned polygons and one of declared
populations name and scale a dimension the same way.

## Usage

``` r
gating_ml_context(
  transform,
  channel_map = NULL,
  compensation_ref = "FCS",
  spillover = NULL,
  M = 4.5
)
```

## Arguments

- transform:

  the transform object the run used

- channel_map:

  optional named character vector, marker symbol to the files' `$PnN`;
  required with `compensation_ref = "supplied"`

- compensation_ref:

  "FCS" (default), "uncompensated" or "supplied"; see above

- spillover:

  for `compensation_ref = "supplied"`, the spillover matrix the files
  were compensated with, the files' `$PnN` as its column names (see
  [`gating_ml_spillover()`](https://bhagesh-h.github.io/cyRAVEN/reference/gating_ml_spillover.md))

- M:

  decades for the Gating-ML asinh parameters. Any positive value states
  the same transform; 4.5 matches the logicle default.

## Value

a list of closures: `gml` (the transform's Gating-ML form, or NULL),
`pnn`, `chan`, `comp_of`, `dim_open(m, transformed)`, `tid`, `num`,
`safe_id`, `open(comment)` (the document's opening lines),
`transforms(markers)`,
[`spectrum()`](https://rdrr.io/r/stats/spectrum.html).
