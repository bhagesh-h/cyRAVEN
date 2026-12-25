# Write one sample's declared populations as Gating-ML 2.0

See the header of `R/export-declared.R` for what is written and how.

## Usage

``` r
write_declared_gating_ml(
  sample_id,
  gate,
  pop,
  spec,
  path,
  transform,
  scatter_map = NULL,
  channel_map = NULL,
  cd45_name = "CD45",
  compensation_ref = c("FCS", "uncompensated", "supplied"),
  spillover = NULL,
  M = 4.5,
  technical_map = NULL
)
```

## Arguments

- sample_id:

  the sample, recorded in the document.

- gate:

  the sample's
  [`apply_gate_hierarchy()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_gate_hierarchy.md)
  result.

- pop:

  the sample's population record: `thresholds`, `hi_thresholds`,
  `scoped`, `pairs`, `contours` and `scored` (its `masks` name the
  populations scored).

- spec:

  the resolved specification
  ([`resolve_population_parents()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_population_parents.md)).

- path:

  destination `.xml`.

- transform:

  the transform the run used.

- scatter_map:

  named character vector, scatter channel (`FSC-A`, `FSC-H`, `SSC-A`) to
  the file's `$PnN`.

- channel_map:

  optional named character vector, marker symbol to the files' `$PnN`;
  required with `compensation_ref = "supplied"`

- cd45_name:

  the CD45 marker the run gated on.

- compensation_ref:

  "FCS" (default), "uncompensated" or "supplied"; see above

- spillover:

  for `compensation_ref = "supplied"`, the spillover matrix the files
  were compensated with, the files' `$PnN` as its column names (see
  [`gating_ml_spillover()`](https://bhagesh-h.github.io/cyRAVEN/reference/gating_ml_spillover.md))

- M:

  decades for the Gating-ML asinh parameters. Any positive value states
  the same transform; 4.5 matches the logicle default.

- technical_map:

  for mass cytometry, named character vector: the measure (`dna`,
  `bead`, `event_length`, ...) to the file's `$PnN`.

## Value

`path` invisibly, or NULL when the transform has no Gating-ML form.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 2)
file <- tempfile(fileext = ".xml")
write_declared_gating_ml(
    "S01",
    x$gates$S01,
    x$pops$S01,
    x$spec,
    file,
    x$transform,
    channel_map = x$reads$S01$channel_names
)
grep("Gate gating:id", readLines(file), value = TRUE)
#> [1] "  <gating:RectangleGate gating:id=\"leukocytes\">"                                     
#> [2] "  <gating:RectangleGate gating:id=\"single_cells\" gating:parent_id=\"leukocytes\">"   
#> [3] "  <gating:RectangleGate gating:id=\"live_cells\" gating:parent_id=\"single_cells\">"   
#> [4] "  <gating:RectangleGate gating:id=\"cd45_pos\" gating:parent_id=\"live_cells\">"       
#> [5] "  <gating:RectangleGate gating:id=\"pop01_CD4_T_cells\" gating:parent_id=\"cd45_pos\">"
#> [6] "  <gating:RectangleGate gating:id=\"pop02_CD8_T_cells\" gating:parent_id=\"cd45_pos\">"
#> [7] "  <gating:RectangleGate gating:id=\"pop03_B_cells\" gating:parent_id=\"cd45_pos\">"    
#> [8] "  <gating:RectangleGate gating:id=\"pop04_Monocytes\" gating:parent_id=\"cd45_pos\">"  
```
