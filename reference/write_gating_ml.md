# Write learned gating strategies as a Gating-ML 2.0 document

Each strategy is written as a chain of polygon gates, level *n* as the
child of level *n-1*, so that software applies them in order.

## Usage

``` r
write_gating_ml(
  polygons,
  path,
  transform,
  id_col = "label",
  x_col = "x_transformed",
  y_col = "y_transformed",
  n_per_edge = 24L,
  channel_map = NULL,
  space = c("transformed", "linear"),
  compensation_ref = c("FCS", "uncompensated", "supplied"),
  spillover = NULL,
  M = 4.5
)
```

## Arguments

- polygons:

  a polygons table from
  [`explain_external_labels()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_external_labels.md)
  or
  [`explain_unmatched_clusters()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_unmatched_clusters.md)

- path:

  destination `.xml`

- transform:

  the transform object the run used

- id_col:

  column naming the strategy each row belongs to

- x_col, y_col:

  columns holding the vertex coordinates

- n_per_edge:

  edge subdivision passed to
  [`polygon_to_linear()`](https://bhagesh-h.github.io/cyRAVEN/reference/polygon_to_linear.md),
  for `space = "linear"`

- channel_map:

  optional named character vector, marker symbol to the files' `$PnN`;
  required with `compensation_ref = "supplied"`

- space:

  "transformed" (default where the transform has a Gating-ML form) or
  "linear"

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

`path`, invisibly, or NULL when there was nothing to write

## Details

Coordinates are on the analysis scale by default: one Gating-ML
transformation per marker (`fasinh` for arcsinh, `logicle` for logicle),
with each vertex in its units. `space = "linear"` writes the units
stored in the FCS file, with the edges subdivided before inversion.

A gate drawn on data compensated with the file's own `$SPILLOVER` is
declared `compensation-ref="FCS"`, and a reader applies the same matrix.
Data without a matrix in the file are declared `uncompensated`. Data
compensated with a matrix from `--spillover` (`"supplied"`) carry it in
the document as a `spectrumMatrix`, and each compensated dimension
refers to it (Gating-ML 2.0, section 7). A dimension whose detector is
not in the matrix is declared `uncompensated`.

flowCore 2.18 to 2.22 (up to Bioconductor 3.22) cannot apply an `"FCS"`
gate on R 4.2 or later and stops with "the condition has length \> 1".
The fix is in flowCore 2.25, and the cyRAVEN image installs 2.18.0 with
it (`inst/scripts/patch_flowcore.R`). On the patched version flowUtils
1.63.0 counted the same events as cyRAVEN in all three cases.

Gating-ML names a dimension of an FCS file by its `$PnN` (section 4.1),
so `channel_map` should map each marker to the files' `$PnN`
([`gating_ml_markers()`](https://bhagesh-h.github.io/cyRAVEN/reference/gating_ml_markers.md)).
Without it the marker names are written, which are not column names of
an FCS file. Under a `spectrumMatrix` a compensated dimension is named
by its fluorochrome (section 7.3), here the marker, with `Comp-` in
front where the name equals a detector name (section 7.2). A detector
without a marker is `Comp-` and its `$PnN`.

## Examples

``` r
polygon <- data.frame(
    label = "CD4 T cells",
    depth = 1,
    vertex = 1:4,
    marker_x = "CD3",
    marker_y = "CD4",
    x_transformed = c(2, 6, 6, 2),
    y_transformed = c(2, 2, 6, 6)
)
tr <- make_transform("arcsinh", cofactor = 150)
file <- tempfile(fileext = ".xml")
write_gating_ml(polygon, file, tr)
#> [12:23:05] wrote file1b1d4f7ede01.xml (1 polygon gate(s) in 1 strategy/strategies, Gating-ML 2.0)
readLines(file)[1:8]
#> [1] "<?xml version=\"1.0\" encoding=\"UTF-8\"?>"                                                                                                              
#> [2] "<gating:Gating-ML xmlns:gating=\"http://www.isac-net.org/std/Gating-ML/v2.0/gating\""                                                                    
#> [3] "                  xmlns:data-type=\"http://www.isac-net.org/std/Gating-ML/v2.0/datatypes\""                                                              
#> [4] "                  xmlns:transforms=\"http://www.isac-net.org/std/Gating-ML/v2.0/transformations\""                                                       
#> [5] "                  xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\">"                                                                              
#> [6] "  <!-- written by cyRAVEN 0.99.0. Coordinates are on the asinh intensity scale the gates were fitted on, through the transformations declared below. -->"
#> [7] "  <transforms:transformation transforms:id=\"T_CD3\">"                                                                                                   
#> [8] "    <transforms:fasinh transforms:T=\"2371708.243\" transforms:M=\"4.5\" transforms:A=\"0\"/>"                                                           
```
