# Build the object cyCONDOR works on

A list of class `flow_cytometry_dataframe`, laid out as
`cyCONDOR::prep_fcd()` returns it, with every cell in the same row of
every table:

- `expr$orig`: the transformed values, markers in columns.

- `anno$cell_anno`: `expfcs_filename`, the columns of `samples` and
  `file_event`.

- `clustering$cyRAVEN`: the gated label, in `metaclusters`. Pass
  `cluster_slot = "cyRAVEN"` and `cluster_var = "metaclusters"`.

- `umap$cyRAVEN`: the run's UMAP, when every cell has coordinates.
  cyCONDOR needs one row per cell in every table, so with fewer the
  coordinates are columns `umap_1` and `umap_2` of `cell_anno` instead.

## Usage

``` r
as_fcd(transformed, cells, samples, transform = NULL)
```

## Arguments

- transformed:

  matrix of transformed values with markers in rows, named, and cells in
  columns

- cells, samples:

  see
  [`as_sce()`](https://bhagesh-h.github.io/cyRAVEN/reference/as_sce.md).
  `samples` may carry `expfcs_filename`, the name of the sample's FCS
  file; without it the sample's name is used

- transform:

  name of the transform the values went through, kept in
  `extras$prep_param`

## Value

list of class `flow_cytometry_dataframe`

## Details

Nothing from cyCONDOR is needed to build it.

## Examples

``` r
set.seed(1)
x <- example_cohort()
fcd <- as_fcd(
    t(as.matrix(x$cells[, c("CD3", "CD4", "CD8", "CD19", "CD14")])),
    cells = data.frame(
        sample_id = x$cells$sample_id,
        population = x$cells$population_label,
        file_event = x$cells$event_index
    ),
    samples = data.frame(
        sample_id = x$samples$sample_id,
        condition = x$samples$cohort,
        patient_id = x$samples$patient_id
    )
)
class(fcd)
#> [1] "flow_cytometry_dataframe"
names(fcd)
#> [1] "expr"       "anno"       "clustering" "extras"    
```
