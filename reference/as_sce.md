# Build a SingleCellExperiment laid out as CATALYST expects

Cells in columns, markers in rows. Assay `counts` holds linear
compensated values and `exprs` the run's transformed values. `rowData`,
`colData`, `experiment_info`, `cluster_codes` and the cofactors follow
what `CATALYST::prepData()` and `CATALYST::cluster()` write, so
CATALYST's plots and diffcyt accept the object. The gated labels are the
clustering `"population"`: pass `k = "population"`. `colData` holds the
same labels by name, in `population`.

## Usage

``` r
as_sce(linear, transformed, cells, markers, samples)
```

## Arguments

- linear, transformed:

  matrices with markers in rows and cells in columns

- cells:

  data.frame with one row per cell: `sample_id`, `population`,
  `file_event`, and optionally `umap_1`, `umap_2`

- markers:

  data.frame: `fcs_colname`, `antigen`, `marker_class`, `cofactor`

- samples:

  data.frame with one row per sample: `sample_id` and any further sample
  variables, such as `condition` and `patient_id`. A factor keeps the
  order of its levels; other columns take their order of appearance

## Value

a SingleCellExperiment

## Details

Needs the Bioconductor package SingleCellExperiment.

## Examples

``` r
set.seed(1)
x <- example_cohort()
markers <- c("CD3", "CD4", "CD8", "CD19", "CD14", "CD38")
transformed <- t(as.matrix(x$cells[, markers]))
linear <- transformed
for (m in markers) {
    linear[m, ] <- x$transform$inv(transformed[m, ], m)
}
if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    as_sce(
        linear,
        transformed,
        cells = data.frame(
            sample_id = x$cells$sample_id,
            population = x$cells$population_label,
            file_event = x$cells$event_index
        ),
        markers = data.frame(
            fcs_colname = markers,
            antigen = markers,
            marker_class = "type",
            cofactor = as.numeric(x$transform$params$cofactor)
        ),
        samples = data.frame(
            sample_id = x$samples$sample_id,
            condition = x$samples$cohort,
            patient_id = x$samples$patient_id
        )
    )
}
#> class: SingleCellExperiment 
#> dim: 6 12919 
#> metadata(3): experiment_info chs_by_fcs cluster_codes
#> assays(2): counts exprs
#> rownames(6): CD3 CD4 ... CD14 CD38
#> rowData names(3): channel_name marker_name marker_class
#> colnames: NULL
#> colData names(6): sample_id condition ... population file_event
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(0):
```
