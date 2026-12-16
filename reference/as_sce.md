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
