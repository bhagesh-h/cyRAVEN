# Write the gated cells for CATALYST, Spectre and cyCONDOR

One folder per panel. `catalyst/<panel>/` holds `fcs/<sample>.fcs`,
`panel.csv`, `md.csv` and, when SingleCellExperiment is installed,
`cyraven_sce.rds` (see
[`as_sce()`](https://bhagesh-h.github.io/cyRAVEN/reference/as_sce.md)).
`spectre/<panel>/` holds `data/<sample>.csv` and `sample_table.csv`.
`cycondor/<panel>/` holds `cyraven_fcd.rds` (see
[`as_fcd()`](https://bhagesh-h.github.io/cyRAVEN/reference/as_fcd.md)).

## Usage

``` r
export_single_cell(
  reads,
  gates,
  pops,
  transforms,
  panel_of,
  outdir,
  catalyst = TRUE,
  spectre = FALSE,
  spec = NULL,
  blocks = NULL,
  samples = NULL,
  umap = NULL,
  external = NULL,
  cap = FALSE,
  cycondor = FALSE
)
```

## Arguments

- reads, gates, pops:

  per-sample reads, gate objects and scoring results

- transforms:

  transforms per panel

- panel_of:

  named vector, sample to panel

- outdir:

  the run's output directory

- catalyst, spectre, cycondor:

  which outputs to write

- spec, blocks:

  resolved population specification and functional blocks

- samples:

  data.frame with one row per sample: `sample_id`, `condition`,
  `patient_id`, and optionally `batch` and `timepoint`

- umap:

  named list per panel of data.frames with `sample_id`, `file_event`,
  `umap_1`, `umap_2`

- external, cap:

  see
  [`export_filtered_fcs()`](https://bhagesh-h.github.io/cyRAVEN/reference/export_filtered_fcs.md)

## Value

data.frame with one row per panel and output: folder, samples, cells,
markers, invisibly

## Details

CATALYST's files and the cyCONDOR object hold only the markers every
sample carries; Spectre's hold all, with empty values where a sample
lacks one. A marker whose channel is named differently between files
gets one name, see
[`common_channel()`](https://bhagesh-h.github.io/cyRAVEN/reference/common_channel.md).

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 4)
out <- tempfile("single_cell")
export_single_cell(
    x$reads,
    x$gates,
    x$pops,
    list(panel_1 = x$transform),
    x$panel_of,
    out,
    spec = x$spec,
    samples = x$samples
)
list.files(out, recursive = TRUE)
#> [1] "catalyst/panel_1/cyraven_sce.rds" "catalyst/panel_1/fcs/S01.fcs"    
#> [3] "catalyst/panel_1/fcs/S02.fcs"     "catalyst/panel_1/fcs/S03.fcs"    
#> [5] "catalyst/panel_1/fcs/S04.fcs"     "catalyst/panel_1/md.csv"         
#> [7] "catalyst/panel_1/panel.csv"      
```
