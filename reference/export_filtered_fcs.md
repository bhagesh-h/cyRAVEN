# Write the events left after each step as FCS files

One folder per step under `outdir`, each with one file per sample under
the same name, so any folder can be opened as a data set on its own:
`01_margins`, `02_acquisition_qc` (only when events were removed for
acquisition stability), `03_leukocytes`, `04_singlets`, `05_live`,
`06_cd45`, and `pop_<population>`.

## Usage

``` r
export_filtered_fcs(
  reads,
  gates,
  pops,
  paths,
  outdir,
  steps = parse_filter_steps("cd45"),
  values = c("stored", "compensated"),
  external = NULL,
  acquisition = FALSE,
  cap = FALSE
)
```

## Arguments

- reads:

  per-sample reads

- gates:

  per-sample gate objects

- pops:

  per-sample scoring results

- paths:

  named character vector, sample id to the original file

- outdir:

  destination directory

- steps:

  result of
  [`parse_filter_steps()`](https://bhagesh-h.github.io/cyRAVEN/reference/parse_filter_steps.md)

- values:

  "stored" or "compensated"; see the file header

- external:

  matrix from `--spillover`, or NULL

- acquisition:

  whether unstable or PeacoQC-flagged events were removed

- cap:

  whether saturated events were capped (`--keep-margin-events`)

## Value

the index, invisibly

## Details

Beside them, `filtered_fcs_index.csv` has one row per sample and step,
also for the steps not written, and `event_filter.csv.gz` one row per
event read: its position in the original file and the first step that
removed it (`kept` for CD45+ events).

Files that an earlier index in `outdir` lists are removed first, so that
a folder never mixes the samples of two runs.

A step with no events is recorded in the index and not written: an FCS
file without events cannot be read back by flowCore.

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 2)
paths <- setNames(
    file.path(x$files$fcs, x$samples$file),
    x$samples$sample_id
)
out <- tempfile("filtered")
index <- export_filtered_fcs(x$reads, x$gates, x$pops, paths, out)
index
#>    sample_id            step  population            file parent_file
#> 1        S01      01_margins        <NA>            <NA>     S01.fcs
#> 2        S01   03_leukocytes        <NA>            <NA>     S01.fcs
#> 3        S01     04_singlets        <NA>            <NA>     S01.fcs
#> 4        S01         05_live        <NA>            <NA>     S01.fcs
#> 5        S01         06_cd45        <NA> 06_cd45/S01.fcs     S01.fcs
#> 6        S01 pop_CD4_T_cells CD4 T cells            <NA>     S01.fcs
#> 7        S01 pop_CD8_T_cells CD8 T cells            <NA>     S01.fcs
#> 8        S01     pop_B_cells     B cells            <NA>     S01.fcs
#> 9        S01   pop_Monocytes   Monocytes            <NA>     S01.fcs
#> 10       S02      01_margins        <NA>            <NA>     S02.fcs
#> 11       S02   03_leukocytes        <NA>            <NA>     S02.fcs
#> 12       S02     04_singlets        <NA>            <NA>     S02.fcs
#> 13       S02         05_live        <NA>            <NA>     S02.fcs
#> 14       S02         06_cd45        <NA> 06_cd45/S02.fcs     S02.fcs
#> 15       S02 pop_CD4_T_cells CD4 T cells            <NA>     S02.fcs
#> 16       S02 pop_CD8_T_cells CD8 T cells            <NA>     S02.fcs
#> 17       S02     pop_B_cells     B cells            <NA>     S02.fcs
#> 18       S02   pop_Monocytes   Monocytes            <NA>     S02.fcs
#>    events_before events pct_of_before values          note
#> 1           2000   2000       100.000 stored not requested
#> 2           2000   1874        93.700 stored not requested
#> 3           1874   1816        96.905 stored not requested
#> 4           1816   1675        92.236 stored not requested
#> 5           1675   1589        94.866 stored              
#> 6           1589    515        32.410 stored not requested
#> 7           1589    396        24.921 stored not requested
#> 8           1589    200        12.587 stored not requested
#> 9           1589    308        19.383 stored not requested
#> 10          2000   2000       100.000 stored not requested
#> 11          2000   1893        94.650 stored not requested
#> 12          1893   1838        97.095 stored not requested
#> 13          1838   1719        93.526 stored not requested
#> 14          1719   1632        94.939 stored              
#> 15          1632    317        19.424 stored not requested
#> 16          1632    368        22.549 stored not requested
#> 17          1632    232        14.216 stored not requested
#> 18          1632    485        29.718 stored not requested
list.files(out, recursive = TRUE)
#> [1] "06_cd45/S01.fcs"        "06_cd45/S02.fcs"        "event_filter.csv.gz"   
#> [4] "filtered_fcs_index.csv"
```
