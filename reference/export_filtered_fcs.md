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
