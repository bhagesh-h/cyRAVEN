# Write the run manifest

Write the run manifest

## Usage

``` r
write_run_manifest(
  path,
  opt = NULL,
  files = NULL,
  extra = NULL,
  status = c("running", "completed", "failed"),
  started = NULL
)
```

## Arguments

- path:

  output file

- opt:

  parsed options

- files:

  input FCS paths (may be NULL on the first, pre-resolution write)

- extra:

  named list of run-derived values to record (cofactors, seeds,
  embedding parameters, sample counts)

- status:

  "running" \| "completed" \| "failed"

- started:

  Run start time.

## Value

invisibly, `path`.

## Examples

``` r
file <- tempfile(fileext = ".txt")
write_run_manifest(
    file,
    opt = list(transform = "arcsinh"),
    status = "completed"
)
head(readLines(file), 8)
#> [1] "# cyRAVEN run manifest"                                       
#> [2] "# Everything needed to say what produced this results folder."
#> [3] "status: completed"                                            
#> [4] "started_utc: 2026-12-25 12:23:07 UTC"                         
#> [5] "written_utc: 2026-12-25 12:23:07 UTC"                         
#> [6] ""                                                             
#> [7] "## environment"                                               
#> [8] "r_version: R version 4.6.2 (2026-10-29)"                      
```
