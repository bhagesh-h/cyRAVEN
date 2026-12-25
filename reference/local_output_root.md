# Set the results folder for out_file() for the rest of the calling function

Set the results folder for out_file() for the rest of the calling
function

## Usage

``` r
local_output_root(outdir, envir = parent.frame())
```

## Arguments

- outdir:

  the run's `--outdir`.

- envir:

  the frame whose exit restores the previous value.

## Value

invisibly, the previous options.
