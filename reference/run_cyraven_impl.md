# The pipeline itself

The phases of the analysis in their order. Each phase is a function
below that calls its steps; the steps are in the files `run-*.R`.

## Usage

``` r
run_cyraven_impl(opt)
```

## Arguments

- opt:

  Parsed options.

## Value

invisibly, `TRUE` after a run and `NULL` when a mode that only writes a
template or checks the input was asked for.
