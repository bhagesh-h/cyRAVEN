# Options of a call from R

Merges the arguments of
[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
into one option list.

## Usage

``` r
prepare_run_input(x, dots)
```

## Arguments

- x:

  a named list of options, a `flowSet`, a folder, file names, or `NULL`.

- dots:

  the named arguments of the call.

## Value

A named list of options, as the command line would give it.
