# Fill an option list from the command-line defaults

[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
accepts a list with only some of the options. The missing ones are
filled from `build_option_list()`, so a call from R and a call from the
command line use the same defaults.

## Usage

``` r
fill_option_defaults(opt)
```

## Arguments

- opt:

  Named list, possibly partial.

## Value

`opt` with every unset option filled from its command-line default.
