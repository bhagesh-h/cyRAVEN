# Declare that intensities are ion counts, for the rules that place cuts

[`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md)
and
[`tail_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/tail_threshold.md)
are reached from many places, each holding transformed values only, so
the scale is stated once, as an option.

## Usage

``` r
count_scale_option(cofactor)
```

## Arguments

- cofactor:

  the arcsinh cofactor, or NULL for fluorescence.

## Value

the option list, for [`options()`](https://rdrr.io/r/base/options.html)
or
[`withr::local_options()`](https://withr.r-lib.org/reference/with_options.html).
