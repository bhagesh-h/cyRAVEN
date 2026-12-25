# Merge a –config `colors:` block over the defaults

Colours that the config does not name keep their default.

## Usage

``` r
apply_color_config(cfg_colors)
```

## Arguments

- cfg_colors:

  The cfg colors.

## Value

the list of
[`default_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_colors.md)
with the colours of the config in place of the defaults.
