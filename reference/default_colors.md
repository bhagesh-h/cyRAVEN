# Default colours of the figures

All figure functions take their colours from this list through
`colors = fcs_colors()`. The `colors:` block of a config replaces any of
them; the others keep these defaults.

## Usage

``` r
default_colors()
```

## Value

a named list of colours: single colours for the parts of a figure and
vectors for the palettes.

## Examples

``` r
str(default_colors()[1:3])
#> List of 3
#>  $ population_palette: chr [1:9] "#E8112D" "#FF7A00" "#FFC800" "#8FD400" ...
#>  $ other_grey        : chr "#7A5C00"
#>  $ study_palette     : chr [1:6] "#00A651" "#E8112D" "#8E44E8" "#FFC800" ...
```
