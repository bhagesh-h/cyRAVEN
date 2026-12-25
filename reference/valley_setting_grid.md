# Gating settings used to estimate the method uncertainty

Three factors, each at the package default and one step either side.
Bins and smoothing set how much structure the histogram retains;
`min_rel_depth` sets how completely two modes must separate before the
gap between them is accepted as a threshold, which is the setting that
decides whether a minority positive population is found at all.

## Usage

``` r
valley_setting_grid()
```

## Value

a data.frame of setting combinations, one per row

## Examples

``` r
valley_setting_grid()
#>    bins smooth min_rel_depth
#> 1   160      3          0.22
#> 2   220      3          0.22
#> 3   300      3          0.22
#> 4   160      4          0.22
#> 5   220      4          0.22
#> 6   300      4          0.22
#> 7   160      6          0.22
#> 8   220      6          0.22
#> 9   300      6          0.22
#> 10  160      3          0.30
#> 11  220      3          0.30
#> 12  300      3          0.30
#> 13  160      4          0.30
#> 14  220      4          0.30
#> 15  300      4          0.30
#> 16  160      6          0.30
#> 17  220      6          0.30
#> 18  300      6          0.30
#> 19  160      3          0.38
#> 20  220      3          0.38
#> 21  300      3          0.38
#> 22  160      4          0.38
#> 23  220      4          0.38
#> 24  300      4          0.38
#> 25  160      6          0.38
#> 26  220      6          0.38
#> 27  300      6          0.38
```
