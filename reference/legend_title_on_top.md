# A horizontal colour bar's title above the bar rather than beside it

Beside it, the title runs into the bar's first label. ggplot2 3.5 moved
the setting from the guide to the theme and warns on the old argument,
so the version decides which one is used.

## Usage

``` r
legend_title_on_top()
```

## Value

a ggplot2 theme or guides object, depending on the ggplot2 version.
