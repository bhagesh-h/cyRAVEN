# Pick black or white text per tile, whichever can be read against its fill

Computes the fill of each value, takes its WCAG relative luminance and
returns white or near-black, whichever has the higher contrast ratio.
This works for every palette.

## Usage

``` r
contrast_text_colour(values, limits, option = "D", dark = "grey10")
```

## Arguments

- values:

  numeric vector

- limits:

  the fill scale's limits; must match the scale, so the colour computed
  here is the colour ggplot draws

- option:

  viridis option name

- dark:

  the dark ink to use when the fill is light

## Value

a character vector of colours, one per value.
