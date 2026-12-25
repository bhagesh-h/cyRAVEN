# Wrap a panel's axis title so a long key does not overrun its neighbour

The panel key is the title of the y-axis and is rotated, so its length
is limited by the height of the panel. The keys of
[`fig_functional_markers()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_functional_markers.md)
("block: population, marker") can be longer than that.

## Usage

``` r
wrap_axis_title(x, width = 30L, max_lines = 3L)
```

## Arguments

- x:

  Character scalar, the title to wrap.

- width:

  Target characters per line before wrapping starts.

- max_lines:

  Ceiling on line count. Beyond this the lines get longer rather than
  more numerous, because a title taller than the panel is wide is worse
  than a slightly long one.

## Value

`x` with newlines inserted, unchanged when it already fits.

## Details

The number of lines is chosen first and the text is then divided into
lines of similar length.
