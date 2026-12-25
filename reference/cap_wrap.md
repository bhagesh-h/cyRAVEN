# Wrap a caption to the width of its figure

ggplot2 does not wrap captions and cuts off a line that is too long.
About seventeen characters fit in one inch at the size of the caption.

## Usage

``` r
cap_wrap(txt, width_in)
```

## Arguments

- txt:

  one or more strings, pasted together.

- width_in:

  the canvas width in inches, the same value passed to ggsave.

## Value

the text as one string with line breaks.
