# Hard-wrap a title/subtitle/caption to the figure's actual width

ggplot2 does not wrap titles, subtitles or captions and cuts off a line
that is too long.

## Usage

``` r
wrap_plot_text(txt, width_in, pt = 9.5, margin_in = 0.35)
```

## Arguments

- txt:

  the string; any newlines already in it are preserved and each
  resulting line is wrapped independently (captions rely on this)

- width_in:

  the figure width being passed to ggsave

- pt:

  point size the text will be rendered at

- margin_in:

  Margin to reserve, in inches. Default `0.35`.

## Value

the text as one string with line breaks.

## Details

The mean width of a character of the default sans font is close to 0.52
times the point size, so 72 / (0.52 \* pt) characters fit in one inch.
`margin_in` is the space taken by the margins. The number is an estimate
and set slightly low. Use it with plot.title.position = "plot", which
starts the text at the edge of the figure.
