# Run an expression and restore the random stream afterwards

[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
sets the seed once, and later steps draw from the same stream. A step
that draws random numbers, such as a figure with
[`geom_jitter()`](https://ggplot2.tidyverse.org/reference/geom_jitter.html),
would change every later draw, for example which cells the embedding
uses. With the stream restored, a run with `--total-counts` gives the
same results as a run without it, apart from the files the option adds.

## Usage

``` r
without_spending_draws(expr)
```

## Arguments

- expr:

  Expression to evaluate.

## Value

the value of `expr`.
