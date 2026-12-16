# Transform a measure for a parametric test

Transform a measure for a parametric test

## Usage

``` r
parametric_scale(
  x,
  transform = "logit",
  absolute = FALSE,
  count = NULL,
  n_parent = NULL
)
```

## Arguments

- x:

  Values.

- transform:

  "logit", "asin_sqrt" or "none".

- absolute:

  TRUE when `x` is a concentration rather than a percentage.

- count, n_parent:

  each sample's event count and parent count, when known: the empirical
  logit is used then, and `label` says so.

## Value

list(value, label).
