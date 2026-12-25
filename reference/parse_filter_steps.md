# Read the value of `--export-filtered-fcs`

Read the value of `--export-filtered-fcs`

## Usage

``` r
parse_filter_steps(x)
```

## Arguments

- x:

  comma-separated step names, "populations", "all" or "none"

## Value

list(steps, populations), or NULL when `x` is empty or "none"
