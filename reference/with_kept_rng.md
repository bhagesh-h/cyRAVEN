# Run an expression with the caller's random stream restored afterwards

flowClust seeds R's generator itself (`set.seed(seed)` inside its EM
start), which would otherwise reset the caller's stream: in a bootstrap,
every replicate after the first would draw the same resample.

## Usage

``` r
with_kept_rng(expr)
```

## Arguments

- expr:

  expression.

## Value

the value of `expr`.
