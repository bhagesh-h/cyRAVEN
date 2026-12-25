# Local Inverse Simpson's Index of a label over a neighbourhood graph

Local Inverse Simpson's Index of a label over a neighbourhood graph

## Usage

``` r
lisi_score(coords, labels, k = 30L)
```

## Arguments

- coords:

  numeric matrix, cells x dimensions (the embedding, or scaled marker
  space)

- labels:

  character/factor vector, one per row of `coords`

- k:

  neighbourhood size

## Value

numeric vector of per-cell iLISI

## Examples

``` r
set.seed(1)
coords <- cbind(rnorm(400), rnorm(400))
mixed <- sample(c("day1", "day2"), 400, TRUE)
split <- ifelse(coords[, 1] > 0, "day1", "day2")
c(
    mixed = median(lisi_score(coords, mixed)),
    split = median(lisi_score(coords, split))
)
#>    mixed    split 
#> 1.965066 1.000000 
```
