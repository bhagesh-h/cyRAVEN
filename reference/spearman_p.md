# Spearman correlation test, exact where the sample is small

`cor.test(method = "spearman", exact = FALSE)` uses the t approximation,
which at the cohort sizes this package is written for is poor in the
direction that matters: perfect rank agreement at n = 5 has exact p =
2/120 = 0.017, and the approximation gives about 4e-24. This follows the
rule of
[`rank_sum_p()`](https://bhagesh-h.github.io/cyRAVEN/reference/rank_sum_p.md):

## Usage

``` r
spearman_p(x, y, max_n = 60L, B = 20000L, seed = 42L)
```

## Arguments

- x, y:

  numeric vectors of equal length, finite values only.

- max_n:

  largest n given a small-sample treatment. Default 60L.

- B:

  permutations for the tied case. Default 20000L.

- seed:

  seed for the local RNG stream. Default 42L.

## Value

list(estimate = Spearman's rho, p.value = two-sided p).

## Details

- no ties: R's own exact algorithm (`exact = TRUE`, AS 89: the exact
  null distribution up to n = 9, an Edgeworth series above);

- ties and n \<= 8: the exact permutation distribution, every one of the
  n! assignments of the observed midranks;

- ties and 8 \< n \<= `max_n`: a permutation test with `B` random
  assignments from a fixed local seed (the global RNG stream is left
  untouched), p = (hits + 1) / (B + 1);

- n \> `max_n`: the t approximation, which is good there.
