# Kruskal-Wallis p-value, by permutation where the chi-square is poor

[`kruskal.test()`](https://rdrr.io/r/stats/kruskal.test.html) refers H
to a chi-square distribution, an approximation that is adequate once
every group holds about five observations (Kruskal and Wallis 1952) and
rough below that. At three or four per group it is conservative:
simulated under the null it rejected 1.2% (3 x 3) and 3.9% (4 x 3) at a
nominal 5%, and three perfectly separated groups of three get 0.027
where the exact p is 0.0036, so real differences are missed. Where any
group has fewer than `min_group` values and the total is at most
`max_n`, the p-value is taken from `B` random reassignments of the
observed midranks to the groups instead, from a fixed local seed (the
global RNG stream is left untouched): p = (hits + 1) / (B + 1). The
statistic is the between-group sum of squared rank sums, which orders
permutations exactly as H does (the tie correction is a constant under
permutation).

## Usage

``` r
kruskal_p(x, g, min_group = 5L, max_n = 60L, B = 20000L, seed = 42L)
```

## Arguments

- x:

  numeric values.

- g:

  group labels, same length.

- min_group:

  smallest group size at which the chi-square is used. Default 5L.

- max_n:

  largest total given the permutation treatment. Default 60L.

- B:

  permutations. Default 20000L.

- seed:

  seed for the local RNG stream. Default 42L.

## Value

list(statistic = H with the tie correction, p.value, method).
