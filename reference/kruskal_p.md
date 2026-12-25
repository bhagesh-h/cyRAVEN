# Kruskal-Wallis p-value, by permutation where the chi-square is poor

[`kruskal.test()`](https://rdrr.io/r/stats/kruskal.test.html) compares H
with a chi-square distribution. This is adequate from about five
observations per group (Kruskal and Wallis 1952) and conservative below:
in simulations without a difference it rejected 1.2% (3 x 3) and 3.9% (4
x 3) at a nominal 5%.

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

## Details

Where a group has fewer than `min_group` values and the total is at most
`max_n`, the p-value comes from `B` random permutations of the observed
midranks, p = (hits + 1) / (B + 1). The seed is fixed and local, and the
random stream of the session is not changed. The statistic is the
between-group sum of squared rank sums, which orders permutations in the
same way as H.
