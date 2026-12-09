# Van Elteren test with a within-stratum permutation p-value

Van Elteren test with a within-stratum permutation p-value

## Usage

``` r
van_elteren_test(y, is_g, stratum, n_perm = 9999L, max_exact = 20000L)
```

## Arguments

- y, is_g, stratum:

  see
  [`van_elteren_stat()`](https://bhagesh-h.github.io/cyRAVEN/reference/van_elteren_stat.md)

- n_perm:

  Monte Carlo permutations when exact enumeration exceeds `max_exact`
  arrangements

- max_exact:

  the most arrangements enumerated exactly

## Value

list(stat, p, method, min_p); `min_p` is the smallest p any arrangement
of these strata can give
