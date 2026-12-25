# Draw independent figure pages on several cores

[`lapply()`](https://rdrr.io/r/base/lapply.html) over pages that share
nothing, forked over `getOption("cyraven.figure_cores", 1L)` workers on
Unix, serially otherwise. The pipeline leaves it at 1: forked children
deadlocked on a font lock once the parent had drawn with cairo, so
forking is safe only in a process that has not drawn yet. Each page is
the same file either way. The workers are capped by
[`memory_safe_cores()`](https://bhagesh-h.github.io/cyRAVEN/reference/memory_safe_cores.md),
as each forked one can grow to the parent's resident size.

## Usage

``` r
figure_lapply(X, FUN)
```

## Arguments

- X:

  pages.

- FUN:

  function drawing one page.

## Value

the list of FUN's results, in the order of X.
