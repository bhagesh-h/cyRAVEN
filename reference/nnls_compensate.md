# Correct ion counts with a measured spillover matrix

Finds, for every event, the non-negative counts whose spill best returns
the measured ones. All events are solved together, one channel at a
time, until no count moves by more than `tol`; the optimum is unique, so
the order has no influence. This is what
`CATALYST::compCytof(method = "nnls")` does event by event.

## Usage

``` r
nnls_compensate(y, s, tol = 0.001, max_iter = 500L)
```

## Arguments

- y:

  events x channels, ion counts.

- s:

  spillover matrix, channels x channels in the order of `y`'s columns;
  row i is where channel i's metal goes, with ones on the diagonal.

- tol, max_iter:

  when to stop, in counts and passes.

## Value

matrix like `y`.
