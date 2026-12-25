# Derive the upper bound of an "intermediate" gate

Among the cells positive for the marker, the valley between the
intermediate and the bright mode is the upper bound. "CD14 int CD16 int"
needs it. Returns NA when there is no such valley, and the population is
then reported as unavailable.

## Usage

``` r
derive_intermediate_bounds(tmat, thr, parent, spec)
```

## Arguments

- tmat:

  The tmat.

- thr:

  The thr.

- parent:

  The parent.

- spec:

  Population specification mapping population name to marker directions.
  See
  [`default_population_spec()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_population_spec.md).

## Value

a named list with one upper bound per marker. Markers without a second
valley above their cut are left out.
