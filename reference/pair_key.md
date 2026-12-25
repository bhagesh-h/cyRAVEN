# The derived channel name of a pair condition

Markers in alphabetical order; a minus sign before the second when the
two point in opposite directions. The direction of the condition is
`above` when the declared side has the first marker high, `below`
otherwise, so the two sides of one line share one channel and one cut.

## Usage

``` r
pair_key(markers, toward)
```

## Arguments

- markers:

  two marker names.

- toward:

  `"high"`/`"low"` for each marker.

## Value

list(key, direction, markers (sorted), sign (first is +1)).
