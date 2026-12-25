# The side of the viability dye the dead cells are on

`upper` (dead cells bright) unless declared otherwise. A viability
marker named on the command line that is not a known dead-cell dye, with
no side declared, is gated as `upper` with a warning, because a
live-cell dye gated that way keeps the dead cells and removes the
living.

## Usage

``` r
viability_dead_side(declared = NULL, named = NULL)
```

## Arguments

- declared:

  `--viability-dead-side`, or NULL.

- named:

  `--viability-marker`, or NULL.

## Value

"upper" or "lower".
