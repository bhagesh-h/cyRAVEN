# Locate the viability dye among the available markers

Common names (Zombie, L/D, Live/Dead, 7-AAD, DAPI, PI and others) are
found by pattern. The marker can also be named by the user.

## Usage

``` r
detect_viability_marker(markers, explicit = NULL)
```

## Arguments

- markers:

  Character vector of marker names to use.

- explicit:

  The explicit.

## Value

the name of the marker, or `NA` when none is found.
