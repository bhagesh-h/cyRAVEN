# The channel pairs between which a metal can spill

The channel pairs between which a metal can spill

## Usage

``` r
mass_spill_routes(iso)
```

## Arguments

- iso:

  isotopes of the channels, as
  [`mass_isotope()`](https://bhagesh-h.github.io/cyRAVEN/reference/mass_isotope.md)
  writes them.

## Value

data.frame `source`, `receiver`, `route`, `route_max`; a pair with two
routes has the one with the higher maximum.
