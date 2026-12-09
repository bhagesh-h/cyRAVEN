# CompensAID's separation band for one sample

10% of half the populated range of all marker channels: unit-width bins
over every marker value, the highest bin holding at least 5% of the
tallest.

## Usage

``` r
ssi_band(tmat)
```

## Arguments

- tmat:

  transformed marker matrix (cells x markers)

## Value

the band half-width, in analysis units
