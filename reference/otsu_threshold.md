# Otsu's between-class variance threshold

Has no parameters and works where the two classes are of similar size.
It splits a single population when the positive fraction is small, so it
is one candidate among several.

## Usage

``` r
otsu_threshold(x, nbins = 512L)
```

## Arguments

- x:

  transformed values.

- nbins:

  histogram resolution. Default `512L`.

## Value

the cut.
