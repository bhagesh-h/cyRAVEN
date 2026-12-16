# The cell peak of a DNA distribution, with its singlet limits

Peaks at least a fifth as high as the tallest are candidates. One that
sits log(2) above a taller peak is that peak's doublets. The cell peak
is the highest-DNA candidate that is not.

## Usage

``` r
dna_peak(x)
```

## Arguments

- x:

  arcsinh DNA values.

## Value

list(mode, sd_low, sd_high, valley_above), or NULL when there is no
peak. The two spreads come from the half width at half maximum on each
side, so a debris tail or a doublet shoulder does not enter them.
