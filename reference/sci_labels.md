# Axis labels in the 1x10^7 form

Cell concentrations range from 10^3 to 10^7, and full numerals would
make the axis too wide. Returns an expression vector, so that the
exponent is drawn as a superscript.

## Usage

``` r
sci_labels(x)
```

## Arguments

- x:

  A vector of values.

## Value

an expression vector, one label per value.
