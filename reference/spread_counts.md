# Spread whole ion counts over their interval

Some software writes whole numbers. On an arcsinh scale 1, 2 and 3
counts then stand apart like separate populations. Each count n is
spread evenly over (n - 1, n\], as the acquisition software's own
randomisation does, by a fixed sequence rather than random numbers.
Values with decimals are returned as they are.

## Usage

``` r
spread_counts(x, spike)
```

## Arguments

- x:

  arcsinh values.

- spike:

  arcsinh value of one count.

## Value

`x`, spread where it held whole counts.
