# Put every channel on a linear scale and find the top of its range

An analog instrument with log amplifiers stores integer channel numbers
0 to `$PnR` - 1 on a log scale and declares it with `$PnE f1,f2`: f1
decades, offset f2. The transforms of this package need linear
intensities. FCS 3.1 allows log storage for integer data only (Spidlen
et al. 2010).

## Usage

``` r
linearise_channels(ex, kw, label = "")
```

## Arguments

- ex:

  Expression matrix, events x channels, in file order.

- kw:

  FCS keywords.

- label:

  File name for the log line.

## Value

list(exprs, scale), `scale` a data.frame with one row per channel: `f1`,
`f2`, `stored` ("linear", "log, linearised" or "log declared on floats,
used as stored"), `range` (top of scale in the units now held, or NA),
`margin_at` (the value at and above which an event is at the margin, or
NA) and `integer` (whether the file stores integers).

## Details

Integer channels with f1 \> 0 are converted to f2 \* 10^(f1 \* x /
`$PnR`), with f2 = 0 read as 1, as in flowCore's
`read.FCS(transformation = "linearize")`. Their range becomes f2 \*
10^f1.

Floating-point data with a non-zero `$PnE` do not follow the standard.
They are not converted, as in flowCore. The `$PnR` of such a channel
describes the original channel numbers, so it is not used as the range.
The GvHD example of flowCore is of this kind after `write.FCS()`: linear
values up to 10,000 with `$PnE 4,0` and `$PnR 1024`.
