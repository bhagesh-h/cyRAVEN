# Estimate logicle parameters for one marker

The automatic logicle rule (Parks, Roederer & Moore 2006; Moore & Parks
2012). `t` is the top of the scale, `m` the number of decades and `w`
the width of the linear region, chosen so that it covers the spread of
the negative population:

## Usage

``` r
logicle_params_one(x, m = 4.5, a = 0, neg_q = 0.05, t_range = NA_real_)
```

## Arguments

- x:

  numeric vector of raw intensities for one marker

- m:

  decades on the display scale

- a:

  additional negative decades to display

- neg_q:

  quantile of the negative values used as `r`

- t_range:

  top of the channel's declared range, or NA. Default NA.

## Value

list(w, t, m, a)

## Details

    w = (m - log10(t / |r|)) / 2

where `r` is a low quantile of the values below zero, by default their
5th percentile. The minimum is not used because it is a single event.

Returns `w = 0` when a channel has no negative values; the logicle is
then close to a logarithm.

`t` is the declared range of the channel (`t_range`, from `$PnR`,
linearised where the channel was log-amplified, see
[`linearise_channels()`](https://bhagesh-h.github.io/cyRAVEN/reference/linearise_channels.md)).
It is a property of the instrument and the same for every file. The
maximum of the data depends on single bright cells and is used only
where no usable range was declared.
