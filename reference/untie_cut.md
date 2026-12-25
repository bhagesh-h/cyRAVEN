# Move a cut off a block of identical values

Populations are scored with `>` and `<`, so an event equal to the cut
belongs to neither side. This matters where many events share one value,
as in integer channel data or with the capped values of
`--keep-margin-events`. If the top 15% of the events have the same
value, a high quantile equals that value and `> cut` selects nothing.

## Usage

``` r
untie_cut(x, cut, target_above = NA_real_)
```

## Arguments

- x:

  the values the cut is applied to.

- cut:

  the proposed cut.

- target_above:

  intended fraction of `x` above the cut, or NA.

## Value

the cut, unchanged unless some value of `x` equals it.

## Details

The cut is moved to the midpoint between the shared value and its
nearest neighbour on one side. With `target_above` (the intended
positive fraction of a quantile) the side that comes closer to the
target is taken. Without it the block stays below the cut.
