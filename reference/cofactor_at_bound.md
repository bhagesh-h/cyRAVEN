# Is a derived cofactor at the edge of the range searched?

[`derive_cofactor()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_cofactor.md)
bisects each marker's cofactor between `lo` and `hi`. A value at a bound
is where the search stopped, not where the background's spread put it:
on an open spectral data set the panel cofactor was 5000, the upper
bound, with 9 of 15 channels there and the mirrored-negative estimates
between 1,070 and 14,064. The log gave "cofactor 5000" as if measured.
The 40 geometric bisection steps end within far less than 0.1% of a
bound when the answer lies beyond it, so `tol` only absorbs rounding: of
818 per-marker cofactors in the saved states of the open-data runs, 134
lay at a bound to within one part in a million and the nearest other was
1.01% from one (1.0101). A tolerance of 1% would nearly have taken that
one for a bound; 0.1% leaves ten times the room. The panel is flagged as
well when more than half its markers stopped at a bound, as there.

## Usage

``` r
cofactor_at_bound(cf, lo = 1, hi = 5000, tol = 0.001)
```

## Arguments

- cf:

  the panel cofactor, with attribute `per_marker` where known.

- lo, hi:

  the search bounds. Defaults 1 and 5000, as
  [`derive_cofactor()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_cofactor.md).

- tol:

  relative distance from a bound that counts as at it. Default 0.001.

## Value

NULL, or a sentence for the log.
