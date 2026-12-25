# Count the events below a channel's lower limit, by flowAI's rule

flowAI removes "outliers in the lower limit" of the dynamic range
(Monaco et al. 2016): among the negative values of a channel, those at
or below their median minus 3.5 \*
[`mad()`](https://rdrr.io/r/stats/mad.html) / 0.6745, which is 5.2
robust SDs. PeacoQC's `RemoveMargins()` removes events at the minimum of
the channel instead (Emmaneel et al. 2022).

## Usage

``` r
lower_limit_outliers(ex, cols)
```

## Arguments

- ex:

  Expression matrix, after compensation.

- cols:

  Column indices judged: the marker channels. Scatter is not, as flowAI
  excludes it by default.

## Value

named integer, events at or below the limit per channel with any, with
attribute `events`, the number of distinct events (one event can be
below the limit in several channels, as flowAI's total_UNIQUE counts).

## Details

The events are counted here and not removed. In compensated data the
most negative values are mostly spreading from cells that are bright in
another channel. In a simulation with 10% of such cells, removing the
events took that population from 10.0% to 8.1%. A high count can also
come from a fault of the electronic baseline and should be looked at.
