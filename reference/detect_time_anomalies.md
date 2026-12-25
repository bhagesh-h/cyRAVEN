# Flag acquisition intervals whose rate or signal departs from the file

The signal of a channel in an interval is the mean rank of its values
among all values of the file, from 0 to 1. Unlike the median, it changes
little by chance where about half of the events carry the marker.

## Usage

``` r
detect_time_anomalies(
  time,
  mat,
  n_bins = 40L,
  mad_k = 5,
  min_events_per_bin = 50L
)
```

## Arguments

- time:

  numeric acquisition time per event, in the file's own units

- mat:

  matrix of channel values on the analysis scale, one column per
  channel, same number of rows as `time`

- n_bins:

  number of equal-width time intervals

- mad_k:

  robust z above which a bin is flagged

- min_events_per_bin:

  bins holding fewer events than this are not judged on their channels,
  because a few events say little; they are still judged on their rate

## Value

list(bins = data.frame, flagged = logical per event, reason)

## Examples

``` r
set.seed(1)
time <- sort(runif(20000, 0, 100))
signal <- cbind(CD3 = rnorm(20000, 2, 0.3))
bad <- time > 50 & time < 60
signal[bad, ] <- signal[bad, ] + 1.5
r <- detect_time_anomalies(time, signal)
r$reason
#> [1] NA
range(time[r$flagged])
#> [1] 50.00201 59.99276
```
