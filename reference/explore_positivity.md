# Fraction of each cluster's cells positive for each marker

Each cell is judged against the threshold of its own sample, so samples
with bright and dim staining are not compared with one common cut. Where
a sample has no threshold for a marker, the pooled median per cluster is
used.

## Usage

``` r
explore_positivity(X, cluster, sample_id, thr_by_sample = list())
```

## Arguments

- X:

  Transformed matrix, cells x features.

- cluster:

  Integer cluster per cell.

- sample_id:

  Character sample id per cell.

- thr_by_sample:

  Named list: sample id -\> named numeric vector of thresholds on the
  transformed scale. May be empty.

## Value

Numeric matrix, clusters x features, values in `[0, 1]`, with attribute
"source" naming how each feature was called.
