# Inclusion probabilities proportional to a weight, for a fixed sample size

pi_i = min(1, c w_i), with c chosen so the pi sum to `n` (cells whose
weight would exceed 1 are taken with certainty and c is re-solved on the
rest). The design of probability-proportional-to-size sampling.

## Usage

``` r
pps_inclusion(w, n)
```

## Arguments

- w:

  non-negative weights.

- n:

  sample size.

## Value

inclusion probabilities, summing to `n`.
