# Off-diagonal summary of a spillover matrix

Row i, column j is the fraction of detector i's fluorochrome seen in
detector j (FCS 3.1, `$SPILLOVER`).

## Usage

``` r
spillover_matrix_summary(m)
```

## Arguments

- m:

  square matrix with detector column names

## Value

list of the largest coefficient and its pair, how many coefficients are
negative or above 1, and the 2-norm condition number
