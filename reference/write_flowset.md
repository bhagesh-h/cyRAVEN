# Write a flowSet as FCS files

Write a flowSet as FCS files

## Usage

``` r
write_flowset(fs, dir)
```

## Arguments

- fs:

  a `flowSet` with untransformed values.

- dir:

  folder to write into.

## Value

A list with `dir` and `samples`, a data frame with the file name, the
sample name and the phenotype data of the `flowSet`.
