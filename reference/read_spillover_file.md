# Read a spillover matrix from a CSV file

The layout FlowJo and AutoSpill export and the `$SPILLOVER` keyword
encodes: a square matrix whose columns are the detectors, row i giving
the fraction of detector i's fluorochrome seen in each detector, with
ones on the diagonal. A first column holding the row names is accepted
and dropped.

## Usage

``` r
read_spillover_file(path, platform = "fluorescence")
```

## Arguments

- path:

  CSV path, or NULL.

- platform:

  `"fluorescence"` or `"mass"`.

## Value

numeric matrix with detector column names, or NULL when `path` is NULL
or empty.

## Details

For mass cytometry the first column must hold the source channels. Fewer
rows than columns are accepted there, as `CATALYST::computeSpillmat()`
gives them: a channel without a row received signal but was no single
stain, and is taken to spill nothing.

## Examples

``` r
file <- tempfile(fileext = ".csv")
write.csv(
    data.frame(
        "FITC-A" = c(1, 0.02),
        "PE-A" = c(0.15, 1),
        check.names = FALSE
    ),
    file,
    row.names = FALSE
)
read_spillover_file(file)
#>      FITC-A PE-A
#> [1,]   1.00 0.15
#> [2,]   0.02 1.00
```
