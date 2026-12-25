# Apply the spillover matrix if one is present

`$SPILLOVER` is the only standard keyword for a compensation matrix (FCS
3.1, Spidlen et al. 2010). A file without it is unmixed, already
compensated, or was never compensated, and the status is reported as
unknown. FCS 3.2 files can state it for each parameter in `$PnTYPE`
("Unmixed_Fluorescence"), and AutoSpectral writes the keyword
`UNMIXINGMETHOD`; both are read.

## Usage

``` r
maybe_compensate(
  ff_exprs,
  keywords,
  external = NULL,
  platform = "fluorescence"
)
```

## Arguments

- ff_exprs:

  The ff exprs.

- keywords:

  FCS keyword list.

- external:

  A spillover matrix from
  [`read_spillover_file()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_spillover_file.md),
  or NULL.

- platform:

  `"fluorescence"` or `"mass"`.

## Value

`ff_exprs`, compensated where a matrix applied, with attribute
`compensation` stating what was done and, where a usable matrix was
found, attribute `spillover` holding it for the detectors present.

## Details

`external`, from `--spillover`, replaces the matrix of every file, for
example with one computed from single-stain controls in AutoSpill or in
the acquisition software.

## Examples

``` r
true <- cbind("FITC-A" = c(1000, 0, 5000), "PE-A" = c(0, 3000, 200))
spill <- matrix(
    c(1, 0.02, 0.15, 1),
    2,
    dimnames = list(NULL, colnames(true))
)
measured <- true %*% spill
colnames(measured) <- colnames(true)
result <- maybe_compensate(measured, keywords = list(), external = spill)
#> [12:21:06]   applying supplied matrix (--spillover) (2 channels)
round(result[, 1:2])
#>      FITC-A PE-A
#> [1,]   1000    0
#> [2,]      0 3000
#> [3,]   5000  200
attr(result, "compensation")
#> [1] "compensated, supplied matrix (--spillover)"
```
