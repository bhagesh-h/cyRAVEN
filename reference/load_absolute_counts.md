# Load, normalize, parse and sample-match an –absolute-counts input

Load, normalize, parse and sample-match an –absolute-counts input

## Usage

``` r
load_absolute_counts(path, smap, outdir)
```

## Arguments

- path:

  File path.

- smap:

  Sample map joining sample_id to patient_id.

- outdir:

  Directory to write outputs to.

## Value

data.frame(sample_id, sample_raw, population, cells_per_ul) or NULL

## Examples

``` r
file <- tempfile(fileext = ".csv")
writeLines(
    c("in 1 uL blood,CD4 T cells,B cells", "D01,812,240", "D02,455,198"),
    file
)
smap <- data.frame(
    file = c("S01.fcs", "S02.fcs"),
    sample_id = c("S01", "S02"),
    patient_id = c("D01", "D02")
)
out <- tempfile("counts")
dir.create(out)
load_absolute_counts(file, smap, out)
#> [12:20:55]   --absolute-counts: normalized file1b1d1604f9e6.csv -> /tmp/RtmpBfYHbu/counts1b1df070603/absolute_counts_raw.csv
#> [12:20:55]   --absolute-counts: 2 sample(s), 2 population(s) matched
#>   sample_raw  population cells_per_ul sample_id
#> 1        D01 CD4 T cells          812       S01
#> 2        D01     B cells          240       S01
#> 3        D02 CD4 T cells          455       S02
#> 4        D02     B cells          198       S02
```
