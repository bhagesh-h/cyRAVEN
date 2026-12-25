# Load, normalize, parse and sample-match a –total-counts input

Load, normalize, parse and sample-match a –total-counts input

## Usage

``` r
load_total_counts(path, smap, outdir)
```

## Arguments

- path:

  File path.

- smap:

  Sample map joining sample_id to patient_id.

- outdir:

  Directory to write outputs to.

## Value

data.frame(sample_id, patient_raw, timepoint, total_cells), or NULL

## Examples

``` r
file <- tempfile(fileext = ".csv")
writeLines(c("Patient,PBMC count x 10^6", "D01,15", "D02,9.5"), file)
smap <- data.frame(sample_id = c("S01", "S02"), patient_id = c("D01", "D02"))
out <- tempfile("counts")
dir.create(out)
load_total_counts(file, smap, out)
#> [12:20:56]   --total-counts: normalized file1b1d5fbfd293.csv -> /tmp/RtmpBfYHbu/counts1b1d607a9f22/total_counts_raw.csv
#> [12:20:56]   --total-counts: header 'PBMC count x 10^6' -> multiplying by 10^6
#> [12:20:56]   --total-counts: 2 acquisition(s) carry a total cell count (median 12,250,000 cells)
#>   patient_raw timepoint total_cells sample_id
#> 1         D01      <NA>     1.5e+07       S01
#> 2         D02      <NA>     9.5e+06       S02
```
