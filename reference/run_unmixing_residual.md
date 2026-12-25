# Unmixing residuals of every sample with a raw file

Unmixing residuals of every sample with a raw file

## Usage

``` r
run_unmixing_residual(paths, raw_dir, max_events = 50000L)
```

## Arguments

- paths:

  named unmixed files, by sample id

- raw_dir:

  directory of the raw files, searched with its subdirectories

- max_events:

  see
  [`unmixing_residual()`](https://bhagesh-h.github.io/cyRAVEN/reference/unmixing_residual.md)

## Value

list(samples, dyes, residual_spectra). `samples` has one row per file
with the raw file found, the status and `matrix_id`, equal where the
recovered spectra agree within 1% of the peak in every detector

## Examples

``` r
set.seed(1)
# a raw file of twelve detectors and the file unmixed from it
spectrum <- function(peak) exp(-(1:12 - peak)^2 / 4)
ref <- rbind(spectrum(3), spectrum(6), spectrum(10))
amount <- matrix(rexp(6000, 1 / 20000) * rbinom(6000, 1, 0.4), ncol = 3)
raw <- amount %*% ref + rnorm(2000 * 12, sd = 60)
colnames(raw) <- paste0("CH", 1:12, "-A")
unmixed <- raw %*% t(ref) %*% solve(ref %*% t(ref))
colnames(unmixed) <- c("dye1-A", "dye2-A", "dye3-A")
dir <- tempfile("raw")
dir.create(dir)
time <- cumsum(rexp(2000))
write_fcs <- function(m, file) {
    suppressWarnings(
        flowCore::write.FCS(flowCore::flowFrame(cbind(m, Time = time)), file)
    )
}
write_fcs(raw, file.path(dir, "raw_S01.fcs"))
#> [1] "/tmp/RtmpBfYHbu/raw1b1d1cc20d5b/raw_S01.fcs"
file <- write_fcs(unmixed, tempfile(fileext = ".fcs"))
r <- run_unmixing_residual(c(S01 = file), dir)
r$samples
#>   sample_id    raw_file   status n_events n_detectors n_channels linear_error
#> 1       S01 raw_S01.fcs computed     2000          12          3     3.43e-08
#>   rmse_median rmse_p99 residual_pct_median pc1_share pc1_detector matrix_id
#> 1       50.08    81.64                0.75     0.124       CH12-A         1
```
