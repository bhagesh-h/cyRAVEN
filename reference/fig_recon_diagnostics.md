# Scatter gate and main marker densities of every sample

Three rows across all input files:

## Usage

``` r
fig_recon_diagnostics(
  recon,
  outfile,
  max_points = 40000L,
  dpi = 300,
  dens_markers = NULL,
  colors = fcs_colors(),
  scale_label = "asinh intensity"
)
```

## Arguments

- recon:

  list of per-file diagnostic records, each a list with: sample_id,
  panel, fsc_log10, ssc_log10 (numeric vectors, may be subsampled), cd45
  (asinh vector or NULL), gate (list with fsc_lo/fsc_hi/ssc_lo/ssc_hi),
  cd45_threshold (numeric or NA), marker_densities (named list of asinh
  vectors within the CD45+ parent), verdict (character, from staining
  QC).

- outfile:

  Path to write the figure to.

- max_points:

  The max points. Default `40000L`.

- dpi:

  Resolution in dots per inch. May be reduced automatically to respect
  the raster ceiling; see
  [`safe_ggsave()`](https://bhagesh-h.github.io/cyRAVEN/reference/safe_ggsave.md).
  Default `300`.

- dens_markers:

  The dens markers.

- colors:

  Named list of colours; defaults to the package palette. See
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).
  Default
  [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md).

- scale_label:

  Name of the scale the intensities are on, the run's `transform$label`
  ("asinh intensity", "logicle intensity"). Default `"asinh intensity"`.

## Value

the composed patchwork object (also written to `outfile`).

## Details

- log10 FSC-A against log10 SSC-A with the leukocyte gate;

- CD45 (transformed) against log10 SSC-A with the CD45 cut;

- the densities of the lineage markers within the CD45+ parent.

Check this figure before using any result. It shows three common faults:
debris gated as leukocytes (a dense group at low FSC with background
CD45), a CD45 cut in the wrong place, and files that are unstained or
whose staining failed (marker densities with a single background peak).

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 2)
out <- tempfile(fileext = ".png")
p <- fig_recon_diagnostics(x$recon, out, dpi = 100)
#> [fig] wrote /tmp/RtmpBfYHbu/file1b1d34f709fc.png (2 sample(s))
file.exists(out)
#> [1] TRUE
```
