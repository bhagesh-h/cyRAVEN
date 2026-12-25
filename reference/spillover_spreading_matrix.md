# Spillover spreading matrix from single-stain controls

The published measure (Nguyen et al. 2013). The control of fluorochrome
i is split into its positive population P and negative population N on
its primary detector. The spreading coefficient into detector j is

## Usage

``` r
spillover_spreading_matrix(
  stains,
  min_events = 200L,
  unstained = NULL,
  core_reference = NA_real_,
  k = 5L
)
```

## Arguments

- stains:

  named list of reads from
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md),
  compensated.

- min_events:

  fewest events each of P and N must hold. Default 200.

- unstained:

  name, in `stains`, of an unstained control, or NULL. It is not itself
  a row.

- core_reference:

  the samples' median log10 scatter-core area
  ([`scatter_core_table()`](https://bhagesh-h.github.io/cyRAVEN/reference/scatter_core_table.md));
  a control ten times tighter is called bead-like.

- k:

  scatter neighbours per positive; 0 skips the matching.

## Value

data.frame, one row per used control and receiving detector: `control`,
`source_detector`, `receiver_detector`, `n_positive`, `n_negative`,
`delta_median`, `spread_positive`, `spread_negative`, `ss`,
`ss_scatter_matched`, `spill`, `spill_se`, `spill_scatter_matched`,
`secondary_spill`, `secondary_ssi`; attribute `controls` holds one row
per control with its status, reason, warnings and particle type. NULL
when no control was read.

## Details

    SS_ij = sqrt(max(0, sigma(P, j)^2 - sigma(N, j)^2)) / sqrt(F(P, i) - F(N, i))

where sigma is the robust standard deviation (84.13th minus 50th
percentile) of the compensated values and F the median. Dividing by the
square root of the intensity difference removes the brightness of the
control, so the coefficient describes the pair of fluorochrome and
detector on this instrument and can be compared with published values
and between panels.

The primary detector of a control is the one where it is brightest: the
highest 99th percentile, less the 99th percentile of the unstained
control on that detector when one is given. The positive and negative
populations are divided at the density minimum on that detector, on an
arcsinh scale with cofactor 150, or at the median where there is no
minimum.

The controls are checked as in GateLab (`spilloverEstimate.ts`):

- refused with "no signal" when the positives are not above the
  negatives on the control's own detector;

- refused with "saturated" when the median of the positives is at 99% of
  the range of the detector or above; more than 1% of the positives
  there gives a warning;

- a warning when the median of another detector rises more than that of
  the primary one (`spill_scatter_matched` \> 1, or `spill` where no
  match was made).

`spill` is the median spillover coefficient and `spill_se` its standard
error, from 1.2533 robust SD / sqrt(n) for each median (GateLab).
`ss_scatter_matched` and `spill_scatter_matched` repeat both with
negatives matched to the positives on scatter
([`scatter_matched_negatives()`](https://bhagesh-h.github.io/cyRAVEN/reference/scatter_matched_negatives.md)).
With an unstained control, `secondary_spill` and `secondary_ssi` follow
AutoSpectral's calculate.ssi(): the 500 brightest positives above the
unstained 99th percentile on the primary detector against 500 unstained
events, SSI = delta median / (2 x MAD of the unstained).

## Examples

``` r
set.seed(1)
control <- function(dye, file) {
    bright <- ifelse(runif(2000) < 0.5, 20000, 0) * exp(rnorm(2000, 0, 0.3))
    ex <- cbind(
        rnorm(2000, 9e4, 5e3),
        rnorm(2000, 3e4, 3e3),
        rnorm(2000, 0, 50),
        rnorm(2000, 0, 50)
    )
    ex[, 2 + dye] <- ex[, 2 + dye] + bright
    # the other detector receives spreading, but no spillover
    ex[, 5 - dye] <- ex[, 5 - dye] + rnorm(2000, 0, sqrt(bright))
    colnames(ex) <- c("FSC-A", "SSC-A", "FITC-A", "PE-A")
    flowCore::write.FCS(flowCore::flowFrame(ex), file)
}
dir <- tempfile("controls")
dir.create(dir)
files <- file.path(dir, c("FITC.fcs", "PE.fcs"))
for (i in 1:2) {
    suppressWarnings(control(i, files[i]))
}
stains <- lapply(files, read_fcs_resolved)
names(stains) <- basename(files)
m <- spillover_spreading_matrix(stains)
m[, c("source_detector", "receiver_detector", "ss", "spill")]
#>   source_detector receiver_detector     ss      spill
#> 1          FITC.A              PE.A 1.0033 -1.859e-04
#> 2            PE.A            FITC.A 1.0458  7.498e-05
```
