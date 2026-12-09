# Spillover spreading matrix from single-stain controls

The published measure (Nguyen et al. 2013): for a single-stain control
of fluorochrome i, split into its positive population P and negative
population N on its primary detector, the spreading coefficient into
detector j is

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
percentile) of the compensated values and F the median. The square root
of the intensity difference normalises out how bright the control was,
so the coefficient is a property of the fluorochrome-detector pair on
this instrument, comparable with published values and between panels.

The primary detector of each control is the one where it is brightest
(the highest 99th percentile, less the unstained control's 99th
percentile on that detector when one is given, so that autofluorescence
cancels); the positive and negative populations are split at the density
minimum on that detector, on an arcsinh scale with cofactor 150, or at
the median where none is found.

CHECKS OF THE CONTROL ITSELF, as GateLab's spilloverEstimate.ts makes
them. A control is refused, with the reason, when its positives are not
above its negatives on its own detector ("no signal") or their median is
at 99% of the detector's range or above ("saturated"); more than 1% of
positives there is a warning. A receiver whose median rises more than
the primary's (`spill_scatter_matched` \> 1, or `spill` where no match
was made) is a warning that the control is brighter elsewhere than on
the detector taken as its own. `spill` is the median spillover
coefficient and `spill_se` its standard error, from 1.2533 robust SD /
sqrt(n) for each median (GateLab). `ss_scatter_matched` and
`spill_scatter_matched` repeat both with negatives matched to the
positives on scatter
([`scatter_matched_negatives()`](https://bhagesh-h.github.io/cyRAVEN/reference/scatter_matched_negatives.md)).
With an unstained control, `secondary_spill` and `secondary_ssi` are
AutoSpectral's calculate.ssi(): positives above the unstained 99th
percentile on the primary detector (the 500 brightest), against 500
unstained events, SSI = delta median / (2 x MAD of the unstained).
