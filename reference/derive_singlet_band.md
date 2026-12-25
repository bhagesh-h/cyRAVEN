# Derive the singlet gate from the FSC height-to-area ridge

For single cells pulse height and area rise together. Their ratio
depends on the instrument and the gain (0.56 on one cytometer), so the
gate is centred on the measured median and its width is a multiple of
the MAD, which the tail of doublets hardly affects.

## Usage

``` r
derive_singlet_band(ex, sc, parent_mask, k = 3)
```

## Arguments

- ex:

  Numeric expression matrix, events x channels.

- sc:

  The sc.

- parent_mask:

  The parent mask.

- k:

  Width of the band below the ridge, in MADs. Default `3`.

## Value

a list with the bounds `lo` and `hi`, the height-to-area `ratio` of each
event and the logical `mask` of the singlets; also `median` and `mad` of
the ratio and `skipped`, which is `TRUE` when the file does not allow
the gate.

## Details

The gate has a lower bound only. Two cells that pass together give about
twice the area and much less than twice the height, so a doublet has a
low ratio (Wersto et al. 2001). The same study shows that estimates from
the pulse shape differ for cells that are not round, so some doublets
remain.

Side scatter is not used for a second step. The gate of SSC-H against
SSC-A is common in manual gating (Cossarizza et al. 2019). With the same
rule it removed 3.8% of the low-scatter cells and 0.7% of the
granulocytes on 21 whole-blood files with manual gates, because the
ratio is noisy where little light is scattered.
