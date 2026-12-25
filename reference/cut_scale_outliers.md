# Compare each sample's cut with the same cut in the other samples

A cut far from those of the other samples of the panel (robust z above
`z_max` against the median of the others, scaled by their MAD floored at
`mad_floor`) is a scale outlier. The other samples must number at least
`min_peers`: with two donors measured twice each, the median of the
other three is the other donor's cut, and the check only says that the
donors differ (on an open mass cytometry set it flagged all four CD66
cuts and a MIP1b cut at robust z 18.5).

## Usage

``` r
cut_scale_outliers(v, peer, min_peers = 4L, z_max = 3.5, mad_floor = 0.25)
```

## Arguments

- v:

  cuts, one per sample.

- peer:

  logical, which samples are peers (controls and samples that failed
  staining QC are judged but are not peers).

- min_peers:

  fewest other peer samples a sample is compared with. Default 4.

- z_max, mad_floor:

  see above. Defaults 3.5 and 0.25.

## Value

data.frame(peer_median, robust_z, scale_outlier, n_peers).

## Details

The robust z is the modified z-score of Iglewicz and Hoaglin (1993, How
to Detect and Handle Outliers, ASQC Quality Press):
[`stats::mad()`](https://rdrr.io/r/stats/mad.html) already scales the
MAD by 1.4826, so \|cut - median\| / mad equals their 0.6745 \|cut -
median\| / MAD, and 3.5 is the limit they recommend. The floor of 0.25
keeps peers that agree closely from flagging a cut that differs only by
its own sampling error: on the final runs of the open data, the peers'
MAD was under 0.25 in 63% of 193 panel-marker sets with five or more
samples, and with the floor a cut is flagged only beyond 3.5 x 0.25 =
0.875 units, the 99th percentile of the standard uncertainty of a single
cut (0.88; median 0.12, 3,689 cuts in `threshold_uncertainty.csv`).
