# Samples whose live share stands apart from the rest of their panel

A live gate can resolve a valid minimum and still be in the wrong place:
where a viability dye shows a dim mode of damaged cells between the live
and the dead ones, a cut above the dim mode calls the damaged cells
live, and nothing about that sample alone says so. Its live share then
differs from the other samples stained with the same panel, which is
what this checks. A real difference in viability gives the same flag, so
it is a flag for the dye's plot, not a correction.

## Usage

``` r
live_share_outliers(
  live,
  panel = rep("all", length(live)),
  tissue = NULL,
  max_diff = 15
)
```

## Arguments

- live:

  live share of singlets per sample, percent (NA where no gate).

- panel:

  panel per sample; samples are compared within a panel.

- tissue:

  tissue per sample, or NULL; with it, samples are compared within a
  panel and a tissue.

- max_diff:

  points of difference from the group's median beyond which a sample is
  flagged. Default 15.

## Value

logical per sample; NA where there is no value or the group has fewer
than three samples with one.

## Details

Samples are compared within a panel and a tissue. Digests of lung, brain
and gut hold more dead cells than blood or spleen: on an open mouse data
set the spleens were 90% live against 58-85% for lungs and 65-70% for
brains recorded with them, and compared across tissues all four spleens
were flagged.

The default of 15 points was set on the error this check is for: the cut
above the damaged cells put one well of an open ICS set 23 points away
(91% live against 68%), where the correct wells were within 0.7. Within
one panel and tissue, the blood, PBMC and organoid sets of the open data
lay within 1.6 points of their median. Tissue digests vary more: of four
mouse lungs one lay 15.1 points from their median and is flagged, a real
difference in viability as far as the data show.
