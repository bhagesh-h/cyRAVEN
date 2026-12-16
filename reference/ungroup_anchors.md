# Take the anchors out of the study groups

The explore module tests its clusters without reading the declared run's
verdicts, so the group is what keeps an anchor out of those tests.

## Usage

``` r
ungroup_anchors(group_of, smap)
```

## Arguments

- group_of:

  named group per sample, or NULL.

- smap:

  the sample sheet.

## Value

`group_of` with NA for every anchor.
