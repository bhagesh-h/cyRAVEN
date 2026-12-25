# Are the events below a scatter cut debris?

Debris carries neither CD45 nor a lineage marker, so the events below
the cut are compared with those above.

## Usage

``` r
scatter_debris_test(
  lf,
  v,
  cd45 = NULL,
  lineage = NULL,
  min_share = 0.125,
  min_ratio = 0.8,
  max_events = 20000L,
  cd45_on_scale = FALSE
)
```

## Arguments

- lf:

  log10 FSC-A of every event.

- v:

  the cut on that scale.

- cd45:

  CD45 of every event, or NULL.

- lineage:

  matrix of lineage-marker values of every event, or NULL, preferably on
  the analysis scale (the density minima are found on it).

- min_share:

  CD45 only: below this share the events below are debris. Default
  0.125, in the gap between debris below a valley (0.0004-0.019, 31
  files) and cells below a cut (0.14-0.50, 102 files) on the open data
  and a PBMC cohort.

- min_ratio:

  lineage markers, and CD45 on the analysis scale: the events below are
  debris when their stained share is below this fraction of the share
  above. Default 0.8. Spreading makes some debris look stained, so its
  share is not zero: in open bone-marrow organoid files the ratio was
  0.54 to 0.65 for debris, and in eleven other open data sets 0.91 to
  1.00 for cells. The markers must cover the cells: if more than about a
  fifth of the cells below the cut carry none of them, they are read as
  debris.

- max_events:

  events used to place each marker's cut. Default 20000.

- cd45_on_scale:

  whether `cd45` is on the analysis scale. Only then is its stained
  share compared (`min_ratio`); the median test does not depend on the
  scale. Default `FALSE`.

## Value

list(debris = TRUE, FALSE or NA when nothing can be tested, share,
signal, below, above): for CD45 `share` is the share of events below the
cut that exceed the median of those above; for the lineage markers it is
the stained share below over the stained share above, and
`below`/`above` are the two stained shares. `signal` says what was
compared.

## Details

With CD45 in the panel: if both groups were the same cells, half of the
events below would exceed the median of those above, and fewer than
`min_share` means debris. Smaller cells also carry less CD45, so where
CD45 is on the analysis scale the stained shares are compared too, and
the events below are debris only when both tests say so. In two open
spleen files 87% of the events below the cut were CD45+, against 95%
above, although few reached the median of the larger cells.

Without CD45, each lineage marker is cut at its lowest density minimum,
or with a tail gate where there is none. An event counts as stained when
it is above the cut of at least one marker. The events below are debris
when their stained share is less than `min_ratio` times the share above.
The average over the markers is not used, because monocytes are bright
in many channels and lymphocytes would then look like debris.
