# Every gated event's labels, without an embedding

One row per CD45+ event of every sample: its sample, its number in the
FCS file (`file_event`, the same numbering `cells_umap.csv` and
`--external-labels` use), its exclusive label, and one 0/1 column per
population. Written gzipped. Before this, a label for every gated event
was available only by embedding every cell (`--no-equalise` with very
large caps), which forces a UMAP of a million cells.

## Usage

``` r
write_cell_labels(pops, gates, reads, path)
```

## Arguments

- pops:

  per-sample scoring results.

- gates:

  per-sample gate objects.

- reads:

  per-sample read results (for `file_event`).

- path:

  output path, `.csv.gz`.

## Value

the number of rows written, invisibly.
