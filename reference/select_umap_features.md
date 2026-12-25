# Choose the markers that define the embedding space

Returns the markers used as UMAP input. Left out are scatter channels
(cell size and granularity), the viability dye (technical variation),
height and width channels (duplicates of area) and time.

## Usage

``` r
select_umap_features(
  marker_cols,
  prefer = NULL,
  exclude = NULL,
  lineage_only = TRUE
)
```

## Arguments

- marker_cols:

  named integer vector: marker symbol -\> column index (AREA channels
  only, as produced by the reading module).

- prefer:

  character vector of preferred lineage markers; those present are used.
  If none of them are present, falls back to all eligible markers.

- exclude:

  character vector of marker symbols to drop unconditionally (e.g. the
  detected viability marker).

- lineage_only:

  logical; if FALSE, every eligible marker is used.

## Value

character vector of marker symbols, in stable sorted order.

## Examples

``` r
select_umap_features(
    c(CD3 = 1, CD4 = 2, CD8 = 3, Viability = 4),
    prefer = c("CD3", "CD4", "CD8"),
    exclude = "Viability"
)
#> [1] "CD3" "CD4" "CD8"
```
