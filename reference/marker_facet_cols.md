# Categorical columns worth splitting a per-marker UMAP by

A cohort usually has several categories of interest, such as timepoint,
phenotype and sex, so all of them are used and not only
`--group-column`.

## Usage

``` r
marker_facet_cols(
  cells,
  feature_cols = character(0),
  max_levels = 8L,
  max_cols = 4L
)
```

## Arguments

- cells:

  Embedded cell table.

- feature_cols:

  Marker columns, excluded from consideration.

- max_levels:

  Most distinct values a column may have and still be split by.

- max_cols:

  The largest number of categories to draw. The ones left out are
  returned in the `skipped` attribute.

## Value

Character vector of column names, with a `skipped` attribute.

## Details

Left out are numeric columns (an age would give one facet per value),
identifiers (`sample_id`, `patient_id`, `file`), and columns with more
than `max_levels` levels, whose facets would be too narrow to read.
