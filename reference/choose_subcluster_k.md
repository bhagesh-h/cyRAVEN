# Choose k per population from the reference group's cells

Choose k per population from the reference group's cells

## Usage

``` r
choose_subcluster_k(
  cells,
  markers,
  group_col = "cohort",
  reference = NULL,
  k_range = 2:5,
  min_ref = 150L,
  seed = 42L
)
```

## Arguments

- cells:

  Embedded cell table: one row per cell, carrying `umap_1`/`umap_2`,
  `sample_id`, `population_label` and one column per marker.

- markers:

  Character vector of marker names to use.

- group_col:

  Name of the column holding the biological grouping (cohort). Default
  `"cohort"`.

- reference:

  The group every other group is compared against.

- k_range:

  Candidate values of k to score. Default `2:5`.

- min_ref:

  Minimum reference-group cells required to fit. Default `150L`.

- seed:

  Random seed. The RNG stream is restored afterwards, so this cannot
  perturb later sampling. Default `42L`.

## Value

list(k = named integer population -\> k, curve = data.frame of scores)

## Examples

``` r
set.seed(1)
x <- example_cohort()
choose_subcluster_k(
    x$cells,
    c("CD3", "CD4", "CD8", "CD38"),
    reference = "control",
    k_range = 2:3
)
#> $k
#>     B cells CD4 T cells CD8 T cells   Monocytes Other CD45+ 
#>           3           2           2           2           2 
#> 
#> $curve
#>     population k mean_silhouette chosen n_reference_cells
#> 1      B cells 2          0.1728  FALSE               889
#> 2      B cells 3          0.1735   TRUE               889
#> 3  CD4 T cells 2          0.2109   TRUE              2297
#> 4  CD4 T cells 3          0.2100  FALSE              2297
#> 5  CD8 T cells 2          0.7195   TRUE              1184
#> 6  CD8 T cells 3          0.3470  FALSE              1184
#> 7    Monocytes 2          0.1691   TRUE              1452
#> 8    Monocytes 3          0.1660  FALSE              1452
#> 9  Other CD45+ 2          0.1807   TRUE               615
#> 10 Other CD45+ 3          0.1772  FALSE               615
#> 
```
