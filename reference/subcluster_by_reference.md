# Split clusters into subclusters defined on the reference group

k-means is fitted to the cells of the reference group only, and the
cells of all groups are assigned to the nearest centroid. If all cells
were clustered together, the other groups would influence the boundaries
they are then compared on.

## Usage

``` r
subcluster_by_reference(
  cells,
  markers,
  group_col = "cohort",
  reference = NULL,
  k = 3L,
  min_ref = 150L,
  min_cell = 20L,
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

  the group whose cells define the subclusters (e.g. controls)

- k:

  maximum subclusters per cluster; reduced when the reference is small

- min_ref:

  Minimum reference-group cells required to fit. Default `150L`.

- min_cell:

  Minimum cells a population must have before it is split. Default
  `20L`.

- seed:

  Random seed. The RNG stream is restored afterwards, so this cannot
  perturb later sampling. Default `42L`.

## Value

integer vector, one subcluster id per row of `cells`

## Details

A group can then differ from the reference in two ways, and the figure
and the table report both:

- occupancy: a subcluster holds a different share of the cells of the
  cluster;

- intensity: the cells in a subcluster express a marker differently.

A cluster with too few reference cells is not divided (subcluster 1).

## Examples

``` r
set.seed(1)
x <- example_cohort()
sub <- subcluster_by_reference(
    x$cells,
    c("CD3", "CD4", "CD8", "CD38"),
    reference = "control",
    k = 2
)
table(x$cells$population_label, sub)
#>              sub
#>                  1    2
#>   B cells      987  872
#>   CD4 T cells 1785 1762
#>   CD8 T cells 1204 1504
#>   Monocytes   1638 1730
#>   Other CD45+  738  699
```
