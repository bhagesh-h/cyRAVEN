# Marker shifts of each group against the reference, per subcluster

The table behind the figure, with the occupancy of each subcluster and
the intensity of each marker in it.

## Usage

``` r
stats_subcluster_shifts(
  cells,
  markers,
  subcluster,
  group_col = "cohort",
  reference = NULL,
  min_cells = 20L
)
```

## Arguments

- cells:

  Embedded cell table: one row per cell, carrying `umap_1`/`umap_2`,
  `sample_id`, `population_label` and one column per marker.

- markers:

  Character vector of marker names to use.

- subcluster:

  Integer vector of subcluster assignments, one per cell.

- group_col:

  Name of the column holding the biological grouping (cohort). Default
  `"cohort"`.

- reference:

  The group every other group is compared against.

- min_cells:

  Minimum cells a sample must contribute before it is used. Default
  `20L`.

## Value

a data.frame with one row per population, subcluster, marker and group
compared with the reference: the occupancy of the subcluster and the
median of the marker in both groups, their differences and Cliff's
delta, sorted by the size of Cliff's delta. `NULL` when nothing could be
compared.

## Details

The effect size is the difference of the medians in transformed units
and Cliff's delta, which is rank-based and lies between -1 and 1, so
single outliers have little influence.

## Examples

``` r
set.seed(1)
x <- example_cohort()
markers <- c("CD3", "CD4", "CD8", "CD38")
sub <- subcluster_by_reference(
    x$cells,
    markers,
    reference = "control",
    k = 2
)
head(stats_subcluster_shifts(x$cells, markers, sub, reference = "control"))
#>     population subcluster marker   study n_reference n_study
#> 37 Other CD45+          b    CD3 patient         299     400
#> 5      B cells          b    CD3 patient         415     457
#> 36 Other CD45+          a   CD38 patient         316     422
#> 38 Other CD45+          b    CD4 patient         299     400
#> 35 Other CD45+          a    CD8 patient         316     422
#> 19 CD8 T cells          a    CD8 patient         289     915
#>    occupancy_pct_reference occupancy_pct_study occupancy_pct_delta
#> 37                  48.618              48.662               0.044
#> 5                   46.682              47.113               0.432
#> 36                  51.382              51.338              -0.044
#> 38                  48.618              48.662               0.044
#> 35                  51.382              51.338              -0.044
#> 19                  24.409              60.039              35.631
#>    median_reference median_study median_delta cliffs_delta
#> 37          -0.2922      -0.2406       0.0516       0.0786
#> 5           -0.2486      -0.1901       0.0585       0.0756
#> 36           0.1481       0.1323      -0.0158      -0.0524
#> 38           0.2824       0.2828       0.0004      -0.0511
#> 35           0.0876       0.0084      -0.0792      -0.0507
#> 19           4.6109       4.5859      -0.0250      -0.0505
```
