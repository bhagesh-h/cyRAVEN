# Cross-tabulate unsupervised clusters against gate labels

A population is judged together with the populations nested in it. The
single label per cell goes to the most specific population, so a parent
label such as "T cells" keeps only the cells that none of its children
took, and that remainder cannot hold most of any cluster. The share of a
cluster a population captures is therefore counted over its whole
subtree and its siblings' subtrees (populations under the same parent):
a cluster shared by naive and memory B cells is not split by a gate. A
population told apart by a marker the clustering did not use cannot form
a cluster of its own and is reported as not testable; its nearest
ancestor is judged instead, in that ancestor's own row.

## Usage

``` r
cluster_gate_agreement(
  cells,
  cluster,
  other_pattern = "^Other|unclassified",
  spec = NULL,
  cluster_markers = NULL
)
```

## Arguments

- cells:

  embedding cell table with population_label

- cluster:

  integer vector from run_unsupervised_clusters()

- other_pattern:

  regex identifying the catch-all label

- spec:

  resolved population specification, or NULL. Nesting is read from it: B
  is nested in A when B carries every condition of A.

- cluster_markers:

  the markers the clustering used, or NULL.

## Value

list(per_cluster, per_population)

## Examples

``` r
set.seed(1)
x <- example_cohort()
cluster <- kmeans(
    x$cells[, c("CD3", "CD4", "CD8", "CD19", "CD14")],
    6
)$cluster
a <- cluster_gate_agreement(x$cells, cluster)
a$per_cluster
#>   cluster n_cells pct_of_all_cells dominant_gate_label purity_pct second_label
#> 2       2    3547            27.46         CD4 T cells        100      B cells
#> 3       3    3368            26.07           Monocytes        100      B cells
#> 6       6    1859            14.39             B cells        100  CD4 T cells
#> 4       4    1437            11.12         Other CD45+        100      B cells
#> 5       5    1378            10.67         CD8 T cells        100      B cells
#> 1       1    1330            10.29         CD8 T cells        100      B cells
#>   second_pct n_labels_present pct_of_that_label_captured
#> 2          0                1                      100.0
#> 3          0                1                      100.0
#> 6          0                1                      100.0
#> 4          0                1                      100.0
#> 5          0                1                       50.9
#> 1          0                1                       49.1
#>                                                             interpretation
#> 2                                           clean - cluster and gate agree
#> 3                                           clean - cluster and gate agree
#> 6                                           clean - cluster and gate agree
#> 4 UNDESCRIBED POPULATION - the gate spec has no definition for these cells
#> 5                                           clean - cluster and gate agree
#> 1                                           clean - cluster and gate agree
a$per_population
#>    population n_cells n_nested_populations dominant_cluster
#> 2 CD4 T cells    3547                    0                2
#> 4   Monocytes    3368                    0                3
#> 3 CD8 T cells    2708                    0                5
#> 1     B cells    1859                    0                6
#> 5 Other CD45+    1437                    0                4
#>   pct_in_dominant_cluster effective_n_clusters dominant_cluster_total_cells
#> 2                   100.0                    1                         3547
#> 4                   100.0                    1                         3368
#> 3                    50.9                    2                         1378
#> 1                   100.0                    1                         1859
#> 5                   100.0                    1                         1437
#>   pct_of_dominant_cluster_captured pct_captured_with_siblings
#> 2                              100                        100
#> 4                              100                        100
#> 3                              100                        100
#> 1                              100                        100
#> 5                              100                        100
#>                                                       interpretation
#> 2                                                           coherent
#> 4                                                           coherent
#> 3                                                           coherent
#> 1                                                           coherent
#> 5 not a definition - the cells no definition took, or that two claim
```
