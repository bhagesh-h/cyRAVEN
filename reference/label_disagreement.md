# Where a model trained on the other donors disagrees with a cell's label

For each donor in turn, a k-nearest-neighbour classifier is trained on
the labelled cells of all other donors and gives this donor's cells a
label. The two are then compared, per label.

## Usage

``` r
label_disagreement(
  cells,
  features,
  donor,
  k = 15L,
  prob = 0.8,
  max_cells = 20000L,
  min_train = 100L,
  min_donors = 3L,
  min_cells = 20L,
  cores = 1L,
  seed = 42L
)
```

## Arguments

- cells:

  cell table carrying `external_label` and the marker columns

- features:

  marker columns the model uses

- donor:

  one entry per row of `cells`: the person, not the sample, when a
  person has several samples

- k:

  neighbours that vote

- prob:

  a cell counts as disagreeing when another label's probability is above
  this

- max_cells:

  ceiling on training cells per donor left out, and on the cells of that
  donor that are scored (drawn at random)

- min_train:

  smallest number of training cells for a label to be assessed

- min_donors:

  refuse below this many donors

- min_cells:

  smallest number of a donor's cells for that donor to count in the
  medians and worst values

- cores:

  donors run at once, by forking

- seed:

  seed for the draws

## Value

list(summary, per_donor), or NULL. Shares are fractions from 0 to 1.

## Details

Training cells are drawn per label, with at least `min_train` where a
label has that many, so that a rare one is represented. Each neighbour's
vote is weighted by how many cells it stands for, which brings the
shares back to those of the full data. A label's probability is its
share of the weighted votes. The markers are centred and scaled by the
training cells' mean and standard deviation.

A disagreement is a question, not an error: a shifted stain in one
donor, a biological difference, or a label defined by something outside
`features` (scatter, for example) gives one as well.

## Examples

``` r
set.seed(1)
x <- example_cohort()
features <- c("CD3", "CD4", "CD8", "CD19", "CD14")
# give 50 B cells of donor D01 a wrong label
i <- which(
    x$cells$patient_id == "D01" & x$cells$population_label == "B cells"
)[1:50]
x$cells$external_label <- x$cells$population_label
x$cells$external_label[i] <- "Monocytes"
d <- label_disagreement(x$cells, features, donor = x$cells$patient_id)
d$summary
#>         label n_donors n_cells share_disagree share_disagree_median
#> 1   Monocytes        8    3418         0.0146                     0
#> 2     B cells        8    1809         0.0000                     0
#> 3 CD4 T cells        8    3547         0.0000                     0
#> 4 CD8 T cells        8    2708         0.0000                     0
#> 5 Other CD45+        8    1437         0.0000                     0
#>   share_disagree_worst worst_donor other_label sensitivity sensitivity_worst
#> 1               0.1155         D01     B cells      0.9854            0.8845
#> 2               0.0000        <NA>        <NA>      1.0000            1.0000
#> 3               0.0000        <NA>        <NA>      1.0000            1.0000
#> 4               0.0000        <NA>        <NA>      1.0000            1.0000
#> 5               0.0000        <NA>        <NA>      1.0000            1.0000
#>      ppv note
#> 1 1.0000     
#> 2 0.9731     
#> 3 1.0000     
#> 4 1.0000     
#> 5 1.0000     
```
