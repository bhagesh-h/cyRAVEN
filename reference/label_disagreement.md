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
