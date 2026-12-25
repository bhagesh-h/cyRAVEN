# One value per donor and group

Repeated samples of one donor are not independent observations: testing
them as if they were inflates n and gives too many small p-values
(pseudoreplication; Lazic 2010, BMC Neurosci 11:5,
https://doi.org/10.1186/1471-2202-11-5). With no true difference, three
donors per group with seven visits each gave p \< 0.05 in 34 to 45% of
simulated rank-sum tests (half and four fifths of the variance between
donors). Where a donor has several samples in one group, the samples are
therefore reduced to one row per donor, group and population before a
between-group test: the median of every measured column, as the clinical
associations already do, and the sum of the event counts, which the
count models need.

## Usage

``` r
donor_level(d, group_of, donor_of = NULL, min_cells = 0L)
```

## Arguments

- d:

  table with `sample_id` and one row per sample and key.

- group_of:

  named vector, sample id to group.

- donor_of:

  named vector, sample id to donor, or NULL. A sample without a donor
  counts as its own.

- min_cells:

  rows with fewer `n_cells` are left out before the median, where the
  table has that column and is reduced.

## Value

`d`, or the reduced table with the column `n_samples`, the samples
behind each row.

## Details

A donor with samples in different groups keeps one row in each; that
design needs a paired test (`--paired-column`). Without repeats inside a
group the table is returned unchanged.
