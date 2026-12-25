# Read per-event manual gates

Read per-event manual gates

## Usage

``` r
read_manual_membership(dir, tolerance = 0.005)
```

## Arguments

- dir:

  folder with one CSV per FCS file, or the folder holding it as
  `membership/` beside `counts.csv`, as GateLab writes them. Each CSV
  has a column `event`, the event's number in the file from 1, and one
  0/1 column per population, named by its path:
  `Singlets > Live > CD3+`.

- tolerance:

  largest difference between the two counts of a population, as a share
  of its parent.

## Value

list(files = named paths, refused = data.frame `file`, `path`, `events`,
`flowjo_events`, `difference_pct_of_parent`). File names carry no
extension.
