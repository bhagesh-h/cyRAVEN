# Find the raw file of an unmixed one

The file must hold as many events, and the same ones: equal forward
scatter or equal time, event by event. The file name only decides which
candidate is read first, because exports of one acquisition are named
freely.

## Usage

``` r
match_raw_file(path, raw_paths, raw_events, unmixed)
```

## Arguments

- path:

  unmixed FCS file

- raw_paths:

  candidate raw files

- raw_events:

  events in each candidate

- unmixed:

  the unmixed file's matrix, as stored

## Value

list(path, exprs) or list(reason)
