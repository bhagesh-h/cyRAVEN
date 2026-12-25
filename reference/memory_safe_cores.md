# How many forked workers fit in memory

A forked R worker shares its parent's pages only until its garbage
collector runs: R keeps the mark bit in each object's header, so a
collection writes to every page that holds an object, and the worker
gets its own copy of the parent's heap. Each worker therefore costs
about the parent's resident size, whatever its own share of the work. On
an open spectral data set of 17 files the gate-uncertainty step forked
16 workers of about 7 GB, and the residual-spillover screen two of 19
GB; a 40 GB container limit killed the run, and nothing after the step
was written. This caps the workers at what the free memory holds: the
container's limit less its use (cgroup v2 or v1), else `MemAvailable`,
divided by the parent's resident size, with 20% kept free.

## Usage

``` r
memory_safe_cores(cores, label = NULL)
```

## Arguments

- cores:

  workers asked for.

- label:

  step name for the log line, or NULL for no log.

## Value

integer, at least 1 and at most `cores`.
