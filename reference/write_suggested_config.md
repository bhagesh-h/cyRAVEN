# Write the declared specification plus a draft entry per uncovered cluster

Write the declared specification plus a draft entry per uncovered
cluster

## Usage

``` r
write_suggested_config(cfg, ex, outfile)
```

## Arguments

- cfg:

  The parsed run config, whose `populations` block is copied through
  unchanged.

- ex:

  What
  [`run_explore()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_explore.md)
  returned: `dir` and `gaps`.

- outfile:

  Destination YAML.

## Value

`list(n_declared, n_added, path)`, or NULL when there is nothing to add.

## Examples

``` r
# what an explore run leaves behind: a table of gaps and a draft per cluster
dir <- file.path(tempfile("results"), "explore")
dir.create(dir, recursive = TRUE)
yaml::write_yaml(
    list(populations = list(k3 = list(CD3 = "below", CD56 = "above"))),
    file.path(dir, "explore_suggested_spec_panel_1.yaml")
)
gaps <- data.frame(
    issue = "cluster no declared population covers",
    panel = "panel_1",
    subject = "k3",
    detail = "12% of the cells"
)
cfg <- list(populations = list("T cells" = list(CD3 = "above")))
file <- tempfile(fileext = ".yaml")
r <- write_suggested_config(cfg, list(dir = dir, gaps = gaps), file)
r$n_added
#> [1] 1
```
