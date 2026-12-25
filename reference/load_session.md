# Restore a saved session Usage: st \<- load_session("results/session_state.RData") fig_umap_overview(st\$embeddings\$panel_1\$cells, "new_plot.png")

Restore a saved session Usage: st \<-
load_session("results/session_state.RData")
fig_umap_overview(st\$embeddings\$panel_1\$cells, "new_plot.png")

## Usage

``` r
load_session(path)
```

## Arguments

- path:

  File path.

## Value

the saved state, a named list.
