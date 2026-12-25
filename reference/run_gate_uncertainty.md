# Run the uncertainty analysis for all samples

Driver called by
[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
after populations are scored. It touches nothing the pipeline has
already computed.

## Usage

``` r
run_gate_uncertainty(
  pops,
  gates,
  verdicts,
  panel_of,
  spec,
  B = 100L,
  seed = 42L,
  max_events = 20000L,
  lod_events = 20L,
  loq_events = 50L,
  cores = 1L
)
```

## Arguments

- pops:

  the per-sample scoring results

- gates:

  the per-sample gate objects

- verdicts:

  the per-sample staining verdicts

- panel_of:

  named character vector mapping sample to panel

- spec:

  population specification

- B:

  bootstrap replicates

- seed:

  base seed

- max_events:

  cap on events per replicate

- lod_events:

  events below which a population is not called detected

- loq_events:

  events below which a population is detected but not quantified

- cores:

  samples processed at once (forked workers, Unix only). The numbers do
  not depend on it. Default 1L.

## Value

list(thresholds, frequencies, budget), each a data.frame or NULL

## Examples

``` r
set.seed(1)
x <- example_cohort(n_donors = 2, n_cells = 1000)
u <- run_gate_uncertainty(
    x$pops,
    x$gates,
    x$verdicts,
    x$panel_of,
    x$spec,
    B = 10
)
names(u)
#> [1] "thresholds"  "frequencies" "budget"     
head(u$frequencies)
#>    population pct_of_cd45_pos u_pct_points n_terms n_terms_missing n_cells
#> 1 CD4 T cells        29.41904       0.0748       7               0     238
#> 2 CD8 T cells        25.33993       0.0776       7               0     205
#> 3     B cells        13.34981       0.0339       6               0     108
#> 4   Monocytes        20.27194       0.0515       6               0     164
#> 5 CD4 T cells        17.50306       0.0214       7               0     143
#> 6 CD8 T cells        24.11261       0.0679       7               0     197
#>   n_parent_events u_counting_pct_points u_total_pct_points lod_pct loq_pct
#> 1             809                1.6013             1.6030  2.4722  6.1805
#> 2             809                1.5286             1.5306  2.4722  6.1805
#> 3             809                1.1959             1.1964  2.4722  6.1805
#> 4             809                1.4130             1.4139  2.4722  6.1805
#> 5             817                1.3292             1.3294  2.4480  6.1200
#> 6             817                1.4960             1.4975  2.4480  6.1200
#>    detection sample_id   panel qc_status
#> 1 quantified       S01 panel_1      pass
#> 2 quantified       S01 panel_1      pass
#> 3 quantified       S01 panel_1      pass
#> 4 quantified       S01 panel_1      pass
#> 5 quantified       S02 panel_1      pass
#> 6 quantified       S02 panel_1      pass
```
