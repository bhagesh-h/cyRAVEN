# A small simulated cohort

`simulate_cohort()` writes a small simulated study as FCS files, with
its sample sheet and configuration, in the form
[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
reads. `example_cohort()` also reads and gates these files and returns
the result of each step. The help pages and the vignette use it.

## Usage

``` r
simulate_cohort(dir, n_donors = 8L, n_cells = 2000L)

example_cohort(n_donors = 8L, n_cells = 2000L)
```

## Arguments

- dir:

  folder to write into; created if absent.

- n_donors:

  number of donors, one file each. Default `8L`.

- n_cells:

  events per file. Default `2000L`.

## Value

`simulate_cohort()`: invisibly, a list with the paths `fcs` (a folder),
`samples` (the sample sheet) and `config`.

`example_cohort()`: a list with

- `files`: the paths returned by `simulate_cohort()`

- `samples`: the sample sheet; `group_of`, `batch_of`: named vectors of
  the cohort and the measurement day of each sample

- `spec`: the population definitions

- `reads`: per sample, the result of
  [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)

- `panel_of`: the panel of each sample, from
  [`fingerprint_panels()`](https://bhagesh-h.github.io/cyRAVEN/reference/fingerprint_panels.md)

- `transform`: the intensity transform, from
  [`make_transform()`](https://bhagesh-h.github.io/cyRAVEN/reference/make_transform.md)

- `gates`, `verdicts`: per sample, the results of
  [`apply_gate_hierarchy()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_gate_hierarchy.md)
  and
  [`staining_verdict()`](https://bhagesh-h.github.io/cyRAVEN/reference/staining_verdict.md)

- `pops`: per sample, the transformed values (`tmat`), the `thresholds`
  with their `details`, and the result of
  [`score_populations()`](https://bhagesh-h.github.io/cyRAVEN/reference/score_populations.md)
  (`scored`)

- `recon`: per sample, the values the gating figures draw

- `thresholds`, `freq`, `mfi`: tables of the cuts, the population
  frequencies and the marker intensities per population

- `cells`: a table of the CD45+ cells with their markers, population,
  sample data and two coordinates, `umap_1` and `umap_2`. To save time
  these are the first two principal components, not a UMAP; see
  [`run_umap()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_umap.md).

## Details

Half of the donors are controls and half are patients, and each half was
measured on two days. Known differences are put in:

- CD4 T cells are 34% of the CD45+ cells in controls and 20% in
  patients, before a variation of about 8% between donors.

- 25% of the CD8 T cells carry CD38 in controls, 60% in patients.

- Fluorescence is 1.25 times brighter on the second day.

The files also hold dead cells, doublets, debris and CD45-negative
events. The data are drawn from simple distributions. They show how the
functions are used, not how well they work on real samples; for real
public data see
[`write_demo_cohort()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_demo_cohort.md).

Random numbers come from the current stream, so call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first for the same
data every time.

## Examples

``` r
set.seed(1)
paths <- simulate_cohort(tempfile("cohort"), n_donors = 4, n_cells = 500)
list.files(paths$fcs)
#> [1] "S01.fcs" "S02.fcs" "S03.fcs" "S04.fcs"
read.csv(paths$samples)
#>      file sample_id patient_id is_control  cohort  day age_years    sex
#> 1 S01.fcs       S01        D01      FALSE control day1        44 female
#> 2 S02.fcs       S02        D02      FALSE patient day1        52   male
#> 3 S03.fcs       S03        D03      FALSE control day2        42   male
#> 4 S04.fcs       S04        D04      FALSE patient day2        64 female

x <- example_cohort()
names(x)
#>  [1] "files"      "samples"    "spec"       "group_of"   "batch_of"  
#>  [6] "reads"      "panel_of"   "transform"  "gates"      "verdicts"  
#> [11] "pops"       "recon"      "thresholds" "freq"       "mfi"       
#> [16] "cells"     
head(x$freq)
#>   sample_id   panel  population count pct_of_cd45_pos is_control qc_status
#> 1       S01 panel_1 CD4 T cells   529        32.98005      FALSE      pass
#> 2       S01 panel_1 CD8 T cells   368        22.94264      FALSE      pass
#> 3       S01 panel_1     B cells   184        11.47132      FALSE      pass
#> 4       S01 panel_1   Monocytes   375        23.37905      FALSE      pass
#> 5       S02 panel_1 CD4 T cells   309        19.16873      FALSE      pass
#> 6       S02 panel_1 CD8 T cells   372        23.07692      FALSE      pass
```
