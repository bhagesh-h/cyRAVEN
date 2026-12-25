# A worked example

## Introduction

cyRAVEN gates flow, spectral and mass cytometry files, counts the cell
populations defined in a config file, and compares them between groups
of samples.

Staining intensity differs between samples, for example with the reagent
lot, the age of the dyes and the day of the measurement. A gate at a
fixed position is then too strict in a dim sample and too loose in a
bright one. cyRAVEN sets the cut of each marker in each sample from that
sample’s own values. It also estimates how precisely each cut is
determined, carries this over to the population frequencies, and tests
groups with one value per donor.

Several Bioconductor packages work on the same data:

- `openCyto` (Finak and others, 2014) and `flowDensity` (Malek and
  others, 2015) also set gates from the data of each sample. They are
  toolkits for building a gating pipeline. cyRAVEN runs one fixed order
  of steps from a config file, and adds the uncertainty of the cuts,
  detection limits, group tests and a report.
- `CATALYST` and `diffcyt` (Nowicka and others, 2017; Weber and
  others, 2019) find populations by clustering and test them with
  regression models, which allow more complex designs than the rank
  tests used here. The gated cells can be passed on to them, see
  [Export](#export).
- `flowCore` reads the files. `FlowSOM`, `edgeR`, `limma` and `PeacoQC`
  are used for optional steps.

Use cyRAVEN when the populations are known in advance and the question
is how often they occur. Use a clustering package when the populations
are to be found from the data.

## Installation

`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"BiocManager"``, quietly ``=`` ``TRUE``)``)`` ``{`` `` `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`` ``}`` ``BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(``"cyRAVEN"``)`

Until the package is in Bioconductor, install it from GitHub with
`BiocManager::install(c("remotes", "bhagesh-h/cyRAVEN"))`.

[`library`](https://rdrr.io/r/base/library.html)`(`[`cyRAVEN`](https://bhagesh-h.github.io/cyRAVEN/)`)`

## The data

[`simulate_cohort()`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)
writes a small simulated study: eight donors, four controls and four
patients, measured on two days. The differences between the groups are
put in, so the results can be compared with what is known to be there:

- CD4 T cells are 34% of the CD45+ cells in controls and 20% in
  patients.
- 25% of the CD8 T cells carry CD38 in controls, 60% in patients.
- The second day is 1.25 times brighter than the first.

[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`` ``paths`` ``<-`` `[`simulate_cohort`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)`(`[`tempfile`](https://rdrr.io/r/base/tempfile.html)`(``"cohort"``)``, n_donors ``=`` ``8``, n_cells ``=`` ``2000``)`` `[`list.files`](https://rdrr.io/r/base/list.files.html)`(``paths``$``fcs``)`` ``#> [1] "S01.fcs" "S02.fcs" "S03.fcs" "S04.fcs" "S05.fcs" "S06.fcs" "S07.fcs" "S08.fcs"`

Simulated data show how the package is used. They do not show how well
it works on real samples.
[`write_demo_cohort()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_demo_cohort.md)
writes a real public data set instead.

A run needs three inputs. The FCS files are the first. The second is a
**sample sheet** with one row per file:

`sheet`` ``<-`` `[`read.csv`](https://rdrr.io/r/utils/read.table.html)`(``paths``$``samples``)`` ``sheet`` ``#> file sample_id patient_id is_control cohort day age_years sex`` ``#> 1 S01.fcs S01 D01 FALSE control day1 44 female`` ``#> 2 S02.fcs S02 D02 FALSE patient day1 52 male`` ``#> 3 S03.fcs S03 D03 FALSE control day2 42 male`` ``#> 4 S04.fcs S04 D04 FALSE patient day2 64 female`` ``#> 5 S05.fcs S05 D05 FALSE control day1 53 female`` ``#> 6 S06.fcs S06 D06 FALSE patient day1 43 male`` ``#> 7 S07.fcs S07 D07 FALSE control day2 54 male`` ``#> 8 S08.fcs S08 D08 FALSE patient day2 57 female`

The third is a **config file** that defines each population by the
markers it must be above or below the cut of:

``` r
cat(readLines(paths$config), sep = "\n")
populations:
  CD4 T cells:
    CD3: above
    CD4: above
    CD8: below
  CD8 T cells:
    CD3: above
    CD8: above
    CD4: below
  B cells:
    CD19: above
    CD3: below
  Monocytes:
    CD14: above
    CD3: below
```

## A complete run

[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
does all steps and writes tables, figures and an HTML report. Its
options are described in [Inputs and
options](https://bhagesh-h.github.io/cyRAVEN/articles/options.md). To
keep this page quick to build, the run uses a smaller cohort and 10
instead of 100 resamples per cut.

`small`` ``<-`` `[`simulate_cohort`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)`(`[`tempfile`](https://rdrr.io/r/base/tempfile.html)`(``"cohort"``)``, n_donors ``=`` ``6``, n_cells ``=`` ``1000``)`` ``res`` ``<-`` `[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(`` `` ``small``$``fcs``,`` `` samples ``=`` ``small``$``samples``,`` `` config ``=`` ``small``$``config``,`` `` group_column ``=`` ``"cohort"``,`` `` reference_group ``=`` ``"control"``,`` `` outdir ``=`` `[`tempfile`](https://rdrr.io/r/base/tempfile.html)`(``"results"``)``,`` `` uncertainty_boot ``=`` ``10``,`` `` threads ``=`` ``1`` ``)`

The result is a `SummarizedExperiment` with one row per population and
one column per sample. The assay `percent` holds the percentage of the
CD45+ cells, `uncertainty` its standard uncertainty in percentage
points, and `counts` the number of cells.

[`library`](https://rdrr.io/r/base/library.html)`(`[`SummarizedExperiment`](https://bioconductor.org/packages/SummarizedExperiment)`)`` ``res`` ``#> class: SummarizedExperiment `` ``#> dim: 4 6 `` ``#> metadata(4): outdir report thresholds group_tests`` ``#> assays(3): counts percent uncertainty`` ``#> rownames(4): CD4 T cells CD8 T cells B cells Monocytes`` ``#> rowData names(0):`` ``#> colnames(6): S01 S02 ... S05 S06`` ``#> colData names(11): sample_id panel ... age_years sex`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)`(``res``, ``"percent"``)``, ``1``)`` ``#> S01 S02 S03 S04 S05 S06`` ``#> CD4 T cells 37.1 22.1 34.2 25.0 32.3 19.1`` ``#> CD8 T cells 17.8 20.3 19.4 23.3 18.4 24.4`` ``#> B cells 11.7 16.6 10.4 15.2 12.5 15.3`` ``#> Monocytes 24.4 31.1 23.4 25.6 25.5 26.3`

The comparison of the groups, with one value per donor:

`tests`` ``<-`` ``metadata``(``res``)``$``group_tests`` ``tests``[``, `[`c`](https://rdrr.io/r/base/c.html)`(`` `` ``"population"``,`` `` ``"median_reference"``,`` `` ``"median_comparison"``,`` `` ``"p_value"``,`` `` ``"p_adj_BH"`` ``)``]`` ``#> population median_reference median_comparison p_value p_adj_BH`` ``#> 1 B cells 11.67076 15.34591 0.1 0.1`` ``#> 2 CD4 T cells 34.18043 22.08437 0.1 0.1`` ``#> 3 CD8 T cells 18.41780 23.33752 0.1 0.1`` ``#> 4 Monocytes 24.44717 26.28931 0.1 0.1`

With three donors per group, 0.1 is the smallest p value the test can
give.

All tables and figures are in the results folder, sorted into one folder
per step. `report.html` shows the main ones with an explanation of each.

[`list.files`](https://rdrr.io/r/base/list.files.html)`(``metadata``(``res``)``$``outdir``)`` ``#> [1] "00_run" "01_input" "02_gating" `` ``#> [4] "03_qc" "04_populations" "05_clinical" `` ``#> [7] "06_embedding" "08_statistics" "10_filtered_fcs" `` ``#> [10] "event_filter.csv.gz" "report.html" "session_state.RData"`

A `flowSet` can be used instead of the folder with the files, and a data
frame instead of the sample sheet file.
[`read_results()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_results.md)
reads the folder of an earlier run.

The rest of this page does the main steps one at a time.

## Step by step

### Read the files

[`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)
reads one file and finds the marker of each channel.

`ids`` ``<-`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``sheet``$``sample_id``, ``sheet``$``sample_id``)`` ``reads`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``ids``, ``function``(``s``)`` ``{`` `` `[`read_fcs_resolved`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``paths``$``fcs``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``s``, ``".fcs"``)``)``, sample_id ``=`` ``s``)`` ``}``)`` ``reads``$``S01``$``marker_cols`` ``#> Viability CD45 CD3 CD4 CD8 CD19 CD14 CD38 `` ``#> 4 5 6 7 8 9 10 11`

[`compensation_status()`](https://bhagesh-h.github.io/cyRAVEN/reference/compensation_status.md)
reports whether a spillover matrix is stored in each file. The simulated
files have none, as is the case for files that are already unmixed.

[`compensation_status`](https://bhagesh-h.github.io/cyRAVEN/reference/compensation_status.md)`(``reads``)``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"sample_id"``, ``"status"``, ``"n_detectors"``)``]`` ``#> sample_id status n_detectors`` ``#> 1 S01 unknown NA`` ``#> 2 S02 unknown NA`` ``#> 3 S03 unknown NA`` ``#> 4 S04 unknown NA`` ``#> 5 S05 unknown NA`` ``#> 6 S06 unknown NA`` ``#> 7 S07 unknown NA`` ``#> 8 S08 unknown NA`

### Transform

Intensities are transformed with arcsinh. The cofactor sets the width of
the linear region around zero. One cofactor is estimated for all samples
of a panel, so that their values stay comparable.

`cofactor`` ``<-`` `[`derive_cofactor_pooled`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_cofactor_pooled.md)`(``reads``, ``ids``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``cofactor``)`` ``#> [1] 115.7242`` ``transform`` ``<-`` `[`make_transform`](https://bhagesh-h.github.io/cyRAVEN/reference/make_transform.md)`(``"arcsinh"``, cofactor ``=`` ``cofactor``)`

### Gate to CD45+ cells

Debris, doublets, dead cells and CD45-negative events are removed in
this order. Each limit comes from the sample itself.

`gates`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`` `` ``reads``,`` `` ``apply_gate_hierarchy``,`` `` cofactor ``=`` ``transform``$``params``$``cofactor``,`` `` transform ``=`` ``transform`` ``)`` ``gates``$``S01``$``counts`` ``#> sample_id gate count pct_of_parent pct_of_all`` ``#> 1 S01 all_events 2000 100.00000 100.00`` ``#> 2 S01 leukocytes 1877 93.85000 93.85`` ``#> 3 S01 single_cells 1817 96.80341 90.85`` ``#> 4 S01 live_cells 1680 92.46010 84.00`` ``#> 5 S01 cd45_pos 1592 94.76190 79.60`

### Set a cut per marker and count

The cut of a marker is the minimum between the negative and the positive
cells in the density of that sample.

`markers`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"CD3"``, ``"CD4"``, ``"CD8"``, ``"CD19"``, ``"CD14"``, ``"CD38"``)`` ``values`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``ids``, ``function``(``s``)`` ``{`` `` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``markers``, ``function``(``m``)`` ``{`` `` ``transform``$``fn``(``reads``[[``s``]``]``$``exprs``[``, ``reads``[[``s``]``]``$``marker_cols``[[``m``]``]``]``, ``m``)`` `` ``}``)`` ``}``)`` ``parent`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``gates``, ``function``(``g``)`` ``g``$``masks``$``cd45_pos``)`` ``cuts`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``ids``, ``function``(``s``)`` ``{`` `` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``markers``, ``markers``)``, ``function``(``m``)`` ``{`` `` `[`resolve_threshold`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)`(``m``, ``values``[[``s``]``]``[``parent``[[``s``]``]``, ``m``]``)`` `` ``}``)`` ``}``)`` `` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``cuts``, ``function``(``s``)`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``s``, ``function``(``m``)`` ``m``$``threshold``)``)``, ``2``)`` ``#> S01 S02 S03 S04 S05 S06 S07 S08`` ``#> CD3 1.33 1.58 1.50 1.65 1.31 1.28 1.66 1.57`` ``#> CD4 1.41 1.44 1.59 1.67 1.38 1.37 1.59 1.65`` ``#> CD8 1.41 1.51 1.68 1.68 1.46 1.55 1.50 1.75`` ``#> CD19 1.57 1.32 1.78 1.64 1.55 1.46 1.67 1.79`` ``#> CD14 1.50 1.48 1.81 1.55 1.36 1.22 1.76 1.65`` ``#> CD38 1.48 1.50 1.69 1.60 1.37 1.41 1.50 1.61`` `[`table`](https://rdrr.io/r/base/table.html)`(`[`unlist`](https://rdrr.io/r/base/unlist.html)`(`[`lapply`](https://rdrr.io/r/base/lapply.html)`(``cuts``, ``function``(``s``)`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``s``, ``function``(``m``)`` ``m``$``source``)``)``)``)`` ``#> `` ``#> valley `` ``#> 48`

`valley` means that a minimum was found. A sample without one gets a cut
from another rule and is marked for review. This figure shows the cuts
of the first sample. Hardly any cell lies between the negative and the
positive ones here, and the cut is at the lower end of this gap:

`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``3``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``3``, ``3``, ``2``, ``1``)``)`` ``for`` ``(``m`` ``in`` ``markers``)`` ``{`` `` `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(`` `` `[`density`](https://rdrr.io/r/stats/density.html)`(``values``$``S01``[``parent``$``S01``, ``m``]``, bw ``=`` ``0.15``)``,`` `` main ``=`` ``m``,`` `` xlab ``=`` ``""``,`` `` ylab ``=`` ``""`` `` ``)`` `` `[`abline`](https://rdrr.io/r/graphics/abline.html)`(``v ``=`` ``cuts``$``S01``[[``m``]``]``$``threshold``, col ``=`` ``"red"``)`` ``}`

![Density of six markers in one sample, with the cut drawn at the
minimum between the negative and the positive
cells](cyRAVEN_files/figure-html/cut-figure-1.png)

[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

[`score_populations()`](https://bhagesh-h.github.io/cyRAVEN/reference/score_populations.md)
counts the cells that meet each definition.

`spec`` ``<-`` `[`resolve_population_parents`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_population_parents.md)`(``yaml``::`[`read_yaml`](https://yaml.r-lib.org/reference/read_yaml.html)`(``paths``$``config``)``$``populations``)`` ``scored`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``ids``, ``function``(``s``)`` ``{`` `` `[`score_populations`](https://bhagesh-h.github.io/cyRAVEN/reference/score_populations.md)`(`` `` ``values``[[``s``]``]``,`` `` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``cuts``[[``s``]``]``, ``function``(``m``)`` ``m``$``threshold``)``,`` `` ``parent``[[``s``]``]``,`` `` ``spec`` `` ``)`` ``}``)`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``scored``, ``function``(``s``)`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``s``$``masks``, ``sum``)``)`` ``#> S01 S02 S03 S04 S05 S06 S07 S08`` ``#> CD4 T cells 559 348 594 316 563 309 581 277`` ``#> CD8 T cells 277 336 301 422 288 426 318 340`` ``#> B cells 224 230 227 246 219 250 219 244`` ``#> Monocytes 383 499 335 419 391 443 343 555`

[`example_cohort()`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)
does all steps up to this point in one call and also makes the tables
used below. With the same seed it returns the same cohort. The help
pages use it, too.

[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`` ``x`` ``<-`` `[`example_cohort`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)`(``)`` `[`head`](https://rdrr.io/r/utils/head.html)`(``x``$``freq``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"sample_id"``, ``"population"``, ``"count"``, ``"pct_of_cd45_pos"``)``]``)`` ``#> sample_id population count pct_of_cd45_pos`` ``#> 1 S01 CD4 T cells 559 35.11307`` ``#> 2 S01 CD8 T cells 277 17.39950`` ``#> 3 S01 B cells 224 14.07035`` ``#> 4 S01 Monocytes 383 24.05779`` ``#> 5 S02 CD4 T cells 348 21.32353`` ``#> 6 S02 CD8 T cells 336 20.58824`

### Uncertainty of the frequencies

[`run_gate_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_gate_uncertainty.md)
repeats the gating on resampled cells and with other settings of the
density estimate. `B` is the number of resamples; use the default of 100
in an analysis.

`u`` ``<-`` `[`run_gate_uncertainty`](https://bhagesh-h.github.io/cyRAVEN/reference/run_gate_uncertainty.md)`(`` `` ``x``$``pops``,`` `` ``x``$``gates``,`` `` ``x``$``verdicts``,`` `` ``x``$``panel_of``,`` `` ``x``$``spec``,`` `` B ``=`` ``10`` ``)`` `[`aggregate`](https://rdrr.io/r/stats/aggregate.html)`(`` `` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``u_pct_points``, ``u_counting_pct_points``)`` ``~`` ``population``,`` `` ``u``$``frequencies``,`` `` ``max`` ``)`` ``#> population u_pct_points u_counting_pct_points`` ``#> 1 B cells 0.0323 0.9064`` ``#> 2 CD4 T cells 0.0513 1.1960`` ``#> 3 CD8 T cells 0.0226 1.1065`` ``#> 4 Monocytes 0.0339 1.1809`

The table shows the largest value over the samples, in percentage
points. `u_pct_points` is the uncertainty from the position of the gates
and `u_counting_pct_points` the one from the number of cells. Here the
gates add very little, because the simulated populations are well
separated. In real samples they often overlap.

### Compare the groups

The test uses one value per donor, not one per cell.

`s`` ``<-`` `[`stats_group_comparison`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_group_comparison.md)`(``x``$``freq``, ``x``$``group_of``, reference ``=`` ``"control"``)`` ``s``[``, `[`c`](https://rdrr.io/r/base/c.html)`(`` `` ``"population"``,`` `` ``"n_reference"``,`` `` ``"n_comparison"``,`` `` ``"median_reference"``,`` `` ``"median_comparison"``,`` `` ``"p_value"``,`` `` ``"p_adj_BH"`` ``)``]`` ``#> population n_reference n_comparison median_reference median_comparison p_value`` ``#> 1 B cells 4 4 13.83693 15.15754 0.02857143`` ``#> 2 CD4 T cells 4 4 35.52576 19.33439 0.02857143`` ``#> 3 CD8 T cells 4 4 18.27280 23.48389 0.02857143`` ``#> 4 Monocytes 4 4 22.60226 28.76943 0.02857143`` ``#> p_adj_BH`` ``#> 1 0.02857143`` ``#> 2 0.02857143`` ``#> 3 0.02857143`` ``#> 4 0.02857143`

The CD4 T cells are close to the values put in, 34% and 20%. With four
donors per group, 0.029 is the smallest p value the test can give.

`png`` ``<-`` ``knitr``::`[`fig_path`](https://rdrr.io/pkg/knitr/man/fig_path.html)`(``".png"``)`` `[`dir.create`](https://rdrr.io/r/base/files2.html)`(`[`dirname`](https://rdrr.io/r/base/basename.html)`(``png``)``, recursive ``=`` ``TRUE``, showWarnings ``=`` ``FALSE``)`` `[`fig_group_comparison`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_group_comparison.md)`(`` `` ``x``$``freq``,`` `` ``png``,`` `` ``x``$``group_of``,`` `` stats ``=`` ``s``,`` `` reference ``=`` ``"control"``,`` `` ncol ``=`` ``4``,`` `` dpi ``=`` ``100`` ``)`` ``knitr``::`[`include_graphics`](https://rdrr.io/pkg/knitr/man/include_graphics.html)`(``png``)`

![Percentage of CD45+ cells of four populations in controls and
patients, one point per
donor](cyRAVEN_files/figure-html/compare-figure-1.png)

The percentages of a sample add up to 100, so a population can rise only
because another one falls.
[`clr_frequencies()`](https://bhagesh-h.github.io/cyRAVEN/reference/clr_frequencies.md)
and
[`compositional_concordance()`](https://bhagesh-h.github.io/cyRAVEN/reference/compositional_concordance.md)
test whether a result depends on this.

[`stats_marker_state()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_marker_state.md)
compares a marker within a population:

`m`` ``<-`` `[`stats_marker_state`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_marker_state.md)`(`` `` ``x``$``mfi``,`` `` ``x``$``group_of``,`` `` reference ``=`` ``"control"``,`` `` measures ``=`` ``"pct_positive"`` ``)`` ``m``[`` `` ``m``$``population`` ``==`` ``"CD8 T cells"`` ``&`` ``m``$``marker`` ``==`` ``"CD38"``,`` `` `[`c`](https://rdrr.io/r/base/c.html)`(`` `` ``"population"``,`` `` ``"marker"``,`` `` ``"median_reference"``,`` `` ``"median_comparison"``,`` `` ``"p_value"`` `` ``)`` ``]`` ``#> population marker median_reference median_comparison p_value`` ``#> 16 CD8 T cells CD38 23.97799 60.54009 0.02857143`

The values put in were 25% and 60%.

### Check for differences between days

The second day is brighter. Because each sample has its own cuts, this
should not change the frequencies.
[`stats_threshold_drift()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_threshold_drift.md)
tests whether the cuts differ, here between the days:

`d`` ``<-`` `[`stats_threshold_drift`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_threshold_drift.md)`(``x``$``thresholds``, ``x``$``batch_of``)`` ``d``[``, `[`c`](https://rdrr.io/r/base/c.html)`(`` `` ``"marker"``,`` `` ``"median_gap_between_groups"``,`` `` ``"typical_within_group_sd"``,`` `` ``"p_value"`` ``)``]`` ``#> marker median_gap_between_groups typical_within_group_sd p_value`` ``#> 1 CD14 0.2839 0.1230 0.02899855`` ``#> 2 CD19 0.2142 0.0927 0.02899855`` ``#> 4 CD38 0.1659 0.0682 0.02899855`` ``#> 5 CD4 0.2261 0.0368 0.02899855`` ``#> 3 CD3 0.2896 0.1077 0.11234438`` ``#> 6 CD8 0.1987 0.0839 0.11504425`

The cuts are higher on the second day, by about as much as a 1.25 times
brighter signal moves on this scale, which is log(1.25) = 0.22. The
frequencies have not followed the brightness:

`cd4`` ``<-`` ``x``$``freq``[``x``$``freq``$``population`` ``==`` ``"CD4 T cells"``, ``]`` ``cd4``$``day`` ``<-`` ``x``$``batch_of``[``cd4``$``sample_id``]`` ``cd4``$``cohort`` ``<-`` ``x``$``group_of``[``cd4``$``sample_id``]`` `[`aggregate`](https://rdrr.io/r/stats/aggregate.html)`(``pct_of_cd45_pos`` ``~`` ``day`` ``+`` ``cohort``, ``cd4``, ``median``)`` ``#> day cohort pct_of_cd45_pos`` ``#> 1 day1 control 35.17230`` ``#> 2 day2 control 36.18691`` ``#> 3 day1 patient 20.06529`` ``#> 4 day2 patient 18.50141`

[`acquisition_design()`](https://bhagesh-h.github.io/cyRAVEN/reference/acquisition_design.md)
shows whether each group was measured on each day. If the groups do not
share days, a difference between them cannot be told apart from a
difference between days.

`dates`` ``<-`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(``x``$``reads``, ``function``(``r``)`` ``r``$``keywords``[[``"$DATE"``]``]``, ``""``)`` `[`acquisition_design`](https://bhagesh-h.github.io/cyRAVEN/reference/acquisition_design.md)`(``dates``, group_of ``=`` ``x``$``group_of``)``$``table`` ``#> acquisition_date fcs_date n_samples n_controls group_control group_patient`` ``#> 1 2024-01-01 01-JAN-2024 4 0 2 2`` ``#> 2 2024-01-08 08-JAN-2024 4 0 2 2`

### Embed

[`run_umap()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_umap.md)
calculates a UMAP of the gated cells.

`lineage`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"CD3"``, ``"CD4"``, ``"CD8"``, ``"CD19"``, ``"CD14"``)`` ``map`` ``<-`` `[`run_umap`](https://bhagesh-h.github.io/cyRAVEN/reference/run_umap.md)`(`` `` `[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(``x``$``cells``[``, ``lineage``]``)``,`` `` n_epochs ``=`` ``100``,`` `` n_threads ``=`` ``1`` ``)``$``coords`` ``population`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``x``$``cells``$``population_label``)`` ``colour`` ``<-`` `[`fcs_colors`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md)`(``)``$``population_palette``[`[`seq_along`](https://rdrr.io/r/base/seq.html)`(`[`levels`](https://rdrr.io/r/base/levels.html)`(``population``)``)``]`` `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(`` `` ``map``,`` `` pch ``=`` ``16``,`` `` cex ``=`` ``0.3``,`` `` col ``=`` ``colour``[``population``]``,`` `` xlab ``=`` ``"UMAP 1"``,`` `` ylab ``=`` ``"UMAP 2"`` ``)`` `[`legend`](https://rdrr.io/r/graphics/legend.html)`(`` `` ``"topright"``,`` `` `[`levels`](https://rdrr.io/r/base/levels.html)`(``population``)``,`` `` col ``=`` ``colour``,`` `` pch ``=`` ``16``,`` `` cex ``=`` ``0.7``,`` `` bg ``=`` ``"white"`` ``)`

![UMAP of the gated cells, coloured by
population](cyRAVEN_files/figure-html/umap-1.png)

## Export

[`as_sce()`](https://bhagesh-h.github.io/cyRAVEN/reference/as_sce.md)
puts the gated cells into a `SingleCellExperiment`, the class used by
`CATALYST` and many other Bioconductor packages. `counts` holds the
values as measured and `exprs` the transformed ones.

`exprs`` ``<-`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(``x``$``cells``[``, ``markers``]``)``)`` ``counts`` ``<-`` ``exprs`` ``for`` ``(``m`` ``in`` ``markers``)`` ``{`` `` ``counts``[``m``, ``]`` ``<-`` ``x``$``transform``$``inv``(``exprs``[``m``, ``]``, ``m``)`` ``}`` ``sce`` ``<-`` `[`as_sce`](https://bhagesh-h.github.io/cyRAVEN/reference/as_sce.md)`(`` `` ``counts``,`` `` ``exprs``,`` `` cells ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`` `` sample_id ``=`` ``x``$``cells``$``sample_id``,`` `` population ``=`` ``x``$``cells``$``population_label``,`` `` file_event ``=`` ``x``$``cells``$``event_index`` `` ``)``,`` `` markers ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`` `` fcs_colname ``=`` ``markers``,`` `` antigen ``=`` ``markers``,`` `` marker_class ``=`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``markers`` ``==`` ``"CD38"``, ``"state"``, ``"type"``)``,`` `` cofactor ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``x``$``transform``$``params``$``cofactor``)`` `` ``)``,`` `` samples ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`` `` sample_id ``=`` ``x``$``samples``$``sample_id``,`` `` condition ``=`` ``x``$``samples``$``cohort``,`` `` patient_id ``=`` ``x``$``samples``$``patient_id`` `` ``)`` ``)`` ``sce`` ``#> class: SingleCellExperiment `` ``#> dim: 6 12919 `` ``#> metadata(3): experiment_info chs_by_fcs cluster_codes`` ``#> assays(2): counts exprs`` ``#> rownames(6): CD3 CD4 ... CD14 CD38`` ``#> rowData names(3): channel_name marker_name marker_class`` ``#> colnames: NULL`` ``#> colData names(6): sample_id condition ... population file_event`` ``#> reducedDimNames(0):`` ``#> mainExpName: NULL`` ``#> altExpNames(0):`` `[`table`](https://rdrr.io/r/base/table.html)`(``sce``$``population``, ``sce``$``condition``)`` ``#> `` ``#> control patient`` ``#> B cells 889 970`` ``#> CD4 T cells 2297 1250`` ``#> CD8 T cells 1184 1524`` ``#> Monocytes 1452 1916`` ``#> Other CD45+ 615 822`

The gates can be written as Gating-ML 2.0 with
[`write_declared_gating_ml()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_declared_gating_ml.md),
and the gated cells as FCS files with
[`export_filtered_fcs()`](https://bhagesh-h.github.io/cyRAVEN/reference/export_filtered_fcs.md).

## Further reading

- [Inputs and
  options](https://bhagesh-h.github.io/cyRAVEN/articles/options.md): the
  columns of the sample sheet, the sections of the config file and every
  option
- [About
  cyRAVEN](https://bhagesh-h.github.io/cyRAVEN/articles/about.md): how
  each step works, and why
- [Advanced](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.md):
  the output files, and analyses for special designs
- [Limitations](https://bhagesh-h.github.io/cyRAVEN/articles/limitations.md)

## References

- Finak G and others (2014). OpenCyto: an open source infrastructure for
  scalable, robust, reproducible, and automated, end-to-end flow
  cytometry data analysis. *PLoS Comput Biol* 10:e1003806.
  [doi:10.1371/journal.pcbi.1003806](https://doi.org/10.1371/journal.pcbi.1003806)
- Malek M and others (2015). flowDensity: reproducing manual gating of
  flow cytometry data by automated density-based cell population
  identification. *Bioinformatics* 31:606-607.
  [doi:10.1093/bioinformatics/btu677](https://doi.org/10.1093/bioinformatics/btu677)
- Nowicka M and others (2017). CyTOF workflow: differential discovery in
  high-throughput high-dimensional cytometry datasets. *F1000Research*
  6:748.
  [doi:10.12688/f1000research.11622.3](https://doi.org/10.12688/f1000research.11622.3)
- Weber LM and others (2019). diffcyt: Differential discovery in
  high-dimensional cytometry via high-resolution clustering. *Commun
  Biol* 2:183.
  [doi:10.1038/s42003-019-0415-5](https://doi.org/10.1038/s42003-019-0415-5)

## Session information

[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`` ``#> R version 4.6.2 (2026-10-29)`` ``#> Platform: x86_64-pc-linux-gnu`` ``#> Running under: Ubuntu 26.04.1 LTS`` ``#> `` ``#> Matrix products: default`` ``#> BLAS: /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 `` ``#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so; LAPACK version 3.12.0`` ``#> `` ``#> locale:`` ``#> [1] LC_CTYPE=C.UTF-8 LC_NUMERIC=C LC_TIME=C.UTF-8 `` ``#> [4] LC_COLLATE=C.UTF-8 LC_MONETARY=C.UTF-8 LC_MESSAGES=C.UTF-8 `` ``#> [7] LC_PAPER=C.UTF-8 LC_NAME=C LC_ADDRESS=C `` ``#> [10] LC_TELEPHONE=C LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C `` ``#> `` ``#> time zone: UTC`` ``#> tzcode source: system (glibc)`` ``#> `` ``#> attached base packages:`` ``#> [1] stats4 stats graphics grDevices utils datasets methods base `` ``#> `` ``#> other attached packages:`` ``#> [1] SummarizedExperiment_1.42.0 Biobase_2.74.1 GenomicRanges_1.66.0 `` ``#> [4] Seqinfo_1.4.0 IRanges_2.48.0 S4Vectors_0.52.1 `` ``#> [7] BiocGenerics_0.60.1 generics_0.1.4 MatrixGenerics_1.26.0 `` ``#> [10] matrixStats_1.6.0 cyRAVEN_0.99.0 BiocStyle_2.42.0 `` ``#> `` ``#> loaded via a namespace (and not attached):`` ``#> [1] gtable_0.3.6 xfun_0.64 bslib_0.12.0 `` ``#> [4] ggplot2_4.0.5 lattice_0.23-1 vctrs_0.7.4 `` ``#> [7] tools_4.6.2 tibble_3.3.1 pkgconfig_2.0.3 `` ``#> [10] Matrix_1.7-6 data.table_1.18.6.1 RColorBrewer_1.1-3 `` ``#> [13] S7_1.0.1 desc_1.4.3 lifecycle_1.0.5 `` ``#> [16] compiler_4.6.2 farver_2.1.2 textshaping_1.1.0 `` ``#> [19] codetools_0.2-20 htmltools_0.5.9 sass_0.5.0 `` ``#> [22] yaml_2.3.12 flowCore_2.26.0 hexbin_1.28.6 `` ``#> [25] pkgdown_2.2.1 pillar_1.11.1 jquerylib_0.1.4 `` ``#> [28] uwot_0.2.5 SingleCellExperiment_1.36.0 DelayedArray_0.40.0 `` ``#> [31] cachem_1.1.0 abind_1.4-8 RProtoBufLib_2.26.0 `` ``#> [34] tidyselect_1.2.1 digest_0.6.39 dplyr_1.2.1 `` ``#> [37] bookdown_0.48 labeling_0.4.3 fastmap_1.2.0 `` ``#> [40] grid_4.6.2 cli_3.6.6 SparseArray_1.14.0 `` ``#> [43] magrittr_2.0.5 patchwork_1.3.2 S4Arrays_1.14.3 `` ``#> [46] withr_3.0.3 scales_1.4.0 rmarkdown_2.33 `` ``#> [49] XVector_0.54.0 otel_0.3.0 cytolib_2.26.0 `` ``#> [52] ragg_1.6.0 evaluate_1.0.5 knitr_1.53 `` ``#> [55] irlba_2.4.1 RcppAnnoy_0.0.23 viridisLite_0.4.3 `` ``#> [58] rlang_1.3.0 Rcpp_1.1.2 glue_1.8.1 `` ``#> [61] optparse_1.9.1 BiocManager_1.30.27 jsonlite_2.1.0 `` ``#> [64] R6_2.6.1 systemfonts_1.3.6 fs_2.1.0`
