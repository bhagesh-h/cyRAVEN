# Run the complete analysis

Reads the FCS files, gates them, counts the populations, calculates the
UMAP, compares the groups and writes tables, figures and `report.html`
to a results folder. If a run stops with an error, the report is still
written. It then shows the error and the results produced up to that
point.

## Usage

``` r
run_cyraven(x = NULL, ...)
```

## Arguments

- x:

  the data: a folder with FCS files, a vector of file names, or a
  [flowCore::flowSet](https://rdrr.io/pkg/flowCore/man/flowSet-class.html).
  A named list of options is accepted too.

  The values of a `flowSet` must be untransformed
  (`read.flowSet(..., transformation = FALSE, truncate_max_range = FALSE)`)
  and not yet compensated if the files contain a spillover matrix,
  because cyRAVEN does both. Its phenotype data are used as the sample
  sheet unless `samples` is given.

- ...:

  options by name.

## Value

Invisibly, a
[SummarizedExperiment::SummarizedExperiment](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
with the cell counts and percentages per population and sample, as
[`read_results()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_results.md)
returns it. The other results are files in `metadata(result)$outdir`.
`NULL` when the run only checked the input, wrote a template, or scored
no populations (`explore_only`).

## Details

The options are those of the command line, with underscores instead of
dashes: `--group-column` is `group_column`. The article "Inputs and
options"
([`vignette("options", package = "cyRAVEN")`](https://bhagesh-h.github.io/cyRAVEN/articles/options.md))
describes all of them. The most used are:

- `samples`: the sample sheet, a CSV file or a data frame with one row
  per file and the column `file`; see
  [`samplesheet_columns()`](https://bhagesh-h.github.io/cyRAVEN/reference/samplesheet_columns.md)

- `config`: the populations, a YAML file or a list such as
  `list(populations = list("T cells" = list(CD3 = "above")))`

- `outdir`: the results folder. Default: a new folder in
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html)

- `group_column`, `reference_group`: the groups to compare

- `batch_column`: the column with the measurement batches

- `threads`: number of threads, 2 by default; `0` uses all cores but one

- `check`: `TRUE` reads the inputs, reports problems and stops

An option that takes several values accepts a vector.

## See also

[`read_results()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_results.md),
[`as_sce()`](https://bhagesh-h.github.io/cyRAVEN/reference/as_sce.md),
[`simulate_cohort()`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)

## Examples

``` r
set.seed(1)
paths <- simulate_cohort(tempfile("cohort"), n_donors = 4, n_cells = 500)

# read the inputs and report problems, without an analysis
run_cyraven(
    paths$fcs,
    samples = paths$samples,
    config = paths$config,
    check = TRUE
)
#> 
#> ==============================================================================
#> INPUT: 4 FCS file(s) -> /tmp/RtmpBfYHbu/cyraven_results_1b1d1f1eedd5
#> ==============================================================================
#> 
#> ==============================================================================
#> STEP 0b - reading the sample sheet
#> ==============================================================================
#> [12:21:43]   sample sheet: 4 row(s), 8 column(s) (,-separated, UTF-8)
#> [12:21:43]   4 patient rows; non-empty values per column:
#> [12:21:43]     patient_id            4/4 (100%)
#> [12:21:43]     sex                   4/4 (100%)
#> [12:21:43]     age_years             4/4 (100%)
#> [12:21:43]     cohort                4/4 (100%)
#> [12:21:43]   4 subject(s) with 3 attribute(s): sex, age_years, cohort
#> [12:21:43]   study variable(s) available to --group-column / --batch-column: day
#> 
#> ==============================================================================
#> CHECK - validating inputs, no analysis
#> ==============================================================================
#> [12:21:43] 4 FCS file(s) in /tmp/RtmpBfYHbu/cohort1b1d54216043/fcs
#> [12:21:43] markers resolved from $PnS across all files (12): CD14, CD19, CD3, CD38, CD4, CD45, CD8, FSC.A, FSC.H, SSC.A, Time, Viability
#> [12:21:43] population specification: 4 population(s) needing 5 marker(s)
#> [12:21:43]   every named marker is present
#> [12:21:43] sheet covers all 4 input file(s)
#> [12:21:43]   4 subject(s) across 4 acquisition(s)
#> [12:21:43]     one acquisition per subject, so sample-level and donor-level tests coincide
#> [12:21:43] study variable(s) usable as --group-column or --batch-column: day
#> [12:21:43] 
#> [12:21:43] no problems found. Remove --check to run the analysis.

# the analysis; without the resampling of the cuts, to save time
res <- run_cyraven(
    paths$fcs,
    samples = paths$samples,
    config = paths$config,
    group_column = "cohort",
    reference_group = "control",
    no_uncertainty = TRUE,
    threads = 1
)
#> 
#> ==============================================================================
#> INPUT: 4 FCS file(s) -> /tmp/RtmpBfYHbu/cyraven_results_1b1d30f58ca9
#> ==============================================================================
#> 
#> ==============================================================================
#> STEP 0b - reading the sample sheet
#> ==============================================================================
#> [12:21:44]   sample sheet: 4 row(s), 8 column(s) (,-separated, UTF-8)
#> [12:21:44]   4 patient rows; non-empty values per column:
#> [12:21:44]     patient_id            4/4 (100%)
#> [12:21:44]     sex                   4/4 (100%)
#> [12:21:44]     age_years             4/4 (100%)
#> [12:21:44]     cohort                4/4 (100%)
#> [12:21:44]   4 subject(s) with 3 attribute(s): sex, age_years, cohort
#> [12:21:44]   study variable(s) available to --group-column / --batch-column: day
#> 
#> ==============================================================================
#> STEP 1 - reading files and resolving markers
#> ==============================================================================
#> [12:21:44] reading S01.fcs (0 MB)
#> [12:21:44]   no spillover matrix in the keywords: compensation status UNKNOWN. Treated as already compensated or unmixed, which is what spectral instruments write; conventional data never compensated would need --spillover
#> [12:21:44]   500 events, 8 markers, sample_id 'S01'
#> [12:21:44] reading S02.fcs (0 MB)
#> [12:21:44]   no spillover matrix in the keywords: compensation status UNKNOWN. Treated as already compensated or unmixed, which is what spectral instruments write; conventional data never compensated would need --spillover
#> [12:21:44]   500 events, 8 markers, sample_id 'S02'
#> [12:21:44] reading S03.fcs (0 MB)
#> [12:21:44]   no spillover matrix in the keywords: compensation status UNKNOWN. Treated as already compensated or unmixed, which is what spectral instruments write; conventional data never compensated would need --spillover
#> [12:21:44]   500 events, 8 markers, sample_id 'S03'
#> [12:21:44] reading S04.fcs (0 MB)
#> [12:21:44]   no spillover matrix in the keywords: compensation status UNKNOWN. Treated as already compensated or unmixed, which is what spectral instruments write; conventional data never compensated would need --spillover
#> [12:21:44]   500 events, 8 markers, sample_id 'S04'
#> [12:21:44] wrote margin_events.csv (0 saturated event(s) across 0 of 4 file(s), 0 removed, 0 saturated in scatter only and kept; 0 event(s) above a declared range kept)
#> [12:21:44] wrote compensation_status.csv (4 unknown)
#> [12:21:44]   detector settings: no file carries $PnV or $PnG, so voltages could not be compared between files (unknown, not consistent)
#> 
#> ==============================================================================
#> STEP 1b - acquisition-time stability
#> ==============================================================================
#> [12:21:44] wrote acquisition_qc.csv (0 of 4 sample(s) carry a flagged interval)
#> 
#> ==============================================================================
#> STEP 2 - deriving transform and gates
#> ==============================================================================
#> [12:21:44] panel_1: cofactor 118.9 (median of 4 per-sample derivations). To rerun only some of these samples on the same scale, pass --cofactor 118.867689754088
#> [12:21:44] gating S01
#> [12:21:44]   viability 'Viability' threshold 1.29 (tailgate)
#> [12:21:44]   CD45 threshold 5.48 (quantile_fallback)
#> [12:21:44]   NOTE cd45_pos: threshold is a quantile fallback, so retention is fixed by the constant; --auto-fix-gates would skip it
#> [12:21:44]   no separable CD45+ mode (threshold from quantile fallback) - FAILED (declared a sample, not a control)
#> [12:21:44] gating S02
#> [12:21:44]   viability 'Viability' threshold 1.76 (tailgate)
#> [12:21:44]   CD45 threshold 5.49 (quantile_fallback)
#> [12:21:44]   NOTE cd45_pos: threshold is a quantile fallback, so retention is fixed by the constant; --auto-fix-gates would skip it
#> [12:21:44]   no separable CD45+ mode (threshold from quantile fallback) - FAILED (declared a sample, not a control)
#> [12:21:44] gating S03
#> [12:21:44]   S03: no debris minimum in FSC-A, scatter cut skipped (events below are cells, CD45)
#> [12:21:44]   viability 'Viability' threshold 1.7 (tailgate)
#> [12:21:44]   CD45 threshold 5.69 (quantile_fallback)
#> [12:21:44]   NOTE cd45_pos: threshold is a quantile fallback, so retention is fixed by the constant; --auto-fix-gates would skip it
#> [12:21:44]   no separable CD45+ mode (threshold from quantile fallback) - FAILED (declared a sample, not a control)
#> [12:21:44] gating S04
#> [12:21:44]   viability 'Viability' threshold 1.9 (tailgate)
#> [12:21:44]   CD45 threshold 5.69 (quantile_fallback)
#> [12:21:44]   NOTE cd45_pos: threshold is a quantile fallback, so retention is fixed by the constant; --auto-fix-gates would skip it
#> [12:21:44]   no separable CD45+ mode (threshold from quantile fallback) - FAILED (declared a sample, not a control)
#> [12:21:44] 4 sample(s) failed staining QC and were EXCLUDED but not used as reference (declared samples, not controls)
#> [12:21:44] wrote gate_adjustments.csv (1 gate(s) skipped across 1 sample(s): leukocytes x1)
#> [12:21:44]   --auto-fix-gates is ON: every count below differs from a run without it. The gates listed rested on a quantile fallback, which fixes retention by construction rather than measuring it.
#> 
#> ==============================================================================
#> STEP 3 - initial QC diagnostics
#> ==============================================================================
#> [fig] wrote /tmp/RtmpBfYHbu/cyraven_results_1b1d30f58ca9/02_gating/png/recon_diagnostics.png (4 sample(s))
#> 
#> ==============================================================================
#> STEP 4 - scoring populations
#> ==============================================================================
#> [12:21:46]   cuts on all cells of markers that define a population as positive (CD3, CD4, CD8, CD19, CD14) choose between the valley next to the negative mode and the deepest one by the cells the configuration excludes
#> [12:21:46] WARNING CD14 is above its cut in fewer than 20 events (at most 11.905% of CD45+) in every sample (4), and every population that needs it above its cut is nearly empty. Either no cell in this run carries it, or its cut lies above the stained cells (cuts: quantile_fallback in 4). Check its gating page; a thresholds: entry or a control sets the cut
#> [12:21:46] WARNING CD19 is above its cut in fewer than 20 events (at most 11.905% of CD45+) in every sample (4), and every population that needs it above its cut is nearly empty. Either no cell in this run carries it, or its cut lies above the stained cells (cuts: quantile_fallback in 4). Check its gating page; a thresholds: entry or a control sets the cut
#> [12:21:46] WARNING CD3 is above its cut in fewer than 20 events (at most 11.905% of CD45+) in every sample (4), and every population that needs it above its cut is nearly empty. Either no cell in this run carries it, or its cut lies above the stained cells (cuts: quantile_fallback in 4). Check its gating page; a thresholds: entry or a control sets the cut
#> [12:21:46] WARNING CD4 is above its cut in fewer than 20 events (at most 11.905% of CD45+) in every sample (4), and every population that needs it above its cut is nearly empty. Either no cell in this run carries it, or its cut lies above the stained cells (cuts: quantile_fallback in 4). Check its gating page; a thresholds: entry or a control sets the cut
#> [12:21:46] WARNING CD8 is above its cut in fewer than 20 events (at most 11.905% of CD45+) in every sample (4), and every population that needs it above its cut is nearly empty. Either no cell in this run carries it, or its cut lies above the stained cells (cuts: quantile_fallback in 4). Check its gating page; a thresholds: entry or a control sets the cut
#> [12:21:47] wrote population_purity.csv (2 population x marker pairs read; 0 with a density minimum inside the population in at least half the samples)
#> [12:21:47] [fig] wrote /tmp/RtmpBfYHbu/cyraven_results_1b1d30f58ca9/02_gating/png/gating_qc.png
#> [12:21:50] [fig] wrote 4 per-sample page(s) in gating_qc/
#> [12:21:50] wrote gate_counts.partial.csv and population_frequencies.partial.csv (counts and percentages; replaced at STEP 7 by the full tables)
#> 
#> ==============================================================================
#> STEP 5 - patient metadata
#> ==============================================================================
#> [12:21:50] wrote patient_metadata_english.csv (from the sample sheet)
#> 
#> ==============================================================================
#> STEP 6 - embedding
#> ==============================================================================
#> [12:21:50] panel_1: no sample passed staining QC, embedding skipped
#> 
#> ==============================================================================
#> STEP 7 - writing tables
#> ==============================================================================
#> [12:21:50]   panel_1: expected spreading not computed: no reference spectra: AutoSpectral is not installed and --reference-spectra was not given
#> [12:21:50] NOTE no wbc_per_ul column in the patient table, so no absolute cell counts. `count` is an EVENT count (acquisition-dependent, capped by --max-events-per-file) and is NOT a cell number: report pct_of_cd45_pos, not count. Add wbc_per_ul (cells/uL, from a haemogram) to the patient table to obtain cells/uL.
#> [12:21:50] NOTE 4 population(s) rest on a cut with no density minimum (a tail gate) in most samples: B cells, CD4 T cells, CD8 T cells, Monocytes. Their frequencies depend on where that convention puts the cut; for rare functional populations set the cut on a control (see cuts_without_minimum in population_frequencies.csv)
#> [12:21:50] --export-filtered-fcs cd45: writing about 0 MB to filtered_fcs/ (none: write no files)
#> [12:21:53] wrote filtered_fcs/ (4 file(s) of 4 sample(s), stored values; filtered_fcs_index.csv, event_filter.csv.gz)
#> [12:21:53] wrote design_feasibility.csv (2 group(s) of 'cohort')
#> [12:21:53]   2 group(s) will not be tested; the reason is in the table
#> [12:21:53] [fig] no grouped samples, group comparison skipped
#> [12:21:53] [fig] no grouped samples, group comparison skipped
#> 
#> ==============================================================================
#> STEP 7c - extension analyses
#> ==============================================================================
#> [12:21:53] [fig] wrote /tmp/RtmpBfYHbu/cyraven_results_1b1d30f58ca9/01_input/png/acquisition_qc.png
#> [12:21:53] wrote acquisition_design.csv (2 acquisition date(s)) and acquisition_design_checks.csv
#> [12:21:53]   patient and control share 2 of 2 acquisition date(s)
#> [12:21:53]   drift over time not described: fewer than 3 distinct acquisition dates
#> [12:21:53] wrote miflowcyt.md (MIFlowCyt sections 3 and 4 completed, 1 and 2 marked outstanding)
#> [12:21:53] wrote statistical_methods.csv (23 methods; 5 used)
#> [12:21:53] wrote report.html (11 numbered section(s), 7 figure(s) embedded and 22 table(s) embedded, 2.2 MB, self-contained: it references no other file)
#> 
#> ==============================================================================
#> STEP 8 - saving session state
#> ==============================================================================
#> [12:21:54] saved session state: /tmp/RtmpBfYHbu/cyraven_results_1b1d30f58ca9/session_state.RData (0.2 MB, derived state only, FCS re-read needed for raw events)
#> 
#> ==============================================================================
#> DONE - outputs in /tmp/RtmpBfYHbu/cyraven_results_1b1d30f58ca9
#> ==============================================================================
#> [12:21:54] INSPECT 02_gating/png/recon_diagnostics.png AND 02_gating/png/gating_qc.png BEFORE using any numbers.
res
#> class: SummarizedExperiment 
#> dim: 4 4 
#> metadata(3): outdir report thresholds
#> assays(3): counts percent uncertainty
#> rownames(4): CD4 T cells CD8 T cells B cells Monocytes
#> rowData names(0):
#> colnames(4): S01 S02 S03 S04
#> colData names(11): sample_id panel ... age_years sex
SummarizedExperiment::assay(res, "counts")
#>             S01 S02 S03 S04
#> CD4 T cells   1   2   1   1
#> CD8 T cells   3   1   0   0
#> B cells       5   5   5   5
#> Monocytes     5   5   5   5
```
