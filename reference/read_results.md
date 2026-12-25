# Read the results of a run into R

Reads the population table of a results folder into a
`SummarizedExperiment` with one row per population and one column per
sample. The folder can come from
[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md),
from the command line or from the container.

## Usage

``` r
read_results(outdir, samples = NULL)
```

## Arguments

- outdir:

  the results folder of a run.

- samples:

  optional sample sheet (a CSV file or a data frame). Its columns are
  added to the `colData`.

## Value

A
[SummarizedExperiment::SummarizedExperiment](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
with

- the assays `counts` (cells per population), `percent` (percentage of
  the CD45+ cells) and `uncertainty` (standard uncertainty of the
  percentage from the cuts and the counts, in percentage points; `NA` if
  it was not estimated)

- `colData`: panel, quality verdict (`qc_status`), number of CD45+
  cells, and the columns of `samples`

- `metadata`: `outdir`, `report` (the path of `report.html`), and the
  tables `thresholds` and `group_tests` where the run wrote them

A value is `NA` where the panel of a sample cannot score the population.

## Details

The counts can be passed on to packages that test counts per population,
such as `edgeR` or `diffcyt`. `colData(x)$n_cd45` is the number of CD45+
cells of each sample, which the percentages refer to.

## See also

[`as_sce()`](https://bhagesh-h.github.io/cyRAVEN/reference/as_sce.md)
for the single cells.

## Examples

``` r
set.seed(1)
paths <- simulate_cohort(tempfile("cohort"), n_donors = 4, n_cells = 500)
res <- run_cyraven(
    paths$fcs,
    samples = paths$samples,
    config = paths$config,
    no_uncertainty = TRUE,
    threads = 1
)
#> 
#> ==============================================================================
#> INPUT: 4 FCS file(s) -> /tmp/RtmpBfYHbu/cyraven_results_1b1d49c56819
#> ==============================================================================
#> 
#> ==============================================================================
#> STEP 0b - reading the sample sheet
#> ==============================================================================
#> [12:21:26]   sample sheet: 4 row(s), 8 column(s) (,-separated, UTF-8)
#> [12:21:26]   4 patient rows; non-empty values per column:
#> [12:21:26]     patient_id            4/4 (100%)
#> [12:21:26]     sex                   4/4 (100%)
#> [12:21:26]     age_years             4/4 (100%)
#> [12:21:26]     cohort                4/4 (100%)
#> [12:21:26]   4 subject(s) with 3 attribute(s): sex, age_years, cohort
#> [12:21:26]   study variable(s) available to --group-column / --batch-column: day
#> 
#> ==============================================================================
#> STEP 1 - reading files and resolving markers
#> ==============================================================================
#> [12:21:26] reading S01.fcs (0 MB)
#> [12:21:26]   no spillover matrix in the keywords: compensation status UNKNOWN. Treated as already compensated or unmixed, which is what spectral instruments write; conventional data never compensated would need --spillover
#> [12:21:26]   500 events, 8 markers, sample_id 'S01'
#> [12:21:26] reading S02.fcs (0 MB)
#> [12:21:26]   no spillover matrix in the keywords: compensation status UNKNOWN. Treated as already compensated or unmixed, which is what spectral instruments write; conventional data never compensated would need --spillover
#> [12:21:26]   500 events, 8 markers, sample_id 'S02'
#> [12:21:26] reading S03.fcs (0 MB)
#> [12:21:26]   no spillover matrix in the keywords: compensation status UNKNOWN. Treated as already compensated or unmixed, which is what spectral instruments write; conventional data never compensated would need --spillover
#> [12:21:26]   500 events, 8 markers, sample_id 'S03'
#> [12:21:26] reading S04.fcs (0 MB)
#> [12:21:26]   no spillover matrix in the keywords: compensation status UNKNOWN. Treated as already compensated or unmixed, which is what spectral instruments write; conventional data never compensated would need --spillover
#> [12:21:26]   500 events, 8 markers, sample_id 'S04'
#> [12:21:26] wrote margin_events.csv (0 saturated event(s) across 0 of 4 file(s), 0 removed, 0 saturated in scatter only and kept; 0 event(s) above a declared range kept)
#> [12:21:26] wrote compensation_status.csv (4 unknown)
#> [12:21:26]   detector settings: no file carries $PnV or $PnG, so voltages could not be compared between files (unknown, not consistent)
#> 
#> ==============================================================================
#> STEP 1b - acquisition-time stability
#> ==============================================================================
#> [12:21:26] wrote acquisition_qc.csv (0 of 4 sample(s) carry a flagged interval)
#> 
#> ==============================================================================
#> STEP 2 - deriving transform and gates
#> ==============================================================================
#> [12:21:26] panel_1: cofactor 118.9 (median of 4 per-sample derivations). To rerun only some of these samples on the same scale, pass --cofactor 118.867689754088
#> [12:21:26] gating S01
#> [12:21:26]   viability 'Viability' threshold 1.29 (tailgate)
#> [12:21:26]   CD45 threshold 5.48 (quantile_fallback)
#> [12:21:26]   NOTE cd45_pos: threshold is a quantile fallback, so retention is fixed by the constant; --auto-fix-gates would skip it
#> [12:21:26]   no separable CD45+ mode (threshold from quantile fallback) - FAILED (declared a sample, not a control)
#> [12:21:26] gating S02
#> [12:21:26]   viability 'Viability' threshold 1.76 (tailgate)
#> [12:21:26]   CD45 threshold 5.49 (quantile_fallback)
#> [12:21:26]   NOTE cd45_pos: threshold is a quantile fallback, so retention is fixed by the constant; --auto-fix-gates would skip it
#> [12:21:26]   no separable CD45+ mode (threshold from quantile fallback) - FAILED (declared a sample, not a control)
#> [12:21:26] gating S03
#> [12:21:26]   S03: no debris minimum in FSC-A, scatter cut skipped (events below are cells, CD45)
#> [12:21:26]   viability 'Viability' threshold 1.7 (tailgate)
#> [12:21:26]   CD45 threshold 5.69 (quantile_fallback)
#> [12:21:26]   NOTE cd45_pos: threshold is a quantile fallback, so retention is fixed by the constant; --auto-fix-gates would skip it
#> [12:21:26]   no separable CD45+ mode (threshold from quantile fallback) - FAILED (declared a sample, not a control)
#> [12:21:26] gating S04
#> [12:21:26]   viability 'Viability' threshold 1.9 (tailgate)
#> [12:21:26]   CD45 threshold 5.69 (quantile_fallback)
#> [12:21:26]   NOTE cd45_pos: threshold is a quantile fallback, so retention is fixed by the constant; --auto-fix-gates would skip it
#> [12:21:26]   no separable CD45+ mode (threshold from quantile fallback) - FAILED (declared a sample, not a control)
#> [12:21:26] 4 sample(s) failed staining QC and were EXCLUDED but not used as reference (declared samples, not controls)
#> [12:21:26] wrote gate_adjustments.csv (1 gate(s) skipped across 1 sample(s): leukocytes x1)
#> [12:21:26]   --auto-fix-gates is ON: every count below differs from a run without it. The gates listed rested on a quantile fallback, which fixes retention by construction rather than measuring it.
#> 
#> ==============================================================================
#> STEP 3 - initial QC diagnostics
#> ==============================================================================
#> [fig] wrote /tmp/RtmpBfYHbu/cyraven_results_1b1d49c56819/02_gating/png/recon_diagnostics.png (4 sample(s))
#> 
#> ==============================================================================
#> STEP 4 - scoring populations
#> ==============================================================================
#> [12:21:29]   cuts on all cells of markers that define a population as positive (CD3, CD4, CD8, CD19, CD14) choose between the valley next to the negative mode and the deepest one by the cells the configuration excludes
#> [12:21:29] WARNING CD14 is above its cut in fewer than 20 events (at most 11.905% of CD45+) in every sample (4), and every population that needs it above its cut is nearly empty. Either no cell in this run carries it, or its cut lies above the stained cells (cuts: quantile_fallback in 4). Check its gating page; a thresholds: entry or a control sets the cut
#> [12:21:29] WARNING CD19 is above its cut in fewer than 20 events (at most 11.905% of CD45+) in every sample (4), and every population that needs it above its cut is nearly empty. Either no cell in this run carries it, or its cut lies above the stained cells (cuts: quantile_fallback in 4). Check its gating page; a thresholds: entry or a control sets the cut
#> [12:21:29] WARNING CD3 is above its cut in fewer than 20 events (at most 11.905% of CD45+) in every sample (4), and every population that needs it above its cut is nearly empty. Either no cell in this run carries it, or its cut lies above the stained cells (cuts: quantile_fallback in 4). Check its gating page; a thresholds: entry or a control sets the cut
#> [12:21:29] WARNING CD4 is above its cut in fewer than 20 events (at most 11.905% of CD45+) in every sample (4), and every population that needs it above its cut is nearly empty. Either no cell in this run carries it, or its cut lies above the stained cells (cuts: quantile_fallback in 4). Check its gating page; a thresholds: entry or a control sets the cut
#> [12:21:29] WARNING CD8 is above its cut in fewer than 20 events (at most 11.905% of CD45+) in every sample (4), and every population that needs it above its cut is nearly empty. Either no cell in this run carries it, or its cut lies above the stained cells (cuts: quantile_fallback in 4). Check its gating page; a thresholds: entry or a control sets the cut
#> [12:21:29] wrote population_purity.csv (2 population x marker pairs read; 0 with a density minimum inside the population in at least half the samples)
#> [12:21:30] [fig] wrote /tmp/RtmpBfYHbu/cyraven_results_1b1d49c56819/02_gating/png/gating_qc.png
#> [12:21:32] [fig] wrote 4 per-sample page(s) in gating_qc/
#> [12:21:32] wrote gate_counts.partial.csv and population_frequencies.partial.csv (counts and percentages; replaced at STEP 7 by the full tables)
#> 
#> ==============================================================================
#> STEP 5 - patient metadata
#> ==============================================================================
#> [12:21:32] wrote patient_metadata_english.csv (from the sample sheet)
#> 
#> ==============================================================================
#> STEP 6 - embedding
#> ==============================================================================
#> [12:21:32] panel_1: no sample passed staining QC, embedding skipped
#> 
#> ==============================================================================
#> STEP 7 - writing tables
#> ==============================================================================
#> [12:21:32]   panel_1: expected spreading not computed: no reference spectra: AutoSpectral is not installed and --reference-spectra was not given
#> [12:21:32] NOTE no wbc_per_ul column in the patient table, so no absolute cell counts. `count` is an EVENT count (acquisition-dependent, capped by --max-events-per-file) and is NOT a cell number: report pct_of_cd45_pos, not count. Add wbc_per_ul (cells/uL, from a haemogram) to the patient table to obtain cells/uL.
#> [12:21:32] NOTE 4 population(s) rest on a cut with no density minimum (a tail gate) in most samples: B cells, CD4 T cells, CD8 T cells, Monocytes. Their frequencies depend on where that convention puts the cut; for rare functional populations set the cut on a control (see cuts_without_minimum in population_frequencies.csv)
#> [12:21:32] --export-filtered-fcs cd45: writing about 0 MB to filtered_fcs/ (none: write no files)
#> [12:21:35] wrote filtered_fcs/ (4 file(s) of 4 sample(s), stored values; filtered_fcs_index.csv, event_filter.csv.gz)
#> [12:21:35] wrote design_feasibility.csv (2 group(s) of 'cohort')
#> [12:21:35]   2 group(s) will not be tested; the reason is in the table
#> [12:21:35] [fig] no grouped samples, group comparison skipped
#> [12:21:35] [fig] no grouped samples, group comparison skipped
#> 
#> ==============================================================================
#> STEP 7c - extension analyses
#> ==============================================================================
#> [12:21:35] [fig] wrote /tmp/RtmpBfYHbu/cyraven_results_1b1d49c56819/01_input/png/acquisition_qc.png
#> [12:21:35] wrote acquisition_design.csv (2 acquisition date(s)) and acquisition_design_checks.csv
#> [12:21:35]   control and patient share 2 of 2 acquisition date(s)
#> [12:21:35]   drift over time not described: fewer than 3 distinct acquisition dates
#> [12:21:35] wrote miflowcyt.md (MIFlowCyt sections 3 and 4 completed, 1 and 2 marked outstanding)
#> [12:21:35] wrote statistical_methods.csv (23 methods; 5 used)
#> [12:21:36] wrote report.html (11 numbered section(s), 7 figure(s) embedded and 22 table(s) embedded, 2.2 MB, self-contained: it references no other file)
#> 
#> ==============================================================================
#> STEP 8 - saving session state
#> ==============================================================================
#> [12:21:36] saved session state: /tmp/RtmpBfYHbu/cyraven_results_1b1d49c56819/session_state.RData (0.2 MB, derived state only, FCS re-read needed for raw events)
#> 
#> ==============================================================================
#> DONE - outputs in /tmp/RtmpBfYHbu/cyraven_results_1b1d49c56819
#> ==============================================================================
#> [12:21:36] INSPECT 02_gating/png/recon_diagnostics.png AND 02_gating/png/gating_qc.png BEFORE using any numbers.
res
#> class: SummarizedExperiment 
#> dim: 4 4 
#> metadata(3): outdir report thresholds
#> assays(3): counts percent uncertainty
#> rownames(4): CD4 T cells CD8 T cells B cells Monocytes
#> rowData names(0):
#> colnames(4): S01 S02 S03 S04
#> colData names(11): sample_id panel ... age_years sex
round(SummarizedExperiment::assay(res, "percent"), 1)
#>              S01  S02  S03  S04
#> CD4 T cells  2.4  4.5  2.2  2.3
#> CD8 T cells  7.1  2.3  0.0  0.0
#> B cells     11.9 11.4 11.1 11.6
#> Monocytes   11.9 11.4 11.1 11.6

# the same from the folder
read_results(S4Vectors::metadata(res)$outdir, samples = paths$samples)
#> class: SummarizedExperiment 
#> dim: 4 4 
#> metadata(3): outdir report thresholds
#> assays(3): counts percent uncertainty
#> rownames(4): CD4 T cells CD8 T cells B cells Monocytes
#> rowData names(0):
#> colnames(4): S01 S02 S03 S04
#> colData names(11): sample_id panel ... age_years sex
```
