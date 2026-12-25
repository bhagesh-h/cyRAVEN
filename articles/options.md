# Inputs and options

Input files, the config file and all options of
[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md).
For a first analysis, see [A worked
example](https://bhagesh-h.github.io/cyRAVEN/articles/cyRAVEN.md).

## Installation

`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"BiocManager"``, quietly ``=`` ``TRUE``)``)`` ``{`` `` `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`` ``}`` ``BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(``"cyRAVEN"``)`

Until the package is in Bioconductor, install it from GitHub with
`BiocManager::install(c("remotes", "bhagesh-h/cyRAVEN"))`.

## The call

[`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
takes the data as its first argument and every option by name. The
examples on this page use the following folder:

    data/fcs/          FCS files
    data/samples.csv   sample sheet
    data/analysis.yaml config
    results/           output

[`library`](https://rdrr.io/r/base/library.html)`(`[`cyRAVEN`](https://bhagesh-h.github.io/cyRAVEN/)`)`` ``res`` ``<-`` `[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(`` `` ``"data/fcs"``,`` `` recursive ``=`` ``TRUE``,`` `` samples ``=`` ``"data/samples.csv"``,`` `` config ``=`` ``"data/analysis.yaml"``,`` `` group_column ``=`` ``"cohort"``,`` `` reference_group ``=`` ``"Healthy controls"``,`` `` outdir ``=`` ``"results"`` ``)`

**Options in R and on the command line.** They are the same. The tables
on this page give the command-line spelling. In R, leave out the first
two dashes and write the others as underscores:

| Command line                  | R                                     |
|-------------------------------|---------------------------------------|
| `--group-column cohort`       | `group_column = "cohort"`             |
| `--min-cd45-pct 2`            | `min_cd45_pct = 2`                    |
| `--peer-cuts`                 | `peer_cuts = TRUE`                    |
| `--clinical-columns sofa,crp` | `clinical_columns = c("sofa", "crp")` |

Two defaults differ: a call from R uses two threads and writes to a
temporary folder, the command line uses all cores and writes to
`results`.

`check = TRUE` reads the inputs and reports problems without an
analysis. Here it is on a small simulated study:

[`library`](https://rdrr.io/r/base/library.html)`(`[`cyRAVEN`](https://bhagesh-h.github.io/cyRAVEN/)`)`` `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`` ``study`` ``<-`` `[`simulate_cohort`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)`(`[`tempfile`](https://rdrr.io/r/base/tempfile.html)`(``"study"``)``, n_donors ``=`` ``4``, n_cells ``=`` ``500``)`` `[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(`` `` ``study``$``fcs``,`` `` samples ``=`` ``study``$``samples``,`` `` config ``=`` ``study``$``config``,`` `` group_column ``=`` ``"cohort"``,`` `` reference_group ``=`` ``"control"``,`` `` check ``=`` ``TRUE`` ``)`` ``#> `` ``#> ==============================================================================`` ``#> INPUT: 4 FCS file(s) -> /tmp/RtmpWLx1lj/cyraven_results_3bb82a917de9`` ``#> ==============================================================================`` ``#> `` ``#> ==============================================================================`` ``#> STEP 0b - reading the sample sheet`` ``#> ==============================================================================`` ``#> [12:25:29] sample sheet: 4 row(s), 8 column(s) (,-separated, UTF-8)`` ``#> [12:25:29] 4 patient rows; non-empty values per column:`` ``#> [12:25:29] patient_id 4/4 (100%)`` ``#> [12:25:29] sex 4/4 (100%)`` ``#> [12:25:29] age_years 4/4 (100%)`` ``#> [12:25:29] cohort 4/4 (100%)`` ``#> [12:25:29] 4 subject(s) with 3 attribute(s): sex, age_years, cohort`` ``#> [12:25:29] study variable(s) available to --group-column / --batch-column: day`` ``#> `` ``#> ==============================================================================`` ``#> CHECK - validating inputs, no analysis`` ``#> ==============================================================================`` ``#> [12:25:29] 4 FCS file(s) in /tmp/RtmpWLx1lj/study3bb850cdd20/fcs`` ``#> [12:25:29] markers resolved from $PnS across all files (12): CD14, CD19, CD3, CD38, CD4, CD45, CD8, FSC.A, FSC.H, SSC.A, Time, Viability`` ``#> [12:25:29] population specification: 4 population(s) needing 5 marker(s)`` ``#> [12:25:29] every named marker is present`` ``#> [12:25:29] sheet covers all 4 input file(s)`` ``#> [12:25:29] 4 subject(s) across 4 acquisition(s)`` ``#> [12:25:29] one acquisition per subject, so sample-level and donor-level tests coincide`` ``#> [12:25:29] --group-column cohort: control n=2; patient n=2`` ``#> [12:25:29] NOTE group(s) with fewer than 3 samples: control, patient - a rank test on them has little power whatever the effect`` ``#> [12:25:29] study variable(s) usable as --group-column or --batch-column: day`` ``#> [12:25:29]`` ``#> [12:25:29] no problems found. Remove --check to run the analysis.`

The command line and the container are described [at the end of this
page](#command-line-and-container).

## FCS files

| Requirement | Detail |
|----|----|
| Format | FCS 3.0 or 3.1 |
| Values | Uncompensated, with the instrument’s `$SPILLOVER` matrix in the file. Spectral: the unmixed values |
| Marker names | In the stain description, `$PnS` (`CD3`, `HLA-DR`). `$PnN` is used where `$PnS` is empty |
| Scatter | FSC-A and SSC-A for the scatter gate; FSC-H for the singlet gate, which is skipped without it |
| Viability dye | Optional; detected by name, or named with `--viability-marker` |
| CD45 | Optional; without it every live cell is the parent and the log warns |
| Time | Optional; needed for the acquisition stability check |

List the names the config must use:

[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(``"data/fcs"``, recursive ``=`` ``TRUE``, list_channels ``=`` ``TRUE``)`

| Situation | Option |
|----|----|
| Files in subfolders | `--recursive` |
| Only some files | `--pattern 'd7.*[.]fcs$'` (regex on the file name), or `--files a.fcs,b.fcs` |
| Drop files | `--exclude 'unstained'`. The default drops paths containing `compensation`, `single stain` or `comp control`; `--exclude ''` keeps everything |
| Extra channels split one cohort into panels | `--ignore-channels 'Dump*,CD161'` (whole names, case-insensitive, `*` is a glob). Autofluorescence channels from unmixing (`AF color 1`, `AF`) are set aside without it and used for quality control |
| A marker stained in only some files | `--panel-optional-markers CD16,LAG-3`: one panel; populations needing it are UNAVAILABLE where it is absent |
| Large files | `--max-events-per-file 300000`: events sampled evenly through the acquisition |

Files with different marker sets form separate panels, each with its own
cofactor, thresholds and UMAP.

## Sample sheet

[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(``"data/fcs"``, recursive ``=`` ``TRUE``, write_samples ``=`` ``"data/samples.csv"``)`

A data frame with the same columns can be given instead of a file.

One row per FCS file. Only `file` is required; an absent column turns
off what needs it.

    file,sample_id,patient_id,is_control,fmo_for,timepoint,batch,cohort,sex,age_years,count.Monocytes
    HC-01.fcs,HC-01,HC-01,FALSE,,baseline,2025-03-04,Healthy controls,female,34,420
    PT-01_v1.fcs,PT-01_v1,PT-01,FALSE,,baseline,2025-03-11,Patients,male,41,610
    PT-01_v2.fcs,PT-01_v2,PT-01,FALSE,,week12,2025-06-02,Patients,male,41,540
    unstained.fcs,unstained,,TRUE,,,2025-03-04,,,,
    fmo_CD25.fcs,fmo_CD25,,TRUE,CD25,,2025-03-04,,,,

| Column | Meaning |
|----|----|
| `file` | FCS file name, matched on the base name. Required |
| `sample_id` | Name used in every output. Default: from the file name |
| `well` | Used as the name when `sample_id` is empty |
| `patient_id` | Subject. Rows sharing it are repeat samples of one subject |
| `panel` | Your own note, not used. Panels are found from the channels; `--panel-optional-markers` keeps files together that differ in a few markers |
| `timepoint` | Visit or draw |
| `is_control` | `TRUE` for unstained and FMO tubes, `FALSE` for samples. Write it on every row: a sheet without it declares no controls |
| `fmo_for` | Markers an FMO tube lacks, comma-separated |
| `control_group` | Limits a control to the samples with the same value (a batch or reagent lot) |
| `background_sample` | For a stimulated well, the `sample_id` of its unstimulated well (same donor and stain). Functional cuts are set on that well; see below |
| `blood_volume_ml` | Volume of this draw; with `--total-counts` adds `cells_per_ml` |
| `anchor` | `TRUE` for a batch anchor: cells of one donor, stained and measured again in every batch. Gated and embedded, kept out of every statistic |
| `anchor_set` | Names the donor set, for example `A` and `B`. The maps of `--batch-method anchor` are learned from `A` and tested on the others |
| `cohort` | Usual group column; any column can be the group (`--group-column`) |
| `sex`, `age_years`, `date_of_birth`, `height_cm`, `weight_kg`, `infection_focus` | Subject attributes |
| `wbc_per_ul` | White cell count; adds `cells_per_ul` per population |
| `count.<Population>` | Externally measured absolute count, cells/uL, for that population |
| anything else | Kept as a study variable for `--group-column`, `--batch-column`, `--covariates`, `--clinical-columns` |

Rules:

- Every FCS file needs a row. A file missing from the sheet stops the
  run.
- Rows of one subject must agree on subject attributes. A blank is
  filled from the other rows; a conflict stops the run and is named.
- English and German headers and values are recognised (`Geschlecht`,
  `Patient ID`, `m`/`w`). Add your own under `metadata:` in the config.
- Age is derived from `date_of_birth` against `--reference-date`; set a
  fixed date so ages do not change between runs.

| Error | Fix |
|----|----|
| `these input files are not in the sample sheet` | Add rows, or regenerate with `--write-samples` |
| `conflicting values for the same subject` | Make the named rows agree |
| `duplicate file entries` | One row per file |
| `must contain a 'file' column` | Add it |
| `--samples supersedes ...` | Remove `--sample-map`, `--patient-table` or `--absolute-counts` |

The older three-file input still works and cannot be combined with
`--samples`:

| Option | File |
|----|----|
| `--sample-map` | file, sample, patient, group, `is_control`, `fmo_for`, `control_group` (template: `--write-sample-map`) |
| `--patient-table` | subject attributes keyed by patient, including `wbc_per_ul` and optional `wbc_cv` |
| `--absolute-counts` | counts, wide (row 1 population names, column 1 sample or file); `.xlsx`, `.csv` or `.tsv` |

## Config

[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(``write_template ``=`` ``"data/analysis.yaml"``)`

A list with the same structure can be given instead of a file, for
example
`config = list(populations = list("T cells" = list(CD3 = "above")))`.

Only `populations:` is required. A section left out uses its default,
which the run log names. An option of the call wins over the same
setting in the config.

| Section | Holds |
|----|----|
| `populations:` | each population’s marker rule |
| `samples:` | which sheet column is the group, batch and clinical variables; count unit |
| `thresholds:` | a fixed cut or tail side for one marker in every sample |
| `sample_overrides:` | one sample’s cut for one marker, with who and why |
| `functional_blocks:` | markers measured inside populations |
| `ratios:` | ratios of two populations |
| `gating:` | staining QC limits and singlet band width |
| `metadata:` | extra header spellings and value translations |
| `colors:` | figure colours |

### Populations

``` yaml
populations:
  CD4 T cells:
    CD3: above
    CD4: above
    CD8: below
  Classical monocytes:
    CD14: above
    CD16: below
  Non-classical monocytes:
    CD14: intermediate
    CD16: above
    HLA-DR: above
    CD56: below
  NK cells:
    CD3: below
    CD14: below
    any_of:
      CD56: above
      CD16 without HLA-DR:
        CD16: above
        HLA-DR: below
  Tregs:
    parent: CD4 T cells
    CD25: above
    CD127: below
```

| Rule | Meaning |
|----|----|
| `above` | above this sample’s cut |
| `below` | below it |
| `intermediate` | between the cut and a second density minimum above it; UNAVAILABLE where there is none |
| `any_of:` | any one member; a member is one condition or a named group of conditions |
| `parent:` | the markers are cut on that population’s cells, not on all CD45+ cells; its conditions are inherited. A parent under 200 events gives no cut and the population is UNAVAILABLE there |
| `cuts_across: [A, B]` | this population shares cells with A and B legitimately (NKT-like cells across CD4 and CD8 T cells); their shared cells take the label with more conditions |
| `label: false` | counted in every table, but not used for the single label per cell |
| `pair: {markers: [CD14, CD16], toward: [high, low]}` | a cut along the diagonal of two markers, for populations that overlap on each marker alone and separate only on the two together; each sample’s angle is chosen within 40° of the declared direction at the deepest density valley (`pair_cuts.csv`, `pair_gates_*.png`) |
| `contour: {markers: [CD14, CD16], toward: [high, low]}` | the cells inside one cluster of a two-marker t-mixture fitted per sample (flowClust), the cluster nearest the declared side, gated at its 0.9 contour as openCyto’s `gate_flowclust_2d` does; for subsets that overlap without a density valley between them. Optional `level:` (default 0.9), `k:` (a number of clusters, or a range; default 1 to 4, chosen by BIC) and `nu:` (default estimated) (`contour_cuts.csv`, `contour_gates_*.png`) |

- Names must match `--list-channels` exactly. A population with a marker
  missing from the panel is UNAVAILABLE; an `any_of` member with a
  missing marker is dropped.
- Do not write `CD45: above`. Populations are already inside the CD45+
  gate; a second CD45 cut removes the CD45-dim cells (granulocytes in
  whole blood).
- Do not name a marker a parent gate has already applied.
- `SSC-A` can be used like a marker (`SSC-A: above` for granulocytes).
- A cell matching two definitions, neither inside the other, is labelled
  according to the kind of overlap (`definition_overlaps.csv`, column
  `kind`). When a third declared population is contained in both
  (Monocytes for classical and HLA-DR-low monocytes), they are subsets
  of one lineage cutting across each other, and the cell takes the one
  with more conditions. When none is, two lineages claim the cell (NK
  cells and non-classical monocytes), and it is labelled “Several
  definitions” (`--overlap-label conditions` gives the old
  most-conditions rule). `cuts_across:` declares a legitimate overlap
  where no common population is declared; `--ambiguous-label` labels
  every overlap “Several definitions”.
- A `pair:` cut standardises both markers (median and MAD) on the
  parent’s cells, projects them onto lines within 40° of the declared
  direction, and keeps the line with the deepest density valley. Without
  a valley, the line runs at the declared angle through the corner where
  the two markers’ own CD45+ cuts meet (source `pair_corner`, flagged
  for review): the tail rule needs a negative population, and a
  projection has none. Use it inside a `parent:` that holds only the two
  populations it separates (monocytes for CD14 against CD16). Its values
  are standardised per sample, so it is not in `thresholds_used.csv` and
  never takes part in peer cuts or drift checks.
- A `contour:` fits a mixture of bivariate t distributions to the
  parent’s cells in each sample (flowClust; Lo, Brinkman and Gottardo
  2008), with the number of clusters chosen by BIC and one tail weight
  estimated for all of them, and keeps the cluster nearest the declared
  side: the 90th percentile of the parent on a `high` marker, the 10th
  on a `low` one. Its cells are those inside the contour holding 90% of
  that cluster. Use it where subsets overlap with no valley between
  them, inside a `parent:` that holds only the cells to be split.
  `contour_cuts.csv` records each sample’s number of clusters
  (`k_at_max` when BIC took the largest tried: more were not tried, and
  the cluster kept can change with the range), the cluster’s centre and
  shape, and the share of the parent inside. The uncertainty analysis
  refits the mixture on resampled cells.
- Cells matching no definition are `Other CD45+`.

### Markers measured inside populations

``` yaml
functional_blocks:
  activation:
    markers: [CD69, HLA-DR, CD25]
    require: CD3            # populations defined with CD3: above
  exhaustion:
    markers: [LAG-3, TIM-3, PD-1]
    exclude: [Classical monocytes]
  CD33 on myeloid cells:
    markers: [CD33]
    populations: [Granulocytes, Monocytes]
```

Each block reports median intensity and percent positive per population
and tests them between groups. Percent positive uses a cut derived
inside each population. Scope: `populations:`, else `require:`, else all
but `exclude:`. A marker is never read inside a population its own cut
defines. Declaring this section replaces the built-in blocks
([`?default_functional_blocks`](https://bhagesh-h.github.io/cyRAVEN/reference/default_functional_blocks.md)).

### Ratios

``` yaml
ratios:
  cd4_cd8:
    label: "CD4:CD8 ratio"
    numerator: CD4 T cells
    denominator: CD8 T cells
```

Written to `population_ratios.csv` and tested like a frequency. No
default.

### Sample sheet roles

``` yaml
samples:
  group_column: cohort
  batch_column: acquisition_date
  clinical_columns: [sofa, survival_28d, crp]
  count_unit: cells/uL        # or cells/mL, divided by 1000
```

### QC limits

``` yaml
gating:
  staining_qc:
    min_cd45_pct_of_live: 5
    min_live_pct_of_singlets: 80
  singlet_band:
    mad_k: 3
```

### Metadata and colours

``` yaml
metadata:
  column_map:
    cohort: [cohort, Kohorte, Gruppe, Arm]
  value_translations:
    sex: {m: male, w: female}
colors:
  reference_group: "#0a7d4a"
```

Every colour key:
`system.file("examples", "colors_template.yaml", package = "cyRAVEN")`.

## Controls, compensation and counts

### Unstained and FMO tubes

Add them as rows of the sheet: `is_control = TRUE`, and for an FMO the
markers it lacks in `fmo_for`. A control is used as the reference for a
marker with no density minimum (its 99.5th percentile) and is left out
of every test. `fmo_agreement.csv` compares each derived cut with its
FMO.

| Option | Effect |
|----|----|
| `control_group` column | a control serves only the samples with the same value |
| `--fmo-sets-cut` | an FMO may lower a sample’s cut, so dim positives count as positive |
| `--discover-controls` | a sample failing staining QC may become the unstained reference when the sheet declares no control. Off: a stained sample used as reference removes the population above it |

### Unstimulated wells (intracellular cytokine staining)

A cytokine in a mostly unresponsive population has no density minimum,
so its cut is a tail gate above the negative cells, and the frequency
depends on where that rule puts it. `population_frequencies.csv` names
such cuts in `cuts_without_minimum`. ICS subtracts the frequency in the
unstimulated well of the same donor, and in a multi-site study most such
backgrounds were 0.1% or lower (Maecker et al. 2005,
[doi:10.1186/1471-2172-6-13](https://doi.org/10.1186/1471-2172-6-13)).
To set the cut on that well, give each stimulated well’s row the
unstimulated well’s `sample_id` in `background_sample`. Every
functional-block marker cut within a parent is then set, in those wells
and in the unstimulated well, at the 99.9th percentile of the same
parent in the unstimulated well (at least 1,000 events).
`thresholds_within_parents.csv` keeps the cut the well’s own data gave
as `derived_threshold`, and `population_frequencies.csv` adds
`pct_background` and `pct_minus_background`.

### Compensation

The file’s `$SPILLOVER` matrix is applied by default; the log line says
`applying file $SPILLOVER`. Files without one are used as stored
(spectral, unmixed). To apply another matrix to every file, give a CSV:

`f`` ``<-`` `[`list.files`](https://rdrr.io/r/base/list.files.html)`(``"data/fcs"``, ``"[.]fcs$"``, full.names ``=`` ``TRUE``, recursive ``=`` ``TRUE``)``[``1``]`` ``ff`` ``<-`` ``flowCore``::`[`read.FCS`](https://rdrr.io/pkg/flowCore/man/read.FCS.html)`(``f``, transformation ``=`` ``FALSE``)`` ``sp`` ``<-`` `[`Filter`](https://rdrr.io/r/base/funprog.html)`(`[`Negate`](https://rdrr.io/r/base/funprog.html)`(``is.null``)``, ``flowCore``::`[`spillover`](https://rdrr.io/pkg/flowCore/man/flowFrame-class.html)`(``ff``)``)``[[``1``]``]`` `[`write.csv`](https://rdrr.io/r/utils/write.table.html)`(``sp``, ``"data/spillover.csv"``, row.names ``=`` ``FALSE``)`

    "FITC-A","PE-A","APC-A"
    1,0.034,0.002
    0.011,1,0.020
    0,0.005,1

One column per detector (`$PnN`), row *i* the spillover of detector
*i*’s dye into each detector, ones on the diagonal. A first column of
row names is allowed. The inverse (a compensation matrix) is refused.
Then add `spillover = "data/spillover.csv"` to the call.

| Option | Effect |
|----|----|
| `--spillover file.csv` | apply this matrix to every file instead of `$SPILLOVER` |
| `--single-stains dir/` | single-stain controls; writes `spillover_spreading_matrix.csv` and the checks of each control, `single_stain_controls.csv`. A file named `unstain*` or `autofluor*` is the unstained reference. Not analysed as samples |
| `--compute-spillover` | compute the spillover matrix from the controls in `--single-stains` and use it for every file, see below |
| `--reference-spectra dir/` | AutoSpectral’s `fluorophore_database.csv` and `<instrument>_spectral_reference_library.csv`; writes `panel_spectral_complexity.csv`. Without it an installed AutoSpectral is used, then the libraries in the container images; with neither, skipped |

### Computing the matrix from single stains

For conventional files without a matrix, or to check the one they have:

[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(`` `` ``"data/fcs"``,`` `` samples ``=`` ``"data/samples.csv"``,`` `` config ``=`` ``"data/analysis.yaml"``,`` `` single_stains ``=`` ``"data/single_stains"``,`` `` compute_spillover ``=`` ``TRUE``,`` `` outdir ``=`` ``"results"`` ``)`

The folder holds the single stains and, if there is one, the unstained
control, recorded with the samples’ detector settings, and nothing else.
A control belongs to the detector named in its file name (`PE-Cy7.fcs`,
`Compensation Controls_B 530,2f,30 Stained Control.fcs`), otherwise to
its brightest detector. Every detector that has a marker name in the
samples needs a control; if no detector has one, all do.

Each coefficient is estimated in three ways. A control is used when they
agree within 0.05 and at least 95% of its variation on its own detector
is signal. If a detector has no such control, the run stops before any
analysis:

| File | Content |
|----|----|
| `spillover_matrix.csv` | the matrix used, in the layout `--spillover` reads |
| `spillover_matrix_unconfirmed.csv` | written instead when the run stops. Correct it and pass it with `--spillover` |
| `spillover_controls.csv` | per control: detector, `status` and `reason` |
| `spillover_check.csv` | per pair of detectors: the three estimates, and the file’s own value where it has a matrix |

Controls on cells are refused more often than beads, because cell types
differ in autofluorescence. Look at `spillover_controls.csv` before
replacing a control: some refused ones are usable. How it works: [Read
and
compensate](https://bhagesh-h.github.io/cyRAVEN/articles/about.html#read-and-compensate).

### Absolute counts

| Source | Input | Output |
|----|----|----|
| Counts per population (beads or volumetric) | `count.<Population>` columns in the sheet, cells/uL | `absolute_counts*.csv`, `absolute_counts_qc.png` |
| White cell count | `wbc_per_ul` column | `cells_per_ul` in `population_frequencies.csv` |
| Total yield per draw | `--total-counts yield.xlsx`, joined on `patient_id` and `timepoint` | `cells_absolute`; `cells_per_ml` with `blood_volume_ml` |

### Calibration beads

[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(`` `` ``"data/fcs"``,`` `` samples ``=`` ``"data/samples.csv"``,`` `` config ``=`` ``"data/analysis.yaml"``,`` `` calibration_beads ``=`` ``"beads/rainbow.fcs"``,`` `` calibration_values ``=`` ``"beads/lot.csv"``,`` `` outdir ``=`` ``"results"`` ``)`

`lot.csv`: a `marker` column and one column per bead peak, or long form
(`marker`, `peak`, `value`), from the bead lot sheet. Every intensity is
then in the assigned units. Channels fitting below
`--calibration-min-r2` (0.98) stay in instrument units.

## Adjust the gating

Read `gating_qc.png` and `thresholds_used.csv`. The `source` column says
how each cut was placed:

| `source` | Placed by | Review |
|----|----|----|
| `valley`, `valley_s<k>` | density minimum between negative and positive (`s<k>`: smoothing step under `--adaptive-gates`). Where a marker that defines a population has two minima, the lower one is used only if cells the configuration excludes from that population lie above it less often than the other cells; otherwise the deepest | no |
| `valley_low_peak` | density minimum below a weak bright population (a mode down to 0.5% of the main one’s height, at least 0.2% of events, reaching 1.5 units above the minimum), found where the usual search found none | no |
| `otsu` | Otsu’s split, `--adaptive-gates` | no |
| `tailgate`, `tailgate_upper`, `tailgate_lower` | no minimum: 3.5 robust SD above the main peak (below it with `tail: lower`) | yes |
| `quantile_fallback` | no minimum and no tail gate: a fixed percentile | yes |
| `count_background` | 10 ion counts, on `--platform mass`: the CD45 cut without a usable minimum, and the cut of any marker with no minimum whose main peak lies above 10 counts with most events above them | yes |
| `negative_reference` | `--platform mass`, no minimum: 99.5th percentile of the marker on cells the configuration excludes from every population positive for it (e.g. CD3+ cells, when each such population requires CD3 `below`), where that is higher than the cut the sample gave and leaves fewer such cells among the events above it (otherwise the top of the reference is cell conjugates) | no |
| `control_q995`, `fmo_q995` | 99.5th percentile of the declared control | no |
| `peer_median` | median of the other samples’ cuts, `--peer-cuts`; within a parent, the median of the minima the other samples found there | yes |
| `cd45_valley_fallback` | within a parent with no minimum: the marker’s CD45+ cut, which is a density minimum | if that cut leaves 99% of the parent on one side |
| `cd45_cut_fallback` | within a parent, a tail gate that left more than 99% of the parent on one side: the marker’s CD45+ cut | if that cut also leaves 99% on one side |
| `background_q999` | 99.9th percentile of the same parent in the unstimulated well (`background_sample`) | no |
| `config` | `thresholds:` in the config | no |
| `manual` | `sample_overrides:` in the config | no |

`peer_median`, `robust_z` and `scale_outlier` in the same table compare
each cut with the other samples of its panel; `scale_outlier` (z \> 3.5)
is the first to look at.

The common fixes, with the config entries, are on the [home
page](https://bhagesh-h.github.io/cyRAVEN/#adjust-the-gating). All
gating options:

| Option | Default | Effect |
|----|----|----|
| `--adaptive-gates` | off | try several smoothing widths, the tail rule and Otsu; keep the cut in the deepest gap |
| `--peer-cuts` | off | a sample that cannot place a cut the others can takes their median; each change in `gate_adjustments.csv` |
| `--tissue-column` | a column named `tissue` | peers for `--peer-cuts` are the samples of the same tissue, across groups, or the panel’s samples where a tissue has too few; the live-share check compares samples of the same tissue |
| `--auto-fix-gates` | off | skip a scatter, live or CD45 gate that found no minimum (it would keep a fixed share); implies `--peer-cuts` |
| `--transform` | `arcsinh` | `arcsinh`, `logicle` or `none` |
| `--cofactor` | derived per panel | fixed arcsinh cofactor |
| `--per-marker-cofactor` | off | one cofactor per marker |
| `--cofactor-from-all-events` | off | estimate the cofactor on all events, debris included |
| `--cofactor-from-first-sample` | off | estimate it from the first file only |
| `--logicle-m` | 4.5 | logicle decades |
| `--singlet-mad-k` | 3 | singlet gate width, in MADs below the FSC-H:FSC-A ridge |
| `--viability-marker` | auto | the viability dye’s name |
| `--viability-dead-side` | `upper` | `lower` for a live-cell dye such as calcein-AM |
| `--min-cd45-pct` | 5 | staining QC: minimum CD45+ percent of live cells |
| `--min-live-pct` | unset | staining QC: minimum live percent of single cells; unset, reported only |
| `--include-qc-failed` | off | keep samples that failed staining QC in every stage |
| `--keep-margin-events` | off | keep saturated events (capped at the declared range) instead of removing them; `margin_events.csv` counts them |
| `--fmo-sets-cut` | off | see Controls |

## Options for common tasks

Add these to the call.

| Task | Add |
|----|----|
| Compare groups | `group_column = "cohort", reference_group = "Healthy controls"` |
| Repeat samples per patient | `paired_column = "patient_id", condition_column = "timepoint"` (both required) |
| Clinical scores and outcomes | `clinical_columns = c("sofa", "survival_28d", "crp")` |
| Adjust for covariates | `covariates = c("age", "sex"), reference_date = "2025-01-01", rank_ancova = TRUE` |
| Several acquisition days | `batch_column = "acquisition_date"` |
| Correct the batch (embedding only) | `batch_column = "acquisition_date", correct_batch = TRUE` |
| The same with one donor measured in every batch | `batch_column = "acquisition_date", correct_batch = TRUE, batch_method = "anchor"` |
| Every figure per visit | `split_by_timepoint = TRUE` |
| Donors with missing visits | `paired_column = "patient_id", condition_column = "timepoint", mixed_model = TRUE` |
| Mass cytometry | `platform = "mass"`, with `spillover = "data/spill.csv"` for a matrix measured on beads |
| Check the unmixing against the raw files | `raw_files = "data/raw"` |
| Compare with FlowJo gates cell by cell | `manual_membership = "data/manual", manual_map = "data/map.csv"` |
| Populations the config does not list | `cluster = TRUE, explain_clusters = TRUE` |
| Unsupervised analysis beside the declared one | `cluster = TRUE, explore = TRUE` (output in `results/11_explore/` and `results/explore_report.html`) |
| Let the two inform each other | `cluster = TRUE, explore = TRUE, maybe_learn = TRUE` |
| No config yet | `explore_only = TRUE`, without `samples` and `config` |
| Rare populations in the UMAP | `subsample = "rare"` |
| Gates for FlowJo or the instrument | `export_gates = TRUE, flowjo_export = TRUE` |
| The cells left after each step, as FCS files | `export_filtered_fcs = "all"`, or only some: `singlets,live,cd45`. The final CD45+ cells are written without the option |
| The gated cells in CATALYST, Spectre or cyCONDOR | `export_catalyst = TRUE`, `export_spectre = TRUE`, `export_cycondor = TRUE` |
| Labels from another tool | `external_labels = "data/labels.csv", export_gates = TRUE` |
| Count-model test beside the rank tests | `edger = TRUE` |
| Less memory | `max_events_per_file = 300000, cells_per_sample = 6000, max_cells = 150000, no_session = TRUE, export_filtered_fcs = "none"` |
| Faster | `threads = 8, read_threads = 4, no_session = TRUE, umap_fast = TRUE, export_filtered_fcs = "none"` |
| Record a reference run | `write_baseline = "results/baseline.rds"` |
| Test a later run against it | `baseline = "previous/baseline.rds", fail_on_drift = TRUE` |

Run one analysis at a time. A run that is killed because the memory is
full writes no report.

## Options that change reported numbers

Off by default. Each is recorded in `run_manifest.txt`; say so when you
report a result.

| Option | Changes | Read first |
|----|----|----|
| `--transform logicle`, `--per-marker-cofactor`, `--cofactor` | every threshold | `gating_qc.png` |
| `--adaptive-gates` | thresholds where another rule finds a deeper gap | `thresholds_used.csv` |
| `--peer-cuts`, `--auto-fix-gates` | the cuts and gates they replace or skip | `gate_adjustments.csv` |
| `--drop-unstable-events` | counts in affected files | `acquisition_qc_impact.csv` |
| `--peacoqc` | counts in files PeacoQC flags | `peacoqc_summary.csv` |
| `--subsample rare` | which cells are embedded | `sampling_weight` in `cells_umap.csv` |
| `--correct-batch` | marker values in the embedding and clustering | `batch_group_confounding.csv` |
| `--calibration-beads` | the units of every intensity | `calibration.csv` |
| `--max-events-per-file` | detection limits, in proportion | `lod_pct`, `loq_pct` |

## Every option

In command-line spelling, see [The call](#the-call).

### Input and templates

| Option | Default | Effect |
|----|----|----|
| `--dir` | none | folder of FCS files |
| `--files` | none | comma-separated paths, or a quoted glob |
| `--recursive` | off | search subfolders |
| `--pattern` | `[.]fcs$` | file name regex |
| `--exclude` | compensation controls | path regex to drop; `''` keeps all |
| `--max-events-per-file` | all | events read per file, sampled evenly |
| `--platform` | `fluorescence` | `mass` for mass cytometry, see [Mass cytometry](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.html#mass-cytometry-cytof) |
| `--outdir` | `results` | output folder |
| `--samples` | none | sample sheet |
| `--config` | built-in | config YAML |
| `--demo DIR` |  | write the demo cohort and exit |
| `--write-samples FILE` |  | write a sheet covering every file and exit |
| `--write-template FILE` |  | write the annotated config template and exit |
| `--write-sample-map FILE` |  | write a three-file-format sample map and exit |
| `--write-config FILE` |  | derive cofactors and cuts, write them as YAML and exit; needs `--outdir`. Its `thresholds_derived` are not read by any run |
| `--list-channels` | off | list channels and the names to use, and exit |
| `--check` | off | validate inputs from headers only, and exit |
| `--ignore-channels` | none | channels to drop before anything else |
| `--panel-optional-markers` | none | markers that do not define the panel |
| `--reference-date` | today | date for age from date of birth |
| `--sample-map`, `--patient-table`, `--absolute-counts` | none | three-file input |
| `--total-counts` | none | total yield per draw |
| `--spillover` | none | spillover CSV for every file; with `--platform mass`, one measured on single-stained beads |
| `--raw-files` | none | folder with the raw files of unmixed spectral data; writes `unmixing_residual.png`, see [Checking the unmixing](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.html#checking-the-unmixing-against-the-raw-files) |
| `--single-stains` | none | single-stain folder for the spreading matrix |
| `--compute-spillover` | off | compute the spillover matrix from `--single-stains`; conventional data only |
| `--reference-spectra` | installed AutoSpectral, or the container’s copy | library spectra for the expected spreading |
| `--calibration-beads`, `--calibration-values`, `--calibration-min-r2` | none, none, 0.98 | bead calibration |

### Gating

See [Adjust the gating](#adjust-the-gating).

### Uncertainty and detection limits

| Option | Default | Effect |
|----|----|----|
| `--no-uncertainty` | off | skip gate uncertainty and detection limits |
| `--uncertainty-boot` | 100 | bootstrap replicates per cut (50 or more) |
| `--uncertainty-max-events` | 20000 | events per replicate; larger parents are resampled m-out-of-n and rescaled |
| `--lod-events` | 20 | events below which a population is not detected; a marker with fewer events above its cut in every sample is named in the log |
| `--loq-events` | 50 | events below which it is detected but not quantified |

### Acquisition quality

| Option | Default | Effect |
|----|----|----|
| `--no-acquisition-qc` | off | skip the stability check over time |
| `--acquisition-bins` | 40 | time intervals per file |
| `--acquisition-mad-k` | 5 | robust z that flags an interval |
| `--drop-unstable-events` | off | remove flagged intervals |
| `--peacoqc` | off | remove events PeacoQC flags (needs the PeacoQC package and a Time channel) |
| `--no-spreading` | off | skip the spillover spreading report |
| `--spreading-max-samples` | 8 | samples used for it |

### Embedding and clustering

| Option | Default | Effect |
|----|----|----|
| `--cells-per-sample` | 20000 | cells per sample in the UMAP |
| `--max-cells` | 200000 | total cap; samples below the common level keep all their cells |
| `--no-equalise` | off | do not cap every sample at the lower-quartile count |
| `--umap-markers` | lineage list | markers for the UMAP |
| `--umap-markers-all` | off | every eligible marker |
| `--umap-scale` | `auto` | `none`, `range`, `robust`, `zscore`; `auto` is `none` under logicle or per-marker cofactors, else `range` |
| `--n-neighbors` | 30 | UMAP neighbours |
| `--min-dist` | 0.3 | UMAP minimum distance |
| `--umap-fast` | off | parallel UMAP optimisation; different coordinates |
| `--subsample` | `uniform` | `rare` weights by inverse density |
| `--save-umap-model`, `--umap-model` | none | save a model, or project into a saved one |
| `--threads` | all cores | UMAP and bootstrap threads |
| `--read-threads` | 1 | files read at once; memory scales with it |
| `--cluster` | off | FlowSOM clustering and its agreement with the gates |
| `--cluster-k`, `--cluster-grid` | 12, 10 | metaclusters, SOM grid side |
| `--auto-subcluster-k` | off | subclusters per population by silhouette |
| `--explain-clusters` | off | two-marker gates for clusters no population covers; needs `--cluster` |
| `--explain-max-clusters`, `--explain-max-depth` | 4, 4 | limits for it |

### Explore mode

| Option | Default | Effect |
|----|----|----|
| `--explore` | off | unsupervised analysis of all single cells, in `11_explore/` |
| `--explore-only` | off | only that; needs no sheet or config |
| `--maybe-learn` | off | explore uses the declared cuts; the declared run gets `spec_gaps.csv` |
| `--explore-k`, `--explore-qc-k`, `--explore-grid` | 20, 20, 10 | clusters, QC clusters, SOM grid side |
| `--explore-neighbors`, `--explore-min-dist` | 30, 0.1 | its UMAP |
| `--explore-cells-per-sample`, `--explore-max-cells` | 6000, 150000 | its cell caps |
| `--explore-markers`, `--explore-exclude` | all eligible, none | its channels |
| `--no-explore-qc`, `--explore-keep-dead` | off, off | skip its debris and dead-cell screen, or keep dead cells |
| `--no-explore-equalise` | off | do not equalise cells per sample after its QC |
| `--explore-min-retained` | 0.05 | ignore a QC that keeps less than this share |
| `--no-explore-spec` | off | skip `explore_suggested_spec.yaml` |

### External labels and export

| Option | Default | Effect |
|----|----|----|
| `--external-labels` | none | CSV: sample, event number in the file (from 1), label |
| `--external-max-labels` | 6 | labels gated |
| `--transfer-max-donors`, `--transfer-max-cells` | 8, 20000 | leave-one-donor-out folds, cells per fold |
| `--export-gates` | off | Gating-ML 2.0 and vertex tables for learned gates; per sample, the declared populations’ gates (`09_exports/xml/declared_gates/`) |
| `--export-cell-labels` | off | every gated event’s labels, `cell_labels.csv.gz` |
| `--export-filtered-fcs` | `cd45` | the events left after a step as FCS files, in `10_filtered_fcs/`: any of `margins`, `acquisition`, `leukocytes`, `singlets`, `live`, `cd45`, `populations`, or `all`; `none` writes no files |
| `--filtered-values` | `stored` | values in those files: `stored` (as in the original, with its spillover matrix) or `compensated` (linear, the matrix removed) |
| `--export-catalyst` | off | CD45+ cells for CATALYST, in `09_exports/catalyst/<panel>/`: compensated FCS files, `panel.csv`, `md.csv`, and `cyraven_sce.rds` |
| `--export-spectre` | off | CD45+ cells for Spectre, in `09_exports/spectre/<panel>/`: one CSV per sample and `sample_table.csv` |
| `--export-cycondor` | off | CD45+ cells as the object cyCONDOR works on, `09_exports/cycondor/<panel>/cyraven_fcd.rds` |
| `--flowjo-export` | off | UMAP-annotated FCS |
| `--flowjo-outdir`, `--flowjo-no-concat`, `--flowjo-no-groups` | `<outdir>/09_exports/flowjo`, off, off | its folder and files |

### Statistics

| Option | Default | Effect |
|----|----|----|
| `--group-column`, `--reference-group` | `cohort`, first | groups and the reference |
| `--min-group-n` | 3 | smallest group tested |
| `--no-group-tests` | off | keep the grouping, test nothing |
| `--p-adjust-display` | `raw` | p shown in figures: `raw` or `BH` (both in the CSVs) |
| `--covariates` | `age,sex` | confounders screened |
| `--rank-ancova` | off | covariate-adjusted rank ANCOVA |
| `--clinical-columns` | none | sheet columns tested against every population |
| `--paired-column`, `--condition-column` | none | paired design |
| `--mixed-model` | off | mixed-effects abundance model for repeated measures; donors with missing visits stay in. Needs `--paired-column` and `--condition-column` |
| `--mixed-random` | none | one more random effect, for example the acquisition day |
| `--mixed-bootstrap` | 199 | bootstrap samples for its p-value; the smallest p is 1/(n+1) |
| `--state-test` | `rank` | marker state test: `rank` or `limma` |
| `--edger` | off | edgeR abundance test |
| `--edger-test`, `--edger-norm`, `--edger-nested` | `lrt`, `none`, off | `ql` test, `TMM` normalisation, patient block |
| `--no-differential-state`, `--no-compositional`, `--no-parametric`, `--no-confounding`, `--no-threshold-drift` | off | skip that analysis |
| `--manual-frequencies`, `--manual-map` | none | compare with manual gating (CSV: `sample_id`, `population`, `percent`, `parent`); writes `manual_agreement.csv` |
| `--manual-membership` | none | compare with manual gates cell by cell, see [FlowJo workspace](https://bhagesh-h.github.io/cyRAVEN/articles/advanced.html#comparing-with-a-flowjo-workspace-cell-by-cell) |

### Batch

| Option | Default | Effect |
|----|----|----|
| `--batch-column` | `$DATE` where it varies | batch column |
| `--correct-batch` | off | align markers across batches (embedding and clustering only) |
| `--batch-method` | `quantile` | `quantile`, `cluster`, or `anchor` (maps learned from the samples marked `anchor`; not refused when batch and group overlap) |
| `--batch-cluster-k` | 10 | clusters for `cluster` |
| `--batch-max-cramers-v` | Cohen’s large | refuse correction above this batch-group association |
| `--batch-pooled-goal` | off | align to all cells pooled |
| `--force-batch-correction` | off | correct even when refused |

### Baseline, report and session

| Option | Default | Effect |
|----|----|----|
| `--write-baseline`, `--baseline` | none | record a run, test a later one against it |
| `--fail-on-drift` | off | exit non-zero on drift, after all output is written |
| `--no-report` | off | skip `report.html` |
| `--report-images` | `embed` | `link` keeps figures as files beside the report |
| `--no-miflowcyt` | off | skip `miflowcyt.md` |
| `--other` | off | draw `Other CD45+` on the UMAPs |
| `--no-heatmaps`, `--no-marker-group-umaps` | off | skip those figures |
| `--split-by-timepoint` | off | figures per visit |
| `--overlap-label` | `ambiguous` | cells claimed by two competing definitions: `ambiguous` labels them “Several definitions”, `conditions` gives the one with more conditions |
| `--ambiguous-label` | off | label every overlap of definitions not nested “Several definitions”, cross-cutting subsets included |
| `--allow-bead-controls` | off | use a declared control whose scatter is as tight as beads (`scatter_core.csv`); refused by default |
| `--no-session` | off | skip `session_state.RData` (large, slow, no results depend on it) |
| `--keep-exprs` | off | keep expression matrices in the session |
| `--seed` | 42 | random seed |

Logging: `options(cyRAVEN.verbose = "none")`, `"inform"` (default) or
`"debug"`.

## Command line and container

The container holds R 4.4.3, a dated CRAN snapshot, Bioconductor 3.20,
cyRAVEN with all optional packages, and the reference spectra for
spectral panels. A run reads only the files you give it and needs no
network. Its command takes the options in the spelling of the tables
above; `--help` lists them. After the setup [below](#docker):

``` bash
docker run --rm \
  -v "$PWD/data:/data:ro" -v "$PWD/results:/results" \
  cyraven:0.99.0 \
  --dir /data/fcs --recursive \
  --samples /data/samples.csv \
  --config /data/analysis.yaml \
  --outdir /results
```

The same with Singularity or Apptainer (write `singularity` for
`apptainer` if that is what your system has):

``` bash
mkdir -p results
apptainer run --bind "$PWD/data:/data:ro,$PWD/results:/results" cyraven.sif \
  --dir /data/fcs --recursive \
  --samples /data/samples.csv \
  --config /data/analysis.yaml \
  --outdir /results
```

Only the start of a command differs:

| Docker | Singularity or Apptainer |
|----|----|
| `docker run --rm` | `apptainer run` |
| `-v "$PWD/data:/data"`, once per folder | `--bind "$PWD/data:/data"`, more folders after a comma |
| `cyraven:0.99.0` | `cyraven.sif` |
| `docker run --rm --entrypoint Rscript ... cyraven:0.99.0 -e '...'` | `apptainer exec ... cyraven.sif Rscript -e '...'` |
| `-e NAME=value` | `--env NAME=value` |

Paths in flags are paths inside the container. `--outdir` must be inside
a mounted folder. In PowerShell write `${PWD}` and end continued lines
with a backtick.

### Docker

``` bash
docker pull bhagesh/cyraven:0.99.0
docker tag bhagesh/cyraven:0.99.0 cyraven:0.99.0   # a shorter name
```

To build the image from source (15 to 30 minutes):

``` bash
git clone -b source https://github.com/bhagesh-h/cyRAVEN
cd cyRAVEN
docker build -t cyraven:0.99.0 -f inst/scripts/Dockerfile .
```

### Singularity or Apptainer

For clusters without Docker. Convert the Docker image:

``` bash
apptainer pull cyraven.sif docker://bhagesh/cyraven:0.99.0
```

Or build the container from its definition file, without the Docker
image (15 to 30 minutes, about 10 GB of temporary space):

``` bash
git clone -b source https://github.com/bhagesh-h/cyRAVEN
cd cyRAVEN
apptainer build cyraven.sif inst/scripts/cyraven.def
```

- You run as yourself. Your home and the current folder are visible
  without `--bind`, so paths of your own system work too:
  `--dir "$PWD/data/fcs" --outdir "$PWD/results"`.
- The results folder has to exist before it can be bound.
- R packages, `.Rprofile` and `.Renviron` in your home are ignored.
- It uses 4 threads unless you set `OMP_NUM_THREADS` or `--threads`.
- In a batch job, ask for the memory the run needs: a run stopped for
  memory writes no report.

### Without a container

An installed package has the same command:

``` bash
Rscript "$(Rscript -e 'cat(system.file("scripts", "cyraven.R", package = "cyRAVEN"))')" --help
```

## Session information

[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`` ``#> R version 4.6.2 (2026-10-29)`` ``#> Platform: x86_64-pc-linux-gnu`` ``#> Running under: Ubuntu 26.04.1 LTS`` ``#> `` ``#> Matrix products: default`` ``#> BLAS: /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 `` ``#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so; LAPACK version 3.12.0`` ``#> `` ``#> locale:`` ``#> [1] LC_CTYPE=C.UTF-8 LC_NUMERIC=C LC_TIME=C.UTF-8 `` ``#> [4] LC_COLLATE=C.UTF-8 LC_MONETARY=C.UTF-8 LC_MESSAGES=C.UTF-8 `` ``#> [7] LC_PAPER=C.UTF-8 LC_NAME=C LC_ADDRESS=C `` ``#> [10] LC_TELEPHONE=C LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C `` ``#> `` ``#> time zone: UTC`` ``#> tzcode source: system (glibc)`` ``#> `` ``#> attached base packages:`` ``#> [1] stats graphics grDevices utils datasets methods base `` ``#> `` ``#> other attached packages:`` ``#> [1] cyRAVEN_0.99.0 BiocStyle_2.42.0`` ``#> `` ``#> loaded via a namespace (and not attached):`` ``#> [1] gtable_0.3.6 jsonlite_2.1.0 dplyr_1.2.1 compiler_4.6.2 `` ``#> [5] BiocManager_1.30.27 tidyselect_1.2.1 Biobase_2.74.1 cytolib_2.26.0 `` ``#> [9] optparse_1.9.1 jquerylib_0.1.4 systemfonts_1.3.6 scales_1.4.0 `` ``#> [13] textshaping_1.1.0 yaml_2.3.12 fastmap_1.2.0 RProtoBufLib_2.26.0`` ``#> [17] ggplot2_4.0.5 R6_2.6.1 generics_0.1.4 knitr_1.53 `` ``#> [21] BiocGenerics_0.60.1 tibble_3.3.1 bookdown_0.48 desc_1.4.3 `` ``#> [25] bslib_0.12.0 pillar_1.11.1 RColorBrewer_1.1-3 rlang_1.3.0 `` ``#> [29] flowCore_2.26.0 cachem_1.1.0 xfun_0.64 fs_2.1.0 `` ``#> [33] sass_0.5.0 S7_1.0.1 otel_0.3.0 cli_3.6.6 `` ``#> [37] withr_3.0.3 pkgdown_2.2.1 magrittr_2.0.5 digest_0.6.39 `` ``#> [41] grid_4.6.2 lifecycle_1.0.5 S4Vectors_0.52.1 vctrs_0.7.4 `` ``#> [45] evaluate_1.0.5 glue_1.8.1 farver_2.1.2 ragg_1.6.0 `` ``#> [49] stats4_4.6.2 rmarkdown_2.33 matrixStats_1.6.0 tools_4.6.2 `` ``#> [53] pkgconfig_2.0.3 htmltools_0.5.9`
