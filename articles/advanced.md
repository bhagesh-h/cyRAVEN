# Advanced

Explore mode, quality checks, all output files, the statistical tests,
and data exchange with FlowJo, CATALYST, Spectre and cyCONDOR.

## Explore mode

Clusters the single cells of every file over every eligible channel,
with no population list. Output goes to `<outdir>/11_explore/` and
`<outdir>/explore_report.html`; nothing else changes (a test runs the
demo with and without `--explore` and compares every declared output
byte for byte).

### Run it

Beside the declared analysis:

[`run_cyraven`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)`(`` `` ``"data/fcs"``,`` `` samples ``=`` ``"data/samples.csv"``,`` `` config ``=`` ``"data/analysis.yaml"``,`` `` group_column ``=`` ``"cohort"``,`` `` reference_group ``=`` ``"Healthy controls"``,`` `` cluster ``=`` ``TRUE``,`` `` explore ``=`` ``TRUE``,`` `` outdir ``=`` ``"results"`` ``)`

This page gives options in the spelling of the command line. In R,
`--maybe-learn` is `maybe_learn = TRUE`; see [Inputs and
options](https://bhagesh-h.github.io/cyRAVEN/articles/options.html#the-call).

| Variant | Add |
|----|----|
| Name clusters from the declared per-sample cuts, and get `spec_gaps.csv` back | `--maybe-learn` |
| No config or sheet yet: FCS files only | `--explore-only` instead of `--explore`, drop `--samples` and `--config` |
| Cluster on chosen markers | `--explore-markers CD3,CD4,CD8,CD19,CD56` |
| Leave channels out | `--explore-exclude FSC-A,SSC-A,LiveDead` |
| Embed every cell, debris included | `--no-explore-qc` |
| Keep the dead-cell cluster | `--explore-keep-dead` |

All explore options are in [Inputs and
options](https://bhagesh-h.github.io/cyRAVEN/articles/options.md).

### What it does

| Step | Detail |
|----|----|
| Cells | single cells (scatter and singlet gates); no CD45 or viability gate |
| Channels | every eligible channel, scatter and viability included |
| QC | SOM nodes (100 on a 10 × 10 grid) are called `saturated` (top percentile in most channels: aggregates), then `debris` (CD45 low) or `dead` (viability high). Basis per node in `explore_qc_clusters.csv`. A QC keeping under 5% of cells is ignored and the run flagged |
| Debris and naming without `--maybe-learn` | cuts placed on each sample by the declared rule (valley, else tail gate); debris is below the file’s CD45 debris reference (99.5th percentile of CD45 on events the scatter gate rejects) |
| Naming with `--maybe-learn` | each cell called against its own sample’s declared cut; a cluster’s phenotype (`CD19+ HLA-DR+ CD3-`) lists markers it is clearly positive or negative for, and omits mixed ones |
| Equalising | cells re-equalised per sample after QC |
| Statistics | donor-level, the same [`stats_group_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_group_comparison.md) as the declared path; every row carries the batch-group verdict |
| Excluded samples | samples failing staining QC are kept, with `staining_qc_verdict` as a column |

### Which population a cluster corresponds to

`explore_cluster_identity.csv` and `.png` match each cluster to a
declared population by F1, the harmonic mean of precision (share of the
cluster that is the population) and recall (share of the population in
the cluster), as in Weber and Robinson (2016). Calls: `confident` at F1
≥ 0.5, `partial`, `no clear match`. A cluster that is 70% or more
`Other CD45+` is `undescribed`; one that is half or more is never
`confident`.

`explore_cluster_subsets.csv` names each cluster from its own marker
profile: the most specific immune subset the panel can define that the
profile meets, with `margin`, the smallest distance from the positivity
cut. Subsets needing markers the panel lacks are named in the log. These
names attach to clusters and never change the declared specification.

`explore_cluster_heatmap.png` shows the fraction of each cluster
positive for each marker, not medians.

### With `--maybe-learn`

`spec_gaps.csv` is written to the run directory:

| `issue` | Meaning |
|----|----|
| `population spans several clusters` | the label covers distinct phenotypes; its total can stay flat while a subset moves |
| `cluster no declared population covers` | a population the config does not list |

### Statistics catalogue

Written on every run:

| File | Content |
|----|----|
| `statistical_methods.csv` | common methods (t, Welch, ANOVA, Tukey, repeated measures, Mann-Whitney, Kruskal-Wallis, Dunn, chi-squared, Bonferroni, diffcyt), whether this run computed each, and why |
| `normality_tests.csv` | Shapiro-Wilk per population and group, Brown-Forsythe across groups, on the logit scale (`tested_on`). Shapiro-Wilk on 4-10 donors has little power; a non-significant result is not evidence of normality |

## Diagnostics, in reading order

`report.html` presents them in this order. Most problems show up in
steps 1 to 3.

| \# | Read | Look for | Then |
|----|----|----|----|
| 0 | `--check` output | unmatched marker names, files missing from the sheet, a group with one level | fix the inputs |
| 0a | `compensation_status.csv` | files with different `status`; `no effect` or `unknown` on conventional data; `flags` | supply a matrix with `--spillover`, or export the files again with theirs |
| 0b | `mass_events.csv` (`--platform mass`) | `normalised` other than `yes`; `bead_drift` above 1.3; a file with far fewer cells or singlets than the others | normalise with the beads first; look at that file in `recon_diagnostics.png` |
| 0c | `mass_spillover_positive.csv` (`--platform mass`) | a marker that defines a population with a high `pct_explained` | supply a bead matrix with `--spillover`, or define the population with another marker |
| 1 | `gating_qc.png`, `recon_diagnostics.png` | a cut on the side of a peak instead of in the gap | adjust the gating |
| 1a | `acquisition_qc.csv`, `.png`, `acquisition_qc_impact.csv` | clogs, bubbles, drift over time | compare `pct_delta_if_cleaned` with `u_pct_points`; `--drop-unstable-events` only if it is larger |
| 1b | `spreading_receivers.csv`, `spreading_pairs.csv` | a marker with no minimum in most samples and high spreading received | a panel design problem: change the fluorochrome, not the gate |
| 1c | `residual_spillover_pairs.csv` | `too much subtracted`: median SSI below -1 and a slope among the source-positives | correct that pair’s spillover value or reference control; the cut of the receiver moves with it |
| 1d | `unmixing_qc.csv`, `.png`, `unmixing_qc/<sample>.png` | a sample whose `verdict` starts with `check` | compare its matrix, reference controls and acquisition day with the others’; look at the named pairs in its own figure before trusting its populations |
| 1e | `unmixing_residual.png` (`--raw-files`) | a dye whose leftover has the same shape in every sample | its reference control does not match the stain: another lot, beads against cells, or a degraded tandem. Record it again and unmix again |
| 1f | `spread_positive_check.csv` (`--single-stains`) | a population with a high `pct_within_spread` for a marker it `required` | part of it can be background widened by `main_source`. Confirm with an FMO before reporting it |
| 2 | `staining_qc.csv`, `lineage_staining.csv` | failed samples; a lineage marker with no positive cells in one sample (`suspect_failed_stain`) | a failed sample is excluded; a flagged lineage stain is only reported: check its gating page and leave the sample out if the stain failed |
| 3 | `population_marker_heatmap.png` | a population not expressing what its definition requires (outlined) | the gate behind it is wrong |
| 4 | `threshold_drift_stats.csv`, `.png` | a marker whose cuts differ between groups | differences in its populations are partly definitional |
| 5 | `threshold_uncertainty.csv`, `uncertainty_budget.csv`, `frequency_uncertainty.png` | low `bootstrap_valley_rate`; uncertainty bars as wide as the spread between samples | the variation may come from the position of the cut instead of biology |
| 5a | `detection_limits.png`, `detection` column | populations below the limit of quantification | acquire more events; do not test them |
| 6 | `cluster_gate_agreement_*.csv` (`--cluster`) | a cluster of unlabelled cells; a label across several clusters; a label much smaller than the cluster it dominates | a missing population; a coarse definition; a misplaced cut |
| 7 | `gate_transferability_summary.csv` (`--external-labels`) | `f1_min` | the lowest F1 of any donor, which shows how poorly the gate can perform on a new donor |
| 7a | `label_disagreement.csv`, `label_disagreement_donors.csv` (`--external-labels`) | a label with a high `share_disagree`; a donor whose `ppv` for a label is below the others’ | look at that donor’s cut for the label. The model may also be seeing a shifted stain or real biology |
| 8 | `cluster_gate_proposals.csv` (`--explain-clusters`) | held-out against resubstitution metrics | a large gap is overfitting |
| 9 | `confounding_diagnostics.csv` | `confounder_risk` | a covariate that differs between groups and tracks the outcome within them |
| 9a | `clinical_variables_correlation.png` | correlated clinical variables | their results are related; do not count them as separate findings |
| 10 | `acquisition_design_checks.csv`, `batch_group_confounding.csv`, `batch_mixing_stats.csv`, `marker_batch_drift.csv` | `shared_dates` of 0; Cramér’s *V*; iLISI against its null; `emd_over_mad` and `worst_pair` | no shared day, or high *V*: batch and group cannot be separated |
| 11 | `specification_conformance.csv` (`--baseline`) | `fail` or `not comparable` | do not pool with the baseline run until checked |
| 12 | `run_manifest.txt`, `miflowcyt.md` | the record of the run | complete the `TO BE COMPLETED` sections of `miflowcyt.md` |

Notes:

- **Controls.** A declared control is checked before use: a control
  whose 99.5th percentile sits in a bright tail is replaced by a cut
  from its negative mode and lower spread (the lower of the two is
  used); a minus control brighter than the sample in its own channel is
  refused (`controls_refused.csv`). Unstained and minus-multiple tubes
  lack the spreading of the full stain, so their cuts are permissive on
  channels in `spreading_receivers.csv`; only an FMO is a full
  reference.
- **Batch.** `--correct-batch` maps each marker across batches by
  quantiles, per study group towards the mean of its batches
  (`--batch-pooled-goal` restores the pooled goal).
  `--batch-method cluster` fits one map per cell type, clustering on a
  whole-file-aligned copy so the clusters are not the batches.
  Correction is refused above the Cramér’s *V* limit, before the method
  is read, and applies to the embedding, clustering and gate-cluster
  agreement only. `batch_correction.csv` records what ran or why it was
  refused.
- **Anchors.** An anchor is one donor’s cells, stained and measured
  again in every batch, so a difference between its batches is
  technical. With `--batch-method anchor` one map per batch and marker
  is learned from the samples marked `anchor` in the sheet and applied
  to every sample of the batch. No study sample enters the fit, so the
  correction also runs when batch and group coincide. Every batch needs
  an anchor, or nothing is corrected.
  - Use anchors like the study samples: the same tissue, preparation and
    stimulation. Maps learned on resting cells carried over poorly to
    stimulated cells in our test.
  - Mark a second donor as `anchor_set` `B`. It stays out of the fit,
    and its rows in `anchor_qc.csv` (`role` is `held out`) show whether
    the maps help. A positive `change_pct` means that marker got worse.
  - `anchor_frequencies.csv` is written whenever anchors and a batch
    column are given. Its CV is the technical error of each population’s
    percentage; a group difference smaller than that needs care.
- **Conformance.** Cuts are compared in instrument units, carried back
  through each run’s transform. The baseline holds summaries and the
  specification, no patient data, and can be version-controlled.
- **Failures.** Analyses after the core outputs are wrapped
  individually: one failing logs a warning and leaves the rest.

## Every output file

### The results folder

Each file is in `<outdir>/<step>/<format>/`: the part of the run that
wrote it, then its extension (`csv`, `png`, `xml`, …). The reports and
the files a script loads directly stay at the top: `report.html`,
`explore_report.html`, and the `.rds`, `.gz`, `.uwot` and `.RData` files
(`cell_labels.csv.gz`, `event_filter.csv.gz`, `baseline.rds`, a saved
UMAP model).

| Folder | Holds |
|----|----|
| `00_run/` | the record of the run: `run_manifest.txt`, `run_outputs.txt`, `miflowcyt.md`, `suggested_config_next_run.yaml`, `spec_gaps.csv` |
| `01_input/` | reading the files: compensation or unmixing, detector settings, saturated events, acquisition stability, PeacoQC, `png/unmixing_qc/<sample>.png` |
| `02_gating/` | cuts and gates: `thresholds_used.csv`, `gate_counts.csv`, `gating_qc.png` and `png/gating_qc/<sample>.png`, controls, spreading, gate uncertainty |
| `03_qc/` | staining, lineage, batch, drift and confounding checks; agreement with manual gating |
| `04_populations/` | `population_frequencies.csv`, composition, marker intensity, functional blocks, ratios |
| `05_clinical/` | the patient table as read, and the clinical figures |
| `06_embedding/` | UMAP, `png/marker_umaps_by_group/`, clusters and cluster gates |
| `07_counts/` | absolute and total cell counts |
| `08_statistics/` | the tests between groups and timepoints, and `statistical_methods.csv` |
| `09_exports/` | Gating-ML files (`xml/declared_gates/` per sample), and `catalyst/`, `spectre/`, `cycondor/` and `flowjo/`, laid out as those programs read them |
| `10_filtered_fcs/` | the filtered FCS files (`fcs/06_cd45/<sample>.fcs`) and their index |
| `11_explore/` | `--explore` |
| `12_by_timepoint/` | `--split-by-timepoint`, one folder per visit under each format |

A folder exists only when the run wrote into it. Each file is written
into its folder as the run makes it, so the folders fill while the run
goes. The tables below give the file names. A rerun into a folder from a
version without this layout removes the files the earlier run listed
that it does not write again.

### Quality control

| File | Content |
|----|----|
| `gating_qc.png` | every cut on its sample’s density |
| `recon_diagnostics.png` | scatter, singlet and hierarchy gates per sample |
| `staining_qc.csv` | per sample: verdict and reason, CD45+ share of live, live share of singlets (`pct_live_of_singlets`), `pct_live_if_dominant_dead`, `pct_margin_removed`, `margin_flag`; `live_share_outlier` where the live share is more than 15 points from the median of the same panel and tissue |
| `lineage_staining.csv` | per sample and lineage marker: share above the panel’s reference cut, cohort median, `suspect_failed_stain` |
| `margin_events.csv` | per file: saturated events removed or capped, events saturated in scatter only (`scatter_saturated_kept`, kept), events above a declared range that is too low (kept), events below range (counted, not removed), linearised channels, compensation applied |
| `margin_composition.csv` | per sample and lineage marker, where 20 or more events were removed as saturated: the share above the cut among removed and among kept events, and `enrichment`; above 2 the removal took one kind of cell |
| `lineage_conflicts.csv` | per sample: events above the cuts of two or three lineages the config keeps apart (`pct_two_plus`, `pct_three_plus`), the most frequent pair, the share over pairs whose cuts are at a density minimum or from a control (`pct_two_plus_measured`, warned above 2%), and the share saturated in scatter |
| `mass_events.csv` | `--platform mass`: per file, whether it says it was normalised, beads found and their drift, cells, events removed by DNA and by the pulse parameters, singlets |
| `mass_cuts.csv` | `--platform mass`: every bead, DNA, event length and Gaussian parameter cut, in ion counts, with the rule that placed it |
| `mass_spillover_positive.csv` | `--platform mass`: per sample, population and marker, the positive cells that would fall below the cut without spillover (`pct_explained`), the channel adding most of it, and `basis`: `upper bound`, or `supplied matrix` with `--spillover` |
| `mass_spillover_pairs.csv` | `--platform mass`: per channel pair that can exchange spillover, its route, the route’s maximum on beads, the slope in the cells and the limit used |
| `compensation_status.csv` | per file: `method` (`unmixing` for spectral instruments, `compensation` when a spillover matrix was applied, `not known` otherwise), `status` (`applied`, `no effect` when the matrix is zero off its diagonal, `declared unmixed`, `not applied`, `unknown`), largest coefficient and its pair, negative coefficients, coefficients above 1, condition number, `matrix_id` (files with the same matrix) with `matrix_n_dates` and `matrix_span_days`, largest difference from the median matrix; `flags` names what to check |
| `thresholds_used.csv` | per sample and marker: `threshold`, `source`, `needs_review`, cofactor, `derived_threshold`, `derived_source`, `peer_median`, `robust_z`, `scale_outlier`; `override_reason`, `override_by` when overrides exist |
| `thresholds_within_parents.csv` | cuts for populations with `parent:`, with `source`; where the cut was taken from outside the parent (`background_q999`, `peer_median`), `derived_threshold` is the cut the parent’s own events gave |
| `threshold_scale_qc.csv` | per panel and marker: median, range, outliers, fallbacks (when any cut is an outlier) |
| `gate_adjustments.csv` | each gate skipped and cut replaced by `--auto-fix-gates` / `--peer-cuts`: `threshold_not_applied`, `action`, `pct_of_parent_kept`, `reason` |
| `detector_settings.csv` | per file and channel: voltage, gain, cytometer, serial; the log notes files whose settings differ |
| `scatter_core.csv` | per file: area of the FSC-A/SSC-A core (a control as tight as beads is refused as a reference); how the FSC-A cut was placed (`fsc_cut_source`, `skipped_no_debris` where the events below it are cells) and the debris test’s signal and numbers |
| `definition_overlaps.csv` | per sample: cells meeting two definitions neither inside the other; `kind` `cross_cut` (a declared population is contained in both) or `competing` (none is) |
| `overlap_resolution.csv` | per sample and set of competing definitions: how many shared cells got which label |
| `population_purity.csv` | per sample, population and lineage marker of a definition that could claim its cells: share above the cut, `valley_inside` (a density minimum inside the population) |
| `pair_cuts.csv`, `pair_gates_*.png` | per sample and `pair:` cut: the two markers, the parent, the chosen angle (`angle_at_limit` when it is the edge of the range tried: one marker separates the populations, and a single-marker cut may serve), the valley’s relative depth, how many angles had a valley, the cut and its source (`pair_corner` where no valley placed it), and the line on the two markers’ scale |
| `contour_cuts.csv`, `contour_gates_*.png` | per sample and `contour:`: the two markers, the parent, whether a mixture could be fitted, the number of clusters BIC chose (`K`; `k_at_max` when it is the largest tried), the kept cluster’s weight, centre and t scale matrix on the analysis scale, the estimated `nu`, the contour `level` and its squared Mahalanobis distance `d2_cut`, the target the cluster was chosen nearest to, and the share of the parent inside |
| `acquisition_qc.csv`, `.png`, `acquisition_qc_bins.csv`, `acquisition_qc_impact.csv` | stability over time, per interval, and what removing the flagged intervals would change |
| `peacoqc_summary.csv` | `--peacoqc`: events removed per file and per check |
| `fmo_agreement.csv` | derived cut against its FMO, in units of its uncertainty (`distance_in_u` empty where the control set the cut) |
| `controls_refused.csv` | controls not used, and why |
| `spreading_pairs.csv`, `spreading_receivers.csv` | spillover spreading per channel pair and per receiver; `trend_rho` screens for compensation or unmixing errors; `expected_hotspot` is the library spectra’s prediction for the pair |
| `panel_spectral_complexity.csv`, `panel_unmatched_fluorochromes.csv` | from the instrument’s reference spectra (AutoSpectral’s library, read at run time; the container images hold it): per fluorochrome pair the cosine similarity and hotspot, the panel’s `complexity_index`, and the channels with no library spectrum |
| `residual_spillover_pairs.csv`, `residual_spillover_samples.csv` | per ordered pair: CompensAID’s Secondary Stain Index on the run’s own cuts (`median_ssi` in the brightest segment, `median_ssi_first_segment` in the dimmest, samples below -1 and above 1), AutoSpectral’s residual slope on the linear scale and its `coverage`, the slope among the source-positives and its z (`median_trend_z`), and the verdict (`too much subtracted`, `too little subtracted, or co-expression`, `not identifiable: co-expression`, `lower` or `higher background without a trend`, `no residual`) |
| `unmixing_qc.csv`, `.png` | per sample: pairs measured, pairs with too much subtracted (`n_over_subtracted`), pairs whose residual the other samples do not share (over and under), the worst of them, acquisition date, `verdict`. A verdict that starts with `check` needs at least three sample-specific pairs and more of them than 3.5 scaled MAD above the panel’s median; five samples are needed to compare. No sample is removed |
| `unmixing_qc/<sample>.png` | one figure per sample named in `unmixing_qc.csv` or with a flagged matrix in `compensation_status.csv`. Top: how far each marker shifts in cells bright for another one, in standard deviations of the negative cells; large dot this sample, grey dots the others, 0 is right. Below: the marker’s signal in cells negative, dim, middle and bright for the other marker, beside a typical sample. Standing above each other: right. Stepping left: too much subtracted. Stepping right: too little, or cells that carry both markers; a separate second hump is usually such a cell type |
| `unmixing_residual.csv` | `--raw-files`: per sample the raw file found, `status` (`computed`, or why not), `linear_error` (how exactly one matrix returns the unmixed values), the signal left per event (`rmse_median`, `rmse_p99`, `residual_pct_median`), `pc1_share` (how much of it is one shared spectrum, as a missing dye or unmodelled autofluorescence would leave) and `matrix_id` |
| `unmixing_residual_dyes.csv`, `unmixing_residual.png` | `--raw-files`: per sample and dye the signal left per unit of the dye as a share of its reference spectrum (`residual_share`, with its standard error), and the detector where it is largest. `readable` is `FALSE` for a dye with too little signal |
| `spread_positive_check.csv` | `--single-stains`: per sample, population and marker, the positive cells above the cut by less than twice the spreading they receive, and the dye adding most of it |
| `autofluorescence_qc.csv` | files with extracted autofluorescence channels (`AF color 1`, `AF`): median and 95th percentile per sample, in all CD45+ cells and per population. Levels compare between samples only when the same autofluorescence reference was used to unmix them |
| `autofluorescence_spill.csv`, `autofluorescence_spill_samples.csv` | the residual spillover screen with the autofluorescence channel as source and each marker as receiver. `falls`: the marker drops below its negatives in proportion to autofluorescence, which expression cannot do, so it was probably subtracted in excess. `rises`: it was left in the marker, or these cells express the marker. The source’s cut is the 95th percentile of the CD45+ cells, a convention |
| `autofluorescence_index.csv` | files unmixed by AutoSpectral: cells per autofluorescence spectrum (`AF Index`), per sample and population |
| `spillover_spreading_matrix.csv` | `--single-stains`: per control and receiver, Nguyen’s `ss`, the coefficient `spill` and its `spill_se`, both with scatter-matched negatives (`ss_scatter_matched`, `spill_scatter_matched`), and against an unstained control (a file named `unstain*` or `autofluor*`) AutoSpectral’s `secondary_spill` and `secondary_ssi` |
| `single_stain_controls.csv` | `--single-stains`: per control, `status` `used` or `refused` with the `reason` (fewer than 200 positive or negative events, no signal, saturated), `warnings`, and `particle` (`bead-like` when its scatter core is ten times tighter than the samples’) |
| `spillover_matrix.csv`, `spillover_controls.csv`, `spillover_check.csv` | `--compute-spillover`: the matrix, the check of each control (`signal_share`, `largest_difference`, `status`, `reason`), and per pair the estimates (`main_population`, `all_events`, `medians`) beside the file’s own value (`file_value`) |
| `calibration.csv` | `--calibration-beads`: bead fit per channel |

`source` values: see [Inputs and
options](https://bhagesh-h.github.io/cyRAVEN/articles/options.html#adjust-the-gating).
Control-based sources: `control_q995` (unstained), `fmo_q995` (FMO),
`fmm_q995` (minus-multiple); `_valley_rejected` means the sample had a
minimum and the control put the cut higher; `fmo_q995_valley_lowered`
(`--fmo-sets-cut`) that an FMO put it lower.

### Uncertainty and detection

| File or column | Content |
|----|----|
| `threshold_uncertainty.csv` | per cut: sampling and method components, `u_combined`, valley depth, `bootstrap_valley_rate`. `NA` where it cannot be computed (a control-supplied cut). A `pair:` cut adds a row `direction of <channel>`: the bootstrap spread of its chosen direction in degrees, each replicate choosing the direction again; a `pair_corner` cut’s offset is propagated from its two markers’ cuts. A `contour:` adds a row `fit of <channel>`: the bootstrap spread of the parent’s share inside the contour when the mixture is refitted on resampled cells (K chosen again each time; the share of replicates choosing the same K is in `bootstrap_valley_rate`) |
| `uncertainty_budget.csv`, `.png` | each cut’s contribution to each population’s uncertainty; for a `pair:` cut, its offset and, as `direction of <channel>`, its direction (the line turned by plus and minus that spread); for a `contour:`, `fit of <channel>`, the spread of each population over the refitted replicates (the level itself is declared and adds nothing) |
| `frequency_uncertainty.png` | per-sample frequencies with their uncertainty |
| `detection_limits.png` | samples per population clearing each limit |
| `u_pct_points` | placement uncertainty of a frequency |
| `u_counting_pct_points` | counting uncertainty (Wilson half-width) |
| `u_total_pct_points` | both, in quadrature |
| `u_n_terms_missing` | cuts that contributed no term |
| `lod_pct`, `loq_pct`, `detection` | 20 and 50 events as a percent of the parent, and which side the value is on |

### Abundance and expression

| File | Content |
|----|----|
| `population_frequencies.csv` | per sample and population: `count`, `pct_of_cd45_pos`, uncertainty, detection; `cuts_without_minimum`, the cuts behind it that no density minimum placed; `cut_on_spread_receiver`, those of them on a channel that receives substantial spreading; `overlaps_with`, definitions of other lineages that match the same cells; `cut_unstable`, defining cuts the resampling barely found; `parent_is_all_live`, the CD45 gate was skipped and the percentage is of live cells; `pct_background` and `pct_minus_background` with `background_sample`; `cells_per_ul` with a white cell count; `cells_absolute`, `cells_per_ml` with `--total-counts` |
| `gate_counts.csv` | events at each gate level |
| `population_marker_mfi.csv` | per sample, population and marker: `median_asinh` (analysis scale, also under logicle), `mfi` (instrument units), `pct_positive` (cut derived inside the population), `positive_cut`, `cut_scope`, `cut_source`, `cut_needs_review` |
| `population_mfi_summary.csv` | median over donors of each sample’s median, with IQR, overall and per group |
| `population_composition.csv`, `_by_timepoint.csv` | each population’s share of the embedded cells (one label per cell, so shares sum to 100), per group and per marker |
| `functional_markers.csv` | the functional blocks |
| `population_ratios.csv` | declared ratios |
| `populations_unavailable.csv` | populations a sample cannot score, and why |
| `cell_labels.csv.gz` | `--export-cell-labels`: every gated event’s labels and event number |
| `population_frequencies.png`, `population_marker_heatmap.png`, `population_mfi_heatmap.png`, `population_mfi_dotplot.png`, `population_mfi_heatmap_by_group.png`, `cohort_composition_heatmap.png` | figures (see [Gallery](https://bhagesh-h.github.io/cyRAVEN/articles/gallery.html)) |

`count` is an event count and scales with acquisition time; report
`pct_of_cd45_pos` or absolute counts. `mfi` is in the instrument’s
units: compare it between runs only at the same settings.
`population_frequencies.csv` scores overlapping definitions (“CD3 pos”
includes CD4 T cells); composition tables give each cell one label.

### Embedding

| File | Content |
|----|----|
| `cells_umap.csv` | per cell: coordinates, sample, `file_event`, population, panel; `sampling_weight` under `--subsample rare` |
| `umap_overview.png`, `umap_overview_by_group.png`, `umap_markers.png`, `umap_density.png`, `umap_density_by_group.png`, `umap_composition.png`, `umap_multigraph_overlay.png` | figures |
| `marker_umaps_by_group/` | one UMAP per marker, pooled and split by every category |
| `umap.model`, `umap.model.meta.rds` | `--save-umap-model`; projection refuses data missing the model’s markers |
| `sample_ordination.png` | samples placed by their composition |

### Tests

| File | Content |
|----|----|
| `design_feasibility.csv` | per group: `n_samples`, `n_donors`, `will_be_tested`, `valid_unpaired`, `reason`. Read first |
| `group_comparison_stats.csv` | abundance between groups, per population |
| `group_differences.png` | Cliff’s delta against −log10 p, with the smallest p the design can reach |
| `group_comparison.png` | per-sample distributions per population |
| `marker_state_stats.csv`, `marker_state.png` | marker median and percent positive per population |
| `marker_state_stats_limma.csv` | `--state-test limma` |
| `functional_markers_stats.csv`, `population_ratios_stats.csv` | blocks and ratios between groups |
| `compositional_clr_stats.csv`, `compositional_concordance.csv` | centred log-ratio tests and their agreement with the percentage tests |
| `edger_abundance_stats.csv` | `--edger` |
| `paired_comparison_stats.csv`, `population_trajectories.png` | `--paired-column` with `--condition-column` |
| `mixed_abundance_stats.csv` | `--mixed-model`: binomial GLMM per population, every sample, donor (and `--mixed-random`) as random intercepts; one row per coefficient (logit scale, 95% Wald interval) and per tested term (likelihood ratio, `p_bootstrap` with `--mixed-bootstrap`, BH per term), with `singular` and the fit’s warnings |
| `covariate_adjusted_stats.csv` | `--rank-ancova`, labelled `EXPLORATORY`, or `NOT FITTED` with the reason |
| `parametric_tests.csv`, `posthoc_tests.csv` | Welch/Student t or Welch/one-way ANOVA on the logit, with assumption checks and `recommended`; Games-Howell, Tukey, Dunn |
| `subcluster_marker_shifts.csv` | pooled-event marker shifts, effect sizes only |
| `manual_agreement.csv`, `manual_agreement_samples.csv` | `--manual-frequencies`: bias, median absolute error, Bland-Altman limits, Lin’s CCC |
| `manual_agreement_events.csv` | `--manual-membership`: per sample and population the events in the manual gate, in cyRAVEN’s and in both, precision, recall, F1, the F1 inside the nearest shared parent, and the first gate at which the two part |

### Diagnostics

| File | Content |
|----|----|
| `threshold_drift_stats.csv`, `.png` | cuts against group |
| `threshold_batch_drift.csv` | cuts against batch |
| `confounding_diagnostics.csv` | covariate imbalance, outcome association (partial Spearman, group fixed), `confounder_risk` |
| `acquisition_design.csv` | one row per `$DATE`: samples, controls, per-group and per-timepoint counts, declared batch levels |
| `acquisition_design_checks.csv` | groups sharing no date with the reference; a group acquired wholly outside the reference group’s dates; a declared batch level spanning several dates; days from samples to the nearest control acquisition |
| `drift_over_time.csv`, `.png` | inside the reference group (first visit on a longitudinal sheet): each cut, abundance and population intensity against acquisition date; Spearman’s rho, Theil-Sen slope per 30 days with a bootstrap interval, change over the span in SD; the figure is a Levey-Jennings chart of the cuts |
| `shared_day_sensitivity.csv` | each group against the reference on acquisition days holding both (van Elteren, permutation p): days, samples used of all, within-day and unstratified median differences, `min_attainable_p`; a group sharing no day is named as not separable. Not run on repeated measures |
| `drift_over_time_outside.csv` | samples of other groups acquired outside the reference group’s dates, to which the trend cannot be carried over |
| `batch_mixing_stats.csv`, `batch_diagnostic.png` | iLISI against a permutation null; a second row for `acquisition_date` when the declared batch spans several dates |
| `batch_group_confounding.csv` | Cramér’s *V* with group and timepoint, correction verdict |
| `marker_batch_drift.csv` | Earth Mover’s distance per marker between batches, `emd_max`, `emd_over_mad`, `worst_pair` |
| `populations_by_batch.png` | each population’s abundance per batch |
| `batch_correction.csv` | `--correct-batch`: method, *V*, reason |
| `anchor_qc.csv` | `--batch-method anchor`: distance between batches per anchor donor and marker, before and after |
| `anchor_frequencies.csv` | anchors in the sheet: mean, SD and CV of each population over the batches |

### Clinical variables (`--clinical-columns`)

| File | Content |
|----|----|
| `clinical_variables_correlation.png` | the variables against each other. Read first |
| `clinical_association.csv`, `.png` | per population and variable: test, n, `n_patients`, `repeated_measures` (tested within patients), effect with 95% interval, p, BH p, `underpowered` |
| `clinical_association_markers.csv`, `.png` | the same against marker medians |
| `clinical_effects_<variable>.png` | effects with intervals, ordered |
| `clinical_<variable>.png` | the data behind one variable |
| `clinical_landscape.png` | all samples, variables and populations on one grid |
| `clinical_variables_not_tested.csv` | variables that could not be tested, and why |

### Clustering and learned gates

| File | Content |
|----|----|
| `unsupervised_clusters.csv`, `.png` | `--cluster`: cluster per cell |
| `cluster_gate_agreement_clusters.csv`, `_populations.csv` | dominant label and purity per cluster; recovery per population |
| `subcluster_k_selection.csv` | `--auto-subcluster-k` |
| `cluster_gate_proposals.csv`, `cluster_gate_polygons.csv`, `cluster_gate_strategy_<k>.png` | `--explain-clusters` |
| `external_label_gates.csv`, `external_label_polygons.csv`, `external_label_strategy_<label>.png`, `label_disagreement.csv`, `label_disagreement_donors.csv` | `--external-labels` |
| `gate_transferability.csv`, `gate_transferability_summary.csv` | F1 per held-out donor; read `f1_min` |
| `*.gatingml.xml`, `*_polygons_linear.csv` | `--export-gates`: Gating-ML 2.0 on the analysis scale (`fasinh` or `logicle` declared); vertices in linear units, edges subdivided |
| `declared_gates/<sample>.gatingml.xml` | `--export-gates`: per sample, the gates its declared populations were counted through, with its own cuts: scatter (FSC-A, SSC-A), singlet (FSC-H / FSC-A as a `fratio` dimension), live, CD45, then each population under CD45+ (one-marker conditions as a `RectangleGate`, a `pair:` line as a `PolygonGate`, a `contour:` as an `EllipsoidGate`, `any_of` as a `BooleanGate`). Events removed before gating (margin events, PeacoQC, subsampling) are not regions and are not in it, and the capping `--keep-margin-events` applies is not either. `--export-filtered-fcs` writes the cells themselves, with those removals applied |

To apply a Gating-ML file that references the files’ own compensation
with flowCore and flowUtils, use flowCore 2.25 or later, or the cyRAVEN
image.

### Filtered FCS files (`--export-filtered-fcs`)

Every run writes the cells its results are based on:
`10_filtered_fcs/fcs/06_cd45/` has one file per sample with the events
that passed all gates up to CD45+. `all` adds the other steps and each
population, `none` writes no files. Each folder has one file per sample
under the same name, so it opens as a data set on its own.

| Folder or file | Events |
|----|----|
| `fcs/01_margins/` | after removal of events saturated at the top of a channel’s range |
| `fcs/02_acquisition_qc/` | after `--drop-unstable-events` or `--peacoqc`; absent when neither was given |
| `fcs/03_leukocytes/`, `fcs/04_singlets/`, `fcs/05_live/`, `fcs/06_cd45/` | after each gate of the hierarchy. The counts equal `gate_counts.csv` |
| `fcs/pop_<population>/` | `populations`: the CD45+ cells of one declared population. Populations can overlap |
| `csv/filtered_fcs_index.csv` | per sample and step: events before and after, the file (relative to `fcs/`), or why none was written. Every step is counted, also those not requested |
| `event_filter.csv.gz` (top of the results folder) | per event read: its position in the original file (from 1) and the first step that removed it, `kept` for CD45+ cells |

- The rows are copied from the original file. Nothing is transformed.
- `--filtered-values stored` (default) keeps the stored values and the
  spillover matrix. Use it for FlowJo and other programs that
  compensate.
- `--filtered-values compensated` writes linear compensated values
  without the matrix. Use it for programs that read the values as they
  are, such as CATALYST’s `prepData()` and Spectre’s `read.files()`.
- The keywords `CYRAVEN_STEP`, `CYRAVEN_PARENT_FILE`,
  `CYRAVEN_PARENT_EVENTS`, `CYRAVEN_VALUES` and `CYRAVEN_COMPENSATION`
  record where a file came from.
- With `--max-events-per-file` the files hold the events the run read.
  Leave it out to filter the whole files.
- Integer channels stored on a log scale are written linear, because FCS
  allows no log amplification for floating-point data.
- A file takes 4 bytes per event and channel: about 160 MB for a million
  events with 40 channels. The log gives the total before writing.
- A later run with `--recursive` skips these files when the results lie
  inside the data folder, and says so. To analyse them, give their
  folder as `--dir`.
- A second run into the same folder first removes the files of the first
  one. With `none`, files from an earlier run stay in place.

### CATALYST, Spectre and cyCONDOR (`--export-catalyst`, `--export-spectre`, `--export-cycondor`)

All hold the CD45+ cells of every scored sample, without declared
controls. See [Using cyRAVEN with CATALYST and
Spectre](#using-cyraven-with-catalyst-and-spectre) and [Using cyRAVEN
with cyCONDOR](#using-cyraven-with-cycondor).

| File | Content |
|----|----|
| `09_exports/catalyst/<panel>/fcs/<sample>.fcs` | compensated linear values of the markers every sample carries, without a spillover matrix |
| `09_exports/catalyst/<panel>/panel.csv` | `fcs_colname`, `antigen`, `marker_class` (`type`: a declared population is defined by it; `state`: only a functional block names it; `none`: neither), and the arcsinh `cofactor` (empty under logicle) |
| `09_exports/catalyst/<panel>/md.csv` | `file_name`, `sample_id`, `condition`, `patient_id`, and `batch` and `timepoint` when given |
| `09_exports/catalyst/<panel>/cyraven_sce.rds` | a `SingleCellExperiment` with linear values, transformed values, labels and UMAP. Needs the Bioconductor package SingleCellExperiment, which the image has |
| `09_exports/spectre/<panel>/data/<sample>.csv` | per cell: `<channel>_<marker>` (compensated, linear), `<channel>_<marker>_asinh` or `_logicle`, sample variables, `Population` (one label per cell), a 0/1 column per population, `file_event`, `UMAP_X` and `UMAP_Y` where the cell was embedded |
| `09_exports/spectre/<panel>/sample_table.csv` | per file: sample, group, patient, batch, timepoint, cells |
| `09_exports/cycondor/<panel>/cyraven_fcd.rds` | the object cyCONDOR works on: transformed values of the markers every sample carries, sample variables, labels, and the UMAP. Reading it needs only base R |

### Counts

| File | Content |
|----|----|
| `absolute_counts_raw.csv` | the supplied counts exactly as read |
| `absolute_counts.csv`, `.png`, `absolute_counts_qc.png`, `absolute_counts_stats.csv` | counts per sample and population, a log-scale tile per value (read before the tests), group tests |
| `total_counts_raw.csv`, `total_counts.csv`, `total_counts_qc.png` | `--total-counts` as read, as matched, and on a log axis |
| `absolute_vs_share.png` | share and absolute number side by side |

`cells_absolute` is dual-platform (this run times another instrument’s
count): interlaboratory CVs of 20-33%, against 10-16% for
single-platform bead counts.

`--absolute-counts` sheets: first row header, first column the sample,
every numeric column a population. A header cell with `uL`/`µL` means
cells/uL, `mL` means cells/mL (divided by 1000); none, assumed cells/uL
and logged. Rows match `patient_id`, then file name (case, `.fcs` and
`copy` ignored; suffix match after a delimiter). A key matching two
files is not used.

### Per visit (`--split-by-timepoint`)

`12_by_timepoint/png/<level>/` holds the figure set for each visit, on
the same embedding and cuts, with no tests drawn. The paired views
(`timepoint_trajectories_*.png`, `timepoint_subset_balance.png`,
`timepoint_marker_intensity.png`) are in `08_statistics/png/`.

### Explore (`11_explore/`)

| File | Content |
|----|----|
| `explore_report.html` (top of the results folder) | self-contained report. Start here |
| `explore_cluster_identity.csv`, `.png` | best-matching declared population by F1, with precision, recall, `pct_catch_all`, `call` |
| `explore_cluster_subsets.csv` | subset named from the cluster’s own profile, with `margin` |
| `explore_cluster_profile.csv` | size, phenotype, fraction positive and median per channel |
| `explore_cluster_mfi.csv`, `explore_cluster_composition.csv` | MFI and share per cluster |
| `explore_qc_clusters.csv` | QC call and basis per node |
| `explore_cluster_abundance.csv`, `explore_cluster_stats.csv` | per donor per cluster; group tests with the batch-group verdict |
| `explore_cells.csv` | per cell: sample, `event_index` (row among the events explore read), `file_event` (the event’s number in the FCS file, the key `--external-labels` joins on), cluster, coordinates |
| `explore_vs_populations.csv`, `explore_findings.csv`, `explore_population_split.csv` | against the declared labels (with `--maybe-learn`) |
| `explore_suggested_spec.yaml` | a draft specification, never used automatically |
| `explore_provenance.csv` | every choice made, and on what basis |
| `spec_gaps.csv` (`00_run/`) | `--maybe-learn` |
| `suggested_config_next_run.yaml` (`00_run/`) | the declared specification plus a draft entry per uncovered cluster |

### Record and report

| File | Content |
|----|----|
| `run_manifest.txt` | versions, commit, command, options, input files, status |
| `gate_counts.partial.csv`, `population_frequencies.partial.csv` | counts and percentages, written before the gate-uncertainty step and deleted when STEP 7 writes the full tables. Left in a folder, they mean the run stopped after scoring the populations; `run_manifest.txt` and the log say how |
| `run_outputs.txt` | the files this run wrote in the folder. A completed rerun in the same folder removes the files on the previous list that it does not write again, and logs them; files no run listed are left alone |
| `miflowcyt.md` | the run against the ISAC MIFlowCyt checklist; instrument details from the FCS keywords, missing ones written as `not recorded in the FCS file` |
| `report.html` | every figure and table, numbered and searchable, self-contained; written for failed runs too, with the error first |
| `patient_metadata_english.csv` | patient table after translation |
| `09_exports/flowjo/` | `--flowjo-export`: open `_ALL_SAMPLES.fcs`, plot UMAP-1 against UMAP-2, decode with `population_codes.csv` |
| `config_derived.yaml` | `--write-config` |

`report.html`: search with `/` or Ctrl+K; tables sort, filter and export
to CSV as shown; figures zoom and download at full size. Under each
table, “What the columns mean” explains every column; the same text
appears when the mouse is over a column heading. The report says
“unmixing” for spectral data and “compensation” where a spillover matrix
was applied. Tables over 8 MB are named, not embedded
(`options(cyRAVEN.report_table_max_mb = )`). `--report-images link`
keeps figures as files beside it.

## Statistics

| Question | Method | Unit | Function |
|----|----|----|----|
| Abundance between groups | exact Wilcoxon rank-sum (2 groups), Kruskal-Wallis (3+; permutation when the chi-squared is conservative), Cliff’s delta, BH | sample | [`stats_group_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_group_comparison.md) |
| Paired samples | Wilcoxon signed-rank, matched-pairs rank-biserial | patient | `--paired-column` |
| Marker state within a population | the same on median and percent positive, BH within each measure | sample | [`stats_marker_state()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_marker_state.md) |
| Compositional artefact | centred log-ratio re-test, classified `robust_to_composition`, `raw_only__possible_composition_artefact`, `clr_only__was_masked_by_composition` | sample | [`clr_frequencies()`](https://bhagesh-h.github.io/cyRAVEN/reference/clr_frequencies.md), [`compositional_concordance()`](https://bhagesh-h.github.io/cyRAVEN/reference/compositional_concordance.md) |
| Parametric equivalent | Welch t / Welch ANOVA on the empirical logit, assumptions on residuals | sample | `parametric_tests.csv` |
| Count model | edgeR GLM on exclusive-label counts, diffcyt-DA-edgeR defaults | sample | `--edger` |
| Moderated marker state | limma, donor-blocked when paired, BH and Benjamini-Bogomolov | sample | `--state-test limma` |
| Confounding | imbalance plus partial Spearman with group fixed | sample | [`stats_confounding()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_confounding.md) |
| Covariate adjustment | rank ANCOVA, exploratory | sample | `--rank-ancova` |
| Clinical variables | Spearman (numeric), Wilcoxon + Cliff’s delta (2 levels), Kruskal-Wallis + epsilon-squared (3+), 95% percentile bootstrap intervals; the same on ranks within patients where the variable changes between their samples; BH within each variable | patient for patient-constant columns, sample within patient otherwise | [`stats_clinical_association()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_clinical_association.md) |
| Batch | iLISI with permutation null, Cramér’s *V* | cell, descriptive | [`batch_mixing_report()`](https://bhagesh-h.github.io/cyRAVEN/reference/batch_mixing_report.md) |
| Gate artefact | threshold drift, gate-cluster agreement | sample and cell | [`stats_threshold_drift()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_threshold_drift.md), [`cluster_gate_agreement()`](https://bhagesh-h.github.io/cyRAVEN/reference/cluster_gate_agreement.md) |
| Difference vs gate uncertainty | `difference_over_gate_u`, `difference_over_total_u` | sample | [`annotate_gate_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/annotate_gate_uncertainty.md) |
| Shifts inside a subcluster | effect sizes, no p-value | cell | [`stats_subcluster_shifts()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_subcluster_shifts.md) |

Reading a result, in order: adjusted p, then the effect size, then
`difference_over_gate_u` and `difference_over_total_u` (below 1: the
groups differ by less than the cut moves, or than the count’s noise),
then `threshold_drift_stats.csv` for the markers involved.

Details:

- **Smallest reachable p.** A two-sided Wilcoxon with n1 and n2 samples
  cannot go below `2 / choose(n1 + n2, n1)`: 0.016 at 4 against 5, 0.024
  at 3 against 6, 0.0022 at 6 against 6. `group_differences.png` draws
  it per comparison.
- **Logit.** log((p + e) / (1 − p + e)), e the smallest non-zero
  proportion; means are reported back as percentages. Log concentrations
  for cells/uL.
- **Post-hoc.** Games-Howell and Tukey p are already adjusted over the
  population’s pairs; Dunn’s is not (`p_value_adjusted_over_pairs`).
  `p_adjusted_BH` adjusts within each test across populations and pairs.
- **Multiplicity.** BH within each test family; median and percent
  positive are separate families.
- **Effect sizes.** Differences, not ratios, on transformed scales (they
  can be negative). Epsilon-squared is `H / (n - 1)`, unsigned.
  Bootstrap intervals use 2000 resamples from a fixed seed, are
  approximate below about nine observations, and are not written below
  six.
- **Underpowered.** Clinical tests on fewer than ten samples are marked
  `underpowered`; a null result there says little.
- **Mixed model, opt-in.** `--mixed-model` fits diffcyt’s binomial GLMM
  form for abundance over visits, with every sample and a
  parametric-bootstrap p; see `mixed_abundance_stats.csv`. On a 13-donor
  null simulation the chi-squared p rejected 7-18% at 0.05 and the
  bootstrap 2-5%.
- **Clinical variable that changes between visits.** The samples of a
  patient are compared with each other, on ranks with the patient held
  fixed (the repeated-measures correlation of [Bland & Altman
  1995](https://doi.org/10.1136/bmj.310.6977.446) and [Bakdash &
  Marusich 2017](https://doi.org/10.3389/fpsyg.2017.00456)). Taken as
  independent samples, 14 to 27% of simulated tests without an
  association gave p \< 0.05; within patients 4 to 6%. Fewer than 3
  residual degrees of freedom are not tested.
- **Small cohorts.** There is no published guidance for statistics on
  fewer than 20 donors, so the choice of methods here does not follow a
  published standard.
- **Not implemented.** CytoGLMM for marker expression and beta
  regression.

Sources: Weber and others (2019, *Commun Biol* 2:183) for one value per
sample; Warton and Hui (2011, *Ecology* 92:3) and Seiffert and others
(2024, *Front Mol Biosci* 11:1335174) for the logit; Rothman, Greenland
and Lash (2008) for confounding; Tomczak and Tomczak for
epsilon-squared, as in
[`rstatix::kruskal_effsize()`](https://rpkgs.datanovia.com/rstatix/reference/kruskal_effsize.html);
REMARK (*BMC Medicine* 2012) for effects with intervals.

## Checking the unmixing against the raw files

``` bash
--dir unmixed/ --raw-files raw/
```

For spectral data unmixed by ordinary least squares (SpectroFlo’s
default). Each unmixed file is paired with its raw file by the events
themselves, so the names need not match. cyRAVEN recovers the matrix
that was used and reports what it left unexplained.

- **A shape shared by the samples** (`unmixing_residual.png`): that
  dye’s reference does not match the stain.
- **`pc1_share` high in one sample**: one spectrum the matrix does not
  hold.
- **More than one `matrix_id`**: the samples were not unmixed alike.

It cannot see an error made of the panel’s own spectra, such as a
reference contaminated by another dye of the panel: that moves signal
between markers and leaves no residual. `residual_spillover_pairs.csv`
looks for it. Weighted unmixing and autofluorescence chosen per cell
(AutoSpectral) use no single matrix, and their files are refused. Export
every unmixed channel, extracted autofluorescence included: one left out
reads as a misfit.

## Comparing with a FlowJo workspace, cell by cell

`--manual-frequencies` compares percentages. Two gatings can give one
percentage from different cells, and a percentage does not show where
they part. With the workspace both can be read:

``` bash
# once, on a computer with Docker; inst/scripts/ in the source
manual_from_flowjo.sh lab.wsp manual/ fcs/*.fcs
```

This runs [GateLab](https://github.com/david-priest/GateLab) (MIT
licence) at a fixed version in a container and writes one 0/1 column per
population and event. Then name which manual gate is which:

    manual_population,cyraven_population
    Singlets,singlets
    Live,live
    CD3+,T cells
    Singlets > Live > CD3+ > CD4+,CD4 T cells

A manual population is named by its path, or by its last part where only
one has it. The gates before the populations are `leukocytes`,
`singlets`, `live` and `CD45+`.

``` bash
--manual-membership manual/ --manual-map map.csv
```

In `manual_agreement_events.csv`:

- **`f1`** is the overlap of the two gates: 1 for the same cells, 0 for
  none.
- **`first_divergent_gate`** is the first gate from the top with an F1
  below 0.95. If it is not the population itself, look there first.
- **`f1_in_shared_parent`** counts only events that both gatings put
  into the parent: how well the population’s own cuts agree.

GateLab’s counts are checked against FlowJo’s. A gate that differs by
more than 0.5% of its parent was not reproduced and is not compared
(`status`).

## Mass cytometry (CyTOF)

``` bash
--dir normalised/ --platform mass --samples samples.csv --config analysis.yaml
```

Use files that are already normalised to their beads, by the instrument
software or by CATALYST, and debarcoded if the samples were barcoded.
cyRAVEN does not normalise. Write marker names in the config as the
panel’s labels, without the metal: `170Er_CD3` is `CD3`.
`--list-channels` prints the names.

What replaces the scatter and singlet gates, per file:

| Step | Cut on | Placed at |
|----|----|----|
| Beads removed | 140Ce, if the panel puts no antibody on it | below the bead cluster |
| Debris removed | DNA intercalator (193Ir, else 191Ir) | the minimum below the cells, else 3 SD below their peak |
| Doublets removed | DNA | the minimum above the singlets, else 3 SD above their peak |
| Doublets and poor ion clouds removed | event length; Center, Offset, Width and Residual where recorded | 3 spreads from the singlets’ median |

The live, CD45 and population gates follow as for fluorescence, with
four differences:

- The arcsinh cofactor is 5 unless the config gives another.
- No cut without a minimum is placed below 10 ion counts, the level that
  bead events, which hold no cell, stay under. `source` is
  `count_background` where that level set the CD45 cut.
- When the panel has CD66b, live events above 10 counts of CD66b stay in
  the CD45+ parent whatever their CD45. The bivariate gating of the
  Maxpar Direct Immune Profiling Assay (technical note PN 400248 B1)
  gates granulocytes as CD45lo CD66b+, and in whole blood with CD45 on
  89Y their CD45 can fall to the background. The log counts these
  events, and the declared gates write the parent as CD45 or CD66b. A
  CD45 cut given in the config is applied alone.
- Events at zero counts are left out when a minimum is looked for.

Name the viability metal with `--viability-marker Pt195`, or give the
channel a label such as `Cisplatin` or `Live_Dead`. Panels often leave
it unlabelled: the Maxpar Direct Immune Profiling Assay writes its
live/dead indicator as `103Rh` (`--viability-marker Rh103`). When no
viability dye is found, the log names the unlabelled 103Rh and 194-198Pt
channels of the file. None is chosen without being named, because the
same metals also serve as DNA stain or barcode.

Read these first:

- **`mass_events.csv`**: beads, cells and singlets per file.
  `normalised` is `no` or `not stated` for a file that does not say it
  was normalised. `bead_drift` is the highest over the lowest bead
  signal in ten successive parts of the file. Near 1 is right; above 1.3
  is warned about.

- **`mass_cuts.csv`**: every cut of the table above, in ion counts.

- **`mass_spillover_positive.csv`**: see below.

Options that describe fluorescence stop the run: `--single-stains`,
`--compute-spillover`, `--raw-files`, `--calibration-beads`,
`--reference-spectra`, `--per-marker-cofactor`, `--peacoqc` and
`--transform logicle`. The spreading, unmixing and saturation checks are
off.

### Spillover between metals

A metal leaks one mass up, one mass down, 16 up (its oxide) and into the
other isotopes of its element. `mass_spillover_positive.csv` counts, per
marker and population, the positive cells that such spillover could
explain **at most**, and names the channel it would come from.
`mass_spillover_pairs.csv` holds the limit used for each pair: the slope
in the run’s own cells, or the largest share seen on single-stained
beads for that route, whichever is lower.

It is a limit and not an estimate, because two markers on the same cells
look like spillover. A marker with a high `pct_explained` needs a look
at its source: are its positive cells the ones bright for the source,
and do they carry the other markers of their population?

With a matrix from single-stained beads the counts are corrected:

`# CATALYST, on the single-stained beads`` ``sce`` ``<-`` ``CATALYST``::``assignPrelim``(``CATALYST``::``prepData``(``beads``)``, ``bc_key``)`` ``sce`` ``<-`` ``CATALYST``::``applyCutoffs``(``CATALYST``::``estCutoffs``(``sce``)``)`` `[`write.csv`](https://rdrr.io/r/utils/write.table.html)`(`` `` ``S4Vectors``::`[`metadata`](https://rdrr.io/pkg/S4Vectors/man/Annotated-class.html)`(``CATALYST``::``computeSpillmat``(``sce``)``)``$``spillover_matrix``,`` `` ``"spill.csv"`` ``)`

``` bash
--platform mass --spillover spill.csv
```

The correction is non-negative least squares, as in CATALYST. The same
file then counts the positive cells the matrix put below the cut.
Gating-ML has no term for this correction: `--export-gates` describes
gates on corrected counts, so apply them to files written with
`--export-filtered-fcs all --filtered-values compensated`.

If one antigen is on two metals, both are named (`CD45_Gd160`,
`CD45_Yb176`). `--ignore-channels Gd160Di` leaves the other as `CD45`.

Sources: Bendall and others (2011, *Science* 332:687) and Nowicka and
others (2017, *F1000Research* 6:748) for the cofactor; Finck and others
(2013, *Cytometry A* 83:483) for bead normalisation; Bagwell and others
(2020, *Cytometry A* 97:184) for cleanup with the Gaussian parameters;
Chevrier and others (2018, *Cell Syst* 6:612) for spillover and its
correction.

## Unmixing with AutoSpectral before cyRAVEN

cyRAVEN reads unmixed files and does not unmix. AutoSpectral (Burton and
others, 2025, *bioRxiv* 2025.10.27.684855, a preprint) fits an
autofluorescence spectrum for each cell, which needs the raw detector
values. It therefore runs first, on the raw files, the single-stained
controls and an unstained sample prepared like the stained ones:

[`library`](https://rdrr.io/r/base/library.html)`(``AutoSpectral``)`` ``# 1.9.0, with FlowSOM or AutoSpectralRcpp`` ``asp`` ``<-`` ``get.autospectral.param``(``cytometer ``=`` ``"aurora"``)`` ``# control.csv: made by create.control.file(), completed by hand,`` ``# checked by check.control.file()`` ``spectra`` ``<-`` ``get.spectra.automated``(``"controls/"``, ``"control.csv"``, ``asp``)`` ``flow`` ``<-`` ``reload.flow.control``(``"controls/"``, ``"control.csv"``, ``asp``)`` ``af`` ``<-`` ``get.af.spectra``(``"unstained.fcs"``, ``asp``, ``spectra``)`` ``unmix.folder``(`` `` ``"raw/"``,`` `` ``spectra``,`` `` ``asp``,`` `` ``flow``,`` `` method ``=`` ``"AutoSpectral"``,`` `` af.spectra ``=`` ``af``,`` `` output.dir ``=`` ``"unmixed/"`` ``)`

Then run cyRAVEN with `--dir unmixed/`.

- The files carry two further channels, `AF-A` (the amount of
  autofluorescence) and `AF Index` (the number of the spectrum chosen
  for the cell). cyRAVEN takes neither for a marker. They go to
  `autofluorescence_qc.csv`, `autofluorescence_spill.csv` and
  `autofluorescence_index.csv`.
- Keep `include.raw = FALSE`, the default. Raw detector channels in the
  same file would be read as markers.
- Complete the `marker` column of `control.csv`. AutoSpectral writes it
  into the unmixed files, and cyRAVEN’s configuration refers to these
  names. Also check the dyes `create.control.file()` read from the file
  names: it took PE-Fire 700 for PE in the test below.
- `get.af.spectra()` needs the Bioconductor package FlowSOM or the
  package AutoSpectralRcpp, and stops without either.
- Use one unstained sample per kind of tissue, and repeat
  `get.af.spectra()` for each.
- AutoSpectral’s README states that it does not correct for controls
  recorded at other detector voltages than the samples, which is common
  on the Sony ID7000.
- Tested with this code on three public samples of human bone-marrow
  organoids (Cytek Aurora, 14 dyes, 350,000 events each;
  Zenodo 22783306) with their own bead controls and unstained cells.
  AutoSpectral’s values were compared with the instrument’s own unmixing
  of the same events in two of the samples: the rank correlation was
  0.89 or higher for 12 of the 14 dyes, and 0.56 to 0.77 for Pacific
  Blue and Zombie Aqua. The comparison does not say which unmixing is
  closer to the truth.

## Using cyRAVEN with CATALYST and Spectre

### CATALYST

`--export-catalyst` writes an object that CATALYST’s plots and diffcyt
read. The gated labels are the clustering `"population"`:

[`library`](https://rdrr.io/r/base/library.html)`(``CATALYST``)`` ``sce`` ``<-`` `[`readRDS`](https://rdrr.io/r/base/readRDS.html)`(``"results/09_exports/catalyst/panel_1/cyraven_sce.rds"``)`` ``plotExprHeatmap``(``sce``, features ``=`` ``"type"``, by ``=`` ``"cluster_id"``, k ``=`` ``"population"``)`` ``plotAbundances``(``sce``, k ``=`` ``"population"``, by ``=`` ``"cluster_id"``, group_by ``=`` ``"condition"``)`

To start from the files and cluster again:

`d`` ``<-`` ``"results/09_exports/catalyst/panel_1"`` ``panel`` ``<-`` `[`read.csv`](https://rdrr.io/r/utils/read.table.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``d``, ``"panel.csv"``)``)`` ``md`` ``<-`` `[`read.csv`](https://rdrr.io/r/utils/read.table.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``d``, ``"md.csv"``)``)`` ``cf`` ``<-`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``panel``$``cofactor``, ``panel``$``fcs_colname``)`` ``sce`` ``<-`` ``prepData``(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``d``, ``"fcs"``)``, ``panel``, ``md``, cofactor ``=`` ``cf``, FACS ``=`` ``TRUE``)`` ``sce`` ``<-`` ``cluster``(``sce``, features ``=`` ``"type"``)`

- `prepData()` does not compensate, so the files hold compensated
  values.
- `FACS = TRUE` is needed. Without it `prepData()` expects mass channels
  and removes the others.
- After a run with `--transform logicle` the `cofactor` column is empty,
  since CATALYST transforms with arcsinh only. Choose a cofactor, or use
  `cyraven_sce.rds`, whose `exprs` are the run’s logicle values.
- `marker_class` decides what CATALYST clusters on (`type`) and tests as
  a state (`state`). Check it in `panel.csv`.
- A channel named differently in some files (`[[RB613]]-A` and
  `RB613-A`) gets one name. A marker measured with different dyes is
  exported under its own name, with a warning: its values are not
  comparable between those files.
- A cell has one label here. Populations that overlap are counted
  separately in `population_frequencies.csv`, so the two can differ for
  those.

For Python, convert the object with a package of your own R
installation: `zellkonverter::writeH5AD(sce, "cells.h5ad")`, or
`anndataR::write_h5ad(sce, "cells.h5ad")` with R 4.5 or later. The image
has neither. Then, in Python:

``` python
import anndata, scanpy as sc
cells   = anndata.read_h5ad("cells.h5ad")
cells.X = cells.layers["exprs"]     # the run's transformed values
sc.pl.embedding(cells, "UMAP", color="population")
```

- Set `X` first. anndataR leaves it empty and zellkonverter fills it
  with the linear values.
- `sc.pl.umap()` looks for `X_umap` and does not find the run’s UMAP,
  which is named `UMAP`.
- The gated labels are in `obs["population"]`.

### Spectre

[`library`](https://rdrr.io/r/base/library.html)`(``Spectre``)`` ``d`` ``<-`` ``"results/09_exports/spectre/panel_1"`` ``cells`` ``<-`` ``do.merge.files``(``read.files``(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``d``, ``"data"``)``, file.type ``=`` ``".csv"``)``)`` ``info`` ``<-`` `[`read.csv`](https://rdrr.io/r/utils/read.table.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``d``, ``"sample_table.csv"``)``)`

`read.files()` adds `FileName`, which `sample_table.csv` also holds. The
values are compensated and transformed already: use the `_asinh` (or
`_logicle`) columns and do not run `do.asinh()` on them again.

Sources: Crowell and others (2020, *F1000Research* 9:1263) and Nowicka
and others (2017, *F1000Research* 6:748) for CATALYST and its workflow;
Amezquita and others (2020, *Nat Methods* 17:137) for
SingleCellExperiment; Ashhurst and others (2022, *Cytometry A* 101:237)
for Spectre; Virshup and others (2023, *Nat Biotechnol* 41:604) for the
Python formats.

## Using cyRAVEN with cyCONDOR

| Goal | Tool |
|----|----|
| Abundance of declared populations between groups, with gate checks | cyRAVEN |
| A population nobody declared | cyRAVEN finds it (`--cluster`, `--explore`); cyCONDOR’s ridge, violin and dot plots characterise it |
| The gated cells in cyCONDOR | cyRAVEN `--export-cycondor` |
| A cyCONDOR cluster as gates for the instrument | cyRAVEN `--external-labels --export-gates` |
| Whether such a gate works on the next donor | cyRAVEN, leave-one-donor-out |
| Differentiation trajectory | cyCONDOR (diffusion map, Slingshot) |
| Label transfer to a new cohort | cyCONDOR classifiers |
| Reading FlowJo `.wsp` gates | cyCONDOR |
| Cluster count from the data | cyCONDOR (Phenograph) |

### The gated cells in cyCONDOR

`--export-cycondor` writes the object that `prep_fcd()` would return,
with cyRAVEN’s cells, values and labels:

[`library`](https://rdrr.io/r/base/library.html)`(``cyCONDOR``)`` ``condor`` ``<-`` `[`readRDS`](https://rdrr.io/r/base/readRDS.html)`(``"results/09_exports/cycondor/panel_1/cyraven_fcd.rds"``)`` ``check_IDs``(``condor``)`` ``plot_marker_HM``(`` `` ``condor``,`` `` expr_slot ``=`` ``"orig"``,`` `` cluster_slot ``=`` ``"cyRAVEN"``,`` `` cluster_var ``=`` ``"metaclusters"`` ``)`` ``plot_frequency_boxplot``(`` `` ``condor``,`` `` cluster_slot ``=`` ``"cyRAVEN"``,`` `` cluster_var ``=`` ``"metaclusters"``,`` `` sample_var ``=`` ``"sample_id"``,`` `` group_var ``=`` ``"condition"`` ``)`` `` ``# cyCONDOR's own steps, on the same cells`` ``condor`` ``<-`` ``runPCA``(``condor``, data_slot ``=`` ``"orig"``)`` ``condor`` ``<-`` ``runUMAP``(``condor``, input_type ``=`` ``"pca"``, data_slot ``=`` ``"orig"``)`` ``condor`` ``<-`` ``runPhenograph``(``condor``, input_type ``=`` ``"pca"``, data_slot ``=`` ``"orig"``, k ``=`` ``60``)`

- `expr$orig` holds the run’s transformed values. Do not transform them
  again.
- `anno$cell_anno` has `sample_id`, `condition`, `patient_id`, and
  `batch` and `timepoint` when given. The reference group is the first
  level of `condition`.
- The run’s UMAP is `condor$umap$cyRAVEN` when every cell was embedded.
  cyCONDOR needs one row per cell in every table, so after a subsampled
  UMAP the coordinates are in `cell_anno` instead. To plot them, keep
  the embedded cells:

`an`` ``<-`` ``condor``$``anno``$``cell_anno`` ``shown`` ``<-`` ``filter_fcd``(``condor``, `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``an``)``[`[`is.finite`](https://rdrr.io/r/base/is.finite.html)`(``an``$``umap_1``)``]``)`` ``xy`` ``<-`` `[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(``shown``$``anno``$``cell_anno``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"umap_1"``, ``"umap_2"``)``]``)`` `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``xy``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"UMAP1"``, ``"UMAP2"``)`` ``shown``$``umap`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``cyRAVEN ``=`` ``xy``)`` ``plot_dim_red``(`` `` ``shown``,`` `` expr_slot ``=`` ``"orig"``,`` `` reduction_method ``=`` ``"umap"``,`` `` reduction_slot ``=`` ``"cyRAVEN"``,`` `` cluster_slot ``=`` ``"cyRAVEN"``,`` `` param ``=`` ``"metaclusters"`` ``)`

- cyCONDOR works on all cells in memory.
  `subset_fcd(condor, size = 100000)` draws a smaller set.
- `train_cytonorm()` and `run_cytonorm()` read the FCS files again and
  do not work on this object. `harmonize_PCA()` works on the values in
  it.
- A cell has one label here. Populations that overlap are counted
  separately in `population_frequencies.csv`.

### A cyCONDOR clustering into cyRAVEN

Labels join on sample and the event’s number in its FCS file (from 1),
never on row position. `prep_fcd()` samples `max_cell` events per file
with `set.seed(seed)` once, then
[`sample()`](https://rdrr.io/r/base/sample.html) per file in
[`list.files()`](https://rdrr.io/r/base/list.files.html) order, and
renumbers the rows; record the kept events yourself, for example by
subsampling before `prep_fcd()` with `max_cell` at least the number
kept:

`# while preparing files: ff <- ff[take[[file]], ]; flowCore::write.FCS(ff, ...)`` ``an`` ``<-`` ``condor``$``anno``$``cell_anno`` ``an``$``event_index`` ``<-`` ``NA_integer_`` ``for`` ``(``f`` ``in`` `[`unique`](https://rdrr.io/r/base/unique.html)`(`[`as.character`](https://rdrr.io/r/base/character.html)`(``an``$``expfcs_filename``)``)``)`` ``{`` `` ``i`` ``<-`` `[`which`](https://rdrr.io/r/base/which.html)`(``an``$``expfcs_filename`` ``==`` ``f``)`` `` ``an``$``event_index``[``i``]`` ``<-`` ``take``[[``f``]``]`` ``}`` `[`write.csv`](https://rdrr.io/r/utils/write.table.html)`(`` `` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`` `` sample_id ``=`` ``an``$``sample_ID``,`` `` event_index ``=`` ``an``$``event_index``,`` `` label ``=`` ``condor``$``clustering``$``FlowSOM_expr_orig_k_20``$``metaclusters`` `` ``)``,`` `` ``"labels.csv"``,`` `` row.names ``=`` ``FALSE`` ``)`

Check the order: within each file a raw channel must rank exactly like
the values of the events you assigned. Gates are fitted on labelled
cells only; a cell without a label is unknown, not a negative. To score
the cells the other tool removed as negatives, give them a label of
their own (`removed`). Then:

``` bash
--external-labels /data/labels.csv --export-gates
```

### A second opinion on the labels

With `--external-labels`, a k-nearest-neighbour classifier is trained on
the labelled cells of all donors but one and applied to the donor left
out, for each donor in turn. `label_disagreement.csv` gives, per label,
the share of cells that it calls something else with a probability above
0.8. Woods and others (2026, *Bioinformatics* 42:btag078) and Abdelaal
and others (2019, *Cytometry A* 95:769) also train classifiers on
labelled samples and test them on others. Here the classifier only
counts disagreements and never changes a label.

To check cyRAVEN’s own gates, run once with `--export-cell-labels` and
once more with its file:

``` bash
--external-labels /data/out/cell_labels.csv.gz
```

- A remainder label such as `Other CD45+` disagrees often, because it
  collects different cells.
- A label defined by scatter, or by one cut through a continuous marker,
  also disagrees without being wrong.
- A donor that stands apart from the others for one label is the one to
  look at.

### Comparing the two tools’ output

The UMAPs are not comparable: cyCONDOR embeds all events (debris
included), uses scatter as features, embeds PCA scores and fits logicle
per file; cyRAVEN embeds gated CD45+ cells on markers only, on one
transform per panel. Compare tables, not figures. Cluster counts are
settings (FlowSOM at 8 gives 8, Phenograph found 24 on the same events);
check a result at more than one resolution.

References: Lee and others, 2018 (DAFi); Weber and Robinson, 2016
(*Cytometry A* 89:1084); Becht and others, 2018 (Hypergate,
*Bioinformatics* 35:301); Spidlen and others, 2015 (Gating-ML 2.0,
*Cytometry A* 87:683); Kalina and others, 2012 (EuroFlow, *Leukemia*
26:1986).

## Session information

[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`` ``#> R version 4.6.2 (2026-10-29)`` ``#> Platform: x86_64-pc-linux-gnu`` ``#> Running under: Ubuntu 26.04.1 LTS`` ``#> `` ``#> Matrix products: default`` ``#> BLAS: /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 `` ``#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so; LAPACK version 3.12.0`` ``#> `` ``#> locale:`` ``#> [1] LC_CTYPE=C.UTF-8 LC_NUMERIC=C LC_TIME=C.UTF-8 `` ``#> [4] LC_COLLATE=C.UTF-8 LC_MONETARY=C.UTF-8 LC_MESSAGES=C.UTF-8 `` ``#> [7] LC_PAPER=C.UTF-8 LC_NAME=C LC_ADDRESS=C `` ``#> [10] LC_TELEPHONE=C LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C `` ``#> `` ``#> time zone: UTC`` ``#> tzcode source: system (glibc)`` ``#> `` ``#> attached base packages:`` ``#> [1] stats graphics grDevices utils datasets methods base `` ``#> `` ``#> other attached packages:`` ``#> [1] BiocStyle_2.42.0`` ``#> `` ``#> loaded via a namespace (and not attached):`` ``#> [1] digest_0.6.39 desc_1.4.3 R6_2.6.1 `` ``#> [4] bookdown_0.48 fastmap_1.2.0 xfun_0.64 `` ``#> [7] cachem_1.1.0 knitr_1.53 htmltools_0.5.9 `` ``#> [10] rmarkdown_2.33 lifecycle_1.0.5 cli_3.6.6 `` ``#> [13] sass_0.5.0 pkgdown_2.2.1 textshaping_1.1.0 `` ``#> [16] jquerylib_0.1.4 systemfonts_1.3.6 compiler_4.6.2 `` ``#> [19] tools_4.6.2 ragg_1.6.0 bslib_0.12.0 `` ``#> [22] evaluate_1.0.5 yaml_2.3.12 BiocManager_1.30.27`` ``#> [25] otel_0.3.0 jsonlite_2.1.0 rlang_1.3.0 `` ``#> [28] fs_2.1.0`
