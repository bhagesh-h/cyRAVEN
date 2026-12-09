# Advanced

Explore mode, the diagnostics in reading order, every output file, the
statistics, and using cyRAVEN with cyCONDOR. Why each is built the way
it is: [About](https://bhagesh-h.github.io/cyRAVEN/articles/about.md).

## Explore mode

Clusters the single cells of every file over every eligible channel,
with no population list. Output goes to `<outdir>/explore/`; nothing
else changes (a test runs the demo with and without `--explore` and
compares every declared output byte for byte).

![The declared analysis names a few regions and leaves most cells
unnamed; explore mode partitions
everything](images/explore-vs-declared.png)

### Run it

Beside the declared analysis:

``` bash
docker run --rm \
  -v "$PWD/data:/data:ro" -v "$PWD/results:/results" \
  cyraven:1.0.0 \
  --dir /data/fcs --samples /data/samples.csv --config /data/analysis.yaml \
  --group-column cohort --reference-group "Healthy controls" \
  --cluster --explore \
  --outdir /results
```

| Variant | Add |
|----|----|
| Name clusters from the declared per-sample cuts, and get `spec_gaps.csv` back | `--maybe-learn` |
| No config or sheet yet: FCS files only | `--explore-only` instead of `--explore`, drop `--samples` and `--config` |
| Cluster on chosen markers | `--explore-markers CD3,CD4,CD8,CD19,CD56` |
| Leave channels out | `--explore-exclude FSC-A,SSC-A,LiveDead` |
| Embed every cell, debris included | `--no-explore-qc` |
| Keep the dead-cell cluster | `--explore-keep-dead` |

All explore options are in [Inputs and
options](https://bhagesh-h.github.io/cyRAVEN/articles/cyRAVEN.md).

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

`report.html` presents them in this order. Steps 1-3 reject most bad
runs.

| \# | Read | Look for | Then |
|----|----|----|----|
| 0 | `--check` output | unmatched marker names, files missing from the sheet, a group with one level | fix the inputs |
| 1 | `gating_qc.png`, `recon_diagnostics.png` | a cut on the side of a peak instead of in the gap | adjust the gating |
| 1a | `acquisition_qc.csv`, `.png`, `acquisition_qc_impact.csv` | clogs, bubbles, drift over time | compare `pct_delta_if_cleaned` with `u_pct_points`; `--drop-unstable-events` only if it is larger |
| 1b | `spreading_receivers.csv`, `spreading_pairs.csv` | a marker with no minimum in most samples and high spreading received | a panel design problem: change the fluorochrome, not the gate |
| 1c | `residual_spillover_pairs.csv` | `over-compensated`: median SSI below -1 and a slope among the source-positives | correct that pair’s spillover value or reference control; the cut of the receiver moves with it |
| 2 | `staining_qc.csv`, `lineage_staining.csv` | failed samples; a lineage marker with no positive cells in one sample (`suspect_failed_stain`) | a failed sample is excluded; a flagged lineage stain is only reported: check its gating page and leave the sample out if the stain failed |
| 3 | `population_marker_heatmap.png` | a population not expressing what its definition requires (outlined) | the gate behind it is wrong |
| 4 | `threshold_drift_stats.csv`, `.png` | a marker whose cuts differ between groups | differences in its populations are partly definitional |
| 5 | `threshold_uncertainty.csv`, `uncertainty_budget.csv`, `frequency_uncertainty.png` | low `bootstrap_valley_rate`; uncertainty bars as wide as the spread between samples | the variation is the cut moving, not biology |
| 5a | `detection_limits.png`, `detection` column | populations below the limit of quantification | acquire more events; do not test them |
| 6 | `cluster_gate_agreement_*.csv` (`--cluster`) | a cluster of unlabelled cells; a label across several clusters; a label much smaller than the cluster it dominates | a missing population; a coarse definition; a misplaced cut |
| 7 | `gate_transferability_summary.csv` (`--external-labels`) | `f1_min` | the worst donor is the gate’s real performance |
| 8 | `cluster_gate_proposals.csv` (`--explain-clusters`) | held-out against resubstitution metrics | a large gap is overfitting |
| 9 | `confounding_diagnostics.csv` | `confounder_risk` | a covariate that differs between groups and tracks the outcome within them |
| 9a | `clinical_variables_correlation.png` | correlated clinical variables | they are one question, counted twice |
| 10 | `acquisition_design_checks.csv`, `batch_group_confounding.csv`, `batch_mixing_stats.csv`, `marker_batch_drift.csv` | `shared_dates` of 0; Cramér’s *V*; iLISI against its null; `emd_over_mad` and `worst_pair` | no shared day, or high *V*: batch and group cannot be separated |
| 11 | `specification_conformance.csv` (`--baseline`) | `fail` or `not comparable` | do not pool with the baseline run until checked |
| 12 | `run_manifest.txt`, `miflowcyt.md` | the record of the run | complete the `TO BE COMPLETED` sections of `miflowcyt.md` |

![Cuts that differ systematically between study groups, making part of
any difference definitional](images/threshold-drift.png)

![Resampling the cells and re-deriving the cut many times shows how far
it can move](images/gate-uncertainty-resample.png)

![Three zones of a frequency axis: below detection, detected but not
quantifiable, and quantified](images/lod-loq.png)

![Declared gates against found clusters: agreement, splitting, merging,
and a cluster nothing declared
covers](images/cluster-gate-agreement.png)

![A separable design has every group in every batch; a confounded one
does not, and correction is
refused](images/batch-vs-group-confounding.png)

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
- **Conformance.** Cuts are compared in instrument units, carried back
  through each run’s transform. The baseline holds summaries and the
  specification, no patient data, and can be version-controlled.
- **Failures.** Analyses after the core outputs are wrapped
  individually: one failing logs a warning and leaves the rest.

## Every output file

### Quality control

| File | Content |
|----|----|
| `gating_qc.png` | every cut on its sample’s density |
| `recon_diagnostics.png` | scatter, singlet and hierarchy gates per sample |
| `staining_qc.csv` | per sample: verdict and reason, CD45+ share of live, live share of singlets (`pct_live_of_singlets`), `pct_live_if_dominant_dead`, `pct_margin_removed`, `margin_flag` |
| `lineage_staining.csv` | per sample and lineage marker: share above the panel’s reference cut, cohort median, `suspect_failed_stain` |
| `margin_events.csv` | per file: margin events removed or capped, events below range (counted, not removed), linearised channels, compensation applied |
| `thresholds_used.csv` | per sample and marker: `threshold`, `source`, `needs_review`, cofactor, `derived_threshold`, `derived_source`, `peer_median`, `robust_z`, `scale_outlier`; `override_reason`, `override_by` when overrides exist |
| `thresholds_within_parents.csv` | cuts for populations with `parent:` |
| `threshold_scale_qc.csv` | per panel and marker: median, range, outliers, fallbacks (when any cut is an outlier) |
| `gate_adjustments.csv` | each gate skipped and cut replaced by `--auto-fix-gates` / `--peer-cuts`: `threshold_not_applied`, `action`, `pct_of_parent_kept`, `reason` |
| `detector_settings.csv` | per file and channel: voltage, gain, cytometer, serial; the log notes files whose settings differ |
| `scatter_core.csv` | per file: area of the FSC-A/SSC-A core; a control as tight as beads is refused as a reference |
| `definition_overlaps.csv` | per sample: cells meeting two definitions neither inside the other |
| `acquisition_qc.csv`, `.png`, `acquisition_qc_bins.csv`, `acquisition_qc_impact.csv` | stability over time, per interval, and what removing the flagged intervals would change |
| `peacoqc_summary.csv` | `--peacoqc`: events removed per file and per check |
| `fmo_agreement.csv` | derived cut against its FMO, in units of its uncertainty (`distance_in_u` empty where the control set the cut) |
| `controls_refused.csv` | controls not used, and why |
| `spreading_pairs.csv`, `spreading_receivers.csv` | spillover spreading per channel pair and per receiver; `trend_rho` screens for compensation errors; `expected_hotspot` is the library spectra’s prediction for the pair |
| `panel_spectral_complexity.csv`, `panel_unmatched_fluorochromes.csv` | from the instrument’s reference spectra (AutoSpectral’s library, read at run time): per fluorochrome pair the cosine similarity and hotspot, the panel’s `complexity_index`, and the channels with no library spectrum |
| `residual_spillover_pairs.csv`, `residual_spillover_samples.csv` | per ordered pair: CompensAID’s Secondary Stain Index on the run’s own cuts (`median_ssi` in the brightest segment, `median_ssi_first_segment` in the dimmest, samples below -1 and above 1), AutoSpectral’s residual slope on the linear scale and its `coverage`, the slope among the source-positives and its z (`median_trend_z`), and the verdict (`over-compensated`, `possible under-compensation or co-expression`, `not identifiable: co-expression`, `lower` or `higher background without a trend`, `no residual`) |
| `spillover_spreading_matrix.csv` | `--single-stains`: per control and receiver, Nguyen’s `ss`, the coefficient `spill` and its `spill_se`, both with scatter-matched negatives (`ss_scatter_matched`, `spill_scatter_matched`), and against an unstained control (a file named `unstain*` or `autofluor*`) AutoSpectral’s `secondary_spill` and `secondary_ssi` |
| `single_stain_controls.csv` | `--single-stains`: per control, `status` `used` or `refused` with the `reason` (fewer than 200 positive or negative events, no signal, saturated), `warnings`, and `particle` (`bead-like` when its scatter core is ten times tighter than the samples’) |
| `calibration.csv` | `--calibration-beads`: bead fit per channel |

`source` values: see [Inputs and
options](https://bhagesh-h.github.io/cyRAVEN/articles/cyRAVEN.md).
Control-based sources: `control_q995` (unstained), `fmo_q995` (FMO),
`fmm_q995` (minus-multiple); `_valley_rejected` means the sample had a
minimum and the control put the cut higher; `fmo_q995_valley_lowered`
(`--fmo-sets-cut`) that an FMO put it lower.

### Uncertainty and detection

| File or column | Content |
|----|----|
| `threshold_uncertainty.csv` | per cut: sampling and method components, `u_combined`, valley depth, `bootstrap_valley_rate`. `NA` where it cannot be computed (a control-supplied cut) |
| `uncertainty_budget.csv`, `.png` | each cut’s contribution to each population’s uncertainty |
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
| `population_frequencies.csv` | per sample and population: `count`, `pct_of_cd45_pos`, uncertainty, detection; `cells_per_ul` with a white cell count; `cells_absolute`, `cells_per_ml` with `--total-counts` |
| `gate_counts.csv` | events at each gate level |
| `population_marker_mfi.csv` | per sample, population and marker: `median_asinh` (analysis scale, also under logicle), `mfi` (instrument units), `pct_positive` (cut derived inside the population), `positive_cut`, `cut_scope`, `cut_source`, `cut_needs_review` |
| `population_mfi_summary.csv` | median over donors of each sample’s median, with IQR, overall and per group |
| `population_composition.csv`, `_by_timepoint.csv` | each population’s share of the embedded cells (one label per cell, so shares sum to 100), per group and per marker |
| `functional_markers.csv` | the functional blocks |
| `population_ratios.csv` | declared ratios |
| `populations_unavailable.csv` | populations a sample cannot score, and why |
| `cell_labels.csv.gz` | `--export-cell-labels`: every gated event’s labels and event number |
| `population_frequencies.png`, `population_marker_heatmap.png`, `population_mfi_heatmap.png`, `population_mfi_dotplot.png`, `population_mfi_heatmap_by_group.png`, `cohort_composition_heatmap.png` | figures (see [Gallery](https://bhagesh-h.github.io/cyRAVEN/articles/gallery.md)) |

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

### Clinical variables (`--clinical-columns`)

| File | Content |
|----|----|
| `clinical_variables_correlation.png` | the variables against each other. Read first |
| `clinical_association.csv`, `.png` | per population and variable: test, n, `n_patients`, `repeated_measures`, effect with 95% bootstrap interval, p, BH p, `underpowered` |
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
| `external_label_gates.csv`, `external_label_polygons.csv`, `external_label_strategy_<label>.png` | `--external-labels` |
| `gate_transferability.csv`, `gate_transferability_summary.csv` | F1 per held-out donor; read `f1_min` |
| `*.gatingml.xml`, `*_polygons_linear.csv` | `--export-gates`: Gating-ML 2.0 on the analysis scale (`fasinh` or `logicle` declared); vertices in linear units, edges subdivided |

To apply a Gating-ML file that references the files’ own compensation
with flowCore and flowUtils, use flowCore 2.25 or later, or the cyRAVEN
image.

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

`by_timepoint/<level>/` holds the figure set for each visit, on the same
embedding and cuts, with no tests drawn. The paired views
(`timepoint_trajectories_*.png`, `timepoint_subset_balance.png`,
`timepoint_marker_intensity.png`) stay in the run directory.

### Explore (`explore/`)

| File | Content |
|----|----|
| `explore_report.html` | self-contained report. Start here |
| `explore_cluster_identity.csv`, `.png` | best-matching declared population by F1, with precision, recall, `pct_catch_all`, `call` |
| `explore_cluster_subsets.csv` | subset named from the cluster’s own profile, with `margin` |
| `explore_cluster_profile.csv` | size, phenotype, fraction positive and median per channel |
| `explore_cluster_mfi.csv`, `explore_cluster_composition.csv` | MFI and share per cluster |
| `explore_qc_clusters.csv` | QC call and basis per node |
| `explore_cluster_abundance.csv`, `explore_cluster_stats.csv` | per donor per cluster; group tests with the batch-group verdict |
| `explore_cells.csv` | per cell: sample, event, cluster, coordinates |
| `explore_vs_populations.csv`, `explore_findings.csv`, `explore_population_split.csv` | against the declared labels (with `--maybe-learn`) |
| `explore_suggested_spec.yaml` | a draft specification, never used automatically |
| `explore_provenance.csv` | every choice made, and on what basis |
| `spec_gaps.csv` (run directory) | `--maybe-learn` |
| `suggested_config_next_run.yaml` (run directory) | the declared specification plus a draft entry per uncovered cluster |

### Record and report

| File | Content |
|----|----|
| `run_manifest.txt` | versions, commit, command, options, input files, status |
| `miflowcyt.md` | the run against the ISAC MIFlowCyt checklist; instrument details from the FCS keywords, missing ones written as `not recorded in the FCS file` |
| `report.html` | every figure and table, numbered and searchable, self-contained; written for failed runs too, with the error first |
| `patient_metadata_english.csv` | patient table after translation |
| `flowjo/` | `--flowjo-export`: open `_ALL_SAMPLES.fcs`, plot UMAP-1 against UMAP-2, decode with `population_codes.csv` |
| `config_derived.yaml` | `--write-config` |

`report.html`: search with `/` or Ctrl+K; tables sort, filter and export
to CSV as shown; figures zoom and download at full size. Tables over 8
MB are named, not embedded (`options(cyRAVEN.report_table_max_mb = )`).
`--report-images link` keeps figures as files beside it.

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
| Clinical variables | Spearman (numeric), Wilcoxon + Cliff’s delta (2 levels), Kruskal-Wallis + epsilon-squared (3+), 95% percentile bootstrap intervals, BH within each variable | patient for patient-constant columns, sample otherwise | [`stats_clinical_association()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_clinical_association.md) |
| Batch | iLISI with permutation null, Cramér’s *V* | cell, descriptive | [`batch_mixing_report()`](https://bhagesh-h.github.io/cyRAVEN/reference/batch_mixing_report.md) |
| Gate artefact | threshold drift, gate-cluster agreement | sample and cell | [`stats_threshold_drift()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_threshold_drift.md), [`cluster_gate_agreement()`](https://bhagesh-h.github.io/cyRAVEN/reference/cluster_gate_agreement.md) |
| Difference vs gate uncertainty | `difference_over_gate_u`, `difference_over_total_u` | sample | [`annotate_gate_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/annotate_gate_uncertainty.md) |
| Shifts inside a subcluster | effect sizes, no p-value | cell | [`stats_subcluster_shifts()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_subcluster_shifts.md) |

![Counting cells sets n from how long the machine ran; counting donors
sets it from the number of people](images/donors-not-cells.png)

Reading a result, in order: adjusted p, then the effect size, then
`difference_over_gate_u` and `difference_over_total_u` (below 1: the
groups differ by less than the cut moves, or than the count’s noise),
then `threshold_drift_stats.csv` for the markers involved.

![A volcano plot whose attainable p floor sits above the 0.05 line, so
no population can reach significance](images/attainable-p-floor.png)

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
- **Not implemented.** CytoGLMM for marker expression, repeated-measures
  correlation (`rmcorr`) and beta regression.

![Two stacked bars of equal length: only granulocytes changed, yet every
other segment shrank because the bar is a fixed
length](images/compositional-constraint.png)

Sources: Weber and others (2019, *Commun Biol* 2:183) for one value per
sample; Warton and Hui (2011, *Ecology* 92:3) and Seiffert and others
(2024, *Front Mol Biosci* 11:1335174) for the logit; Rothman, Greenland
and Lash (2008) for confounding; Tomczak and Tomczak for
epsilon-squared, as in
[`rstatix::kruskal_effsize()`](https://rpkgs.datanovia.com/rstatix/reference/kruskal_effsize.html);
REMARK (*BMC Medicine* 2012) for effects with intervals.

## Using cyRAVEN with cyCONDOR

| Goal | Tool |
|----|----|
| Abundance of declared populations between groups, with gate checks | cyRAVEN |
| A population nobody declared | cyRAVEN finds it (`--cluster`, `--explore`); cyCONDOR’s ridge, violin and dot plots characterise it |
| A cyCONDOR cluster as gates for the instrument | cyRAVEN `--external-labels --export-gates` |
| Whether such a gate works on the next donor | cyRAVEN, leave-one-donor-out |
| Differentiation trajectory | cyCONDOR (diffusion map, Slingshot) |
| Label transfer to a new cohort | cyCONDOR classifiers |
| Reading FlowJo `.wsp` gates | cyCONDOR |
| Cluster count from the data | cyCONDOR (Phenograph) |

### A cyCONDOR clustering into cyRAVEN

Labels join on sample and the event’s number in its FCS file (from 1),
never on row position. `prep_fcd()` samples `max_cell` events per file
with `set.seed(seed)` once, then
[`sample()`](https://rdrr.io/r/base/sample.html) per file in
[`list.files()`](https://rdrr.io/r/base/list.files.html) order, and
renumbers the rows; record the kept events yourself, for example by
subsampling before `prep_fcd()` with `max_cell` at least the number
kept:

`# while preparing files: ff <- ff[take[[file]], ]; flowCore::write.FCS(ff, ...)`` ``an`` ``<-`` ``condor``$``anno``$``cell_anno`` ``an``$``event_index`` ``<-`` ``NA_integer_`` ``for`` ``(``f`` ``in`` `[`unique`](https://rdrr.io/r/base/unique.html)`(`[`as.character`](https://rdrr.io/r/base/character.html)`(``an``$``expfcs_filename``)``)``)`` ``{`` `` ``i`` ``<-`` `[`which`](https://rdrr.io/r/base/which.html)`(``an``$``expfcs_filename`` ``==`` ``f``)`` `` ``an``$``event_index``[``i``]`` ``<-`` ``take``[[``f``]``]`` ``}`` `[`write.csv`](https://rdrr.io/r/utils/write.table.html)`(`[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`` `` sample_id ``=`` ``an``$``sample_ID``,`` `` event_index ``=`` ``an``$``event_index``,`` `` label ``=`` ``condor``$``clustering``$``FlowSOM_expr_orig_k_20``$``metaclusters``)``,`` `` ``"labels.csv"``, row.names ``=`` ``FALSE``)`

Check the order: within each file a raw channel must rank exactly like
the values of the events you assigned. Gates are fitted on labelled
cells only; a cell without a label is unknown, not a negative. To score
the cells the other tool removed as negatives, give them a label of
their own (`removed`). Then:

``` bash
--external-labels /data/labels.csv --export-gates
```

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

## Assistant skill

The repository ships an assistant skill at `.claude/skills/cyraven/`:
the Docker commands, gate hierarchy, specification syntax and the order
to read outputs. It changes nothing in the pipeline.

``` bash
cp -r .claude/skills/cyraven ~/.claude/skills/
```

A session started inside a checkout finds it without copying. Invoke it
with `/cyraven`.

| File | Content |
|----|----|
| `SKILL.md` | commands, inputs, main flags, constraints |
| `references/docker.md` | build, run, mounts, Windows, resources |
| `references/gating.md` | hierarchy, thresholds, YAML, transforms, compensation |
| `references/interpretation.md` | every output and the order to read it |
| `references/troubleshooting.md` | failures and causes |

When adding a flag or output, update `SKILL.md` and the matching
reference file. Output names in the code:

``` bash
grep -rohE '"[a-z0-9_]+\.(csv|png|txt|rds)"' R/pipeline.R | sort -u
```
