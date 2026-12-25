# Package index

## Run the pipeline

Runs the complete analysis. The functions in the sections below are its
single steps and can also be called separately.

- [`run_cyraven()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_cyraven.md)
  : Run the complete analysis
- [`read_results()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_results.md)
  : Read the results of a run into R

## Reading and transformation

Read FCS files, apply the compensation and transform the values. The
parameters of the transformation are estimated once per panel, so that
all samples of a panel are on the same scale.

- [`read_fcs_resolved()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_fcs_resolved.md)
  : Read one FCS file and resolve marker symbols
- [`fingerprint_panels()`](https://bhagesh-h.github.io/cyRAVEN/reference/fingerprint_panels.md)
  : Group files into panels by their exact marker set
- [`maybe_compensate()`](https://bhagesh-h.github.io/cyRAVEN/reference/maybe_compensate.md)
  : Apply the spillover matrix if one is present
- [`compensation_status()`](https://bhagesh-h.github.io/cyRAVEN/reference/compensation_status.md)
  : Compensation status and spillover matrix of every file
- [`read_spillover_file()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_spillover_file.md)
  : Read a spillover matrix from a CSV file
- [`make_transform()`](https://bhagesh-h.github.io/cyRAVEN/reference/make_transform.md)
  : Build the intensity transform of a run
- [`derive_cofactor()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_cofactor.md)
  : Derive the arcsinh cofactor from the data
- [`derive_cofactor_pooled()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_cofactor_pooled.md)
  : Derive the arcsinh cofactor of a panel from several samples
- [`derive_logicle_pooled()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_logicle_pooled.md)
  : Derive one set of transform parameters for a panel

## Gating

Derive the thresholds of each sample from its marker densities. Where a
density has no minimum, an unstained or fluorescence-minus-one control
can be the reference. The cut of a single sample can be corrected by
hand, and the correction is recorded.

- [`density_valley()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_valley.md)
  : Find the deepest density valley between two modes

- [`resolve_threshold()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_threshold.md)
  : Resolve a threshold for one marker, recording where the value came
  from

- [`apply_gate_hierarchy()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_gate_hierarchy.md)
  : Apply the full gate hierarchy to one file

- [`staining_verdict()`](https://bhagesh-h.github.io/cyRAVEN/reference/staining_verdict.md)
  : Staining QC verdict per file

- [`sample_override()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_override.md)
  : Look up a per-sample, per-marker threshold override

- [`parse_fmo_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/parse_fmo_map.md)
  :

  Parse the `fmo_for` column into a marker-to-file map

- [`fmo_for_sample()`](https://bhagesh-h.github.io/cyRAVEN/reference/fmo_for_sample.md)
  : Which FMO file, if any, controls a given marker for a given sample

- [`control_cut()`](https://bhagesh-h.github.io/cyRAVEN/reference/control_cut.md)
  : Check a control and derive a cut from it

- [`fmo_agreement()`](https://bhagesh-h.github.io/cyRAVEN/reference/fmo_agreement.md)
  : Distance between a derived cut and its FMO-anchored equivalent

## Acquisition and panel quality

Check whether the measurement was stable over time, whether the
compensation or unmixing is correct, and how much spillover spreading
each channel receives.

- [`find_time_column()`](https://bhagesh-h.github.io/cyRAVEN/reference/find_time_column.md)
  : Locate the Time channel in a read FCS file
- [`detect_time_anomalies()`](https://bhagesh-h.github.io/cyRAVEN/reference/detect_time_anomalies.md)
  : Flag acquisition intervals whose rate or signal departs from the
  file
- [`run_acquisition_qc()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_acquisition_qc.md)
  : Run acquisition-time QC across a cohort
- [`frequency_delta_if_cleaned()`](https://bhagesh-h.github.io/cyRAVEN/reference/frequency_delta_if_cleaned.md)
  : Change of each frequency when flagged intervals are excluded
- [`fig_acquisition_qc()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_acquisition_qc.md)
  : Event rate across the acquisition, with the flagged intervals marked
- [`spreading_pairs()`](https://bhagesh-h.github.io/cyRAVEN/reference/spreading_pairs.md)
  : Spreading received by each marker from each other marker
- [`run_spreading_report()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_spreading_report.md)
  : Spillover spreading across a cohort
- [`residual_spillover_pairs()`](https://bhagesh-h.github.io/cyRAVEN/reference/residual_spillover_pairs.md)
  : Residual spillover screen for every ordered marker pair of one
  sample
- [`run_residual_spillover_report()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_residual_spillover_report.md)
  : Residual spillover across a cohort
- [`sample_unmixing_verdict()`](https://bhagesh-h.github.io/cyRAVEN/reference/sample_unmixing_verdict.md)
  : Name the samples with sample-specific residual spillover
- [`fig_unmixing_qc()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_unmixing_qc.md)
  : Heatmap of each sample's slopes against the panel's
- [`fig_unmixing_sample()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_unmixing_sample.md)
  : Marker shifts of one flagged sample
- [`spread_positive_check()`](https://bhagesh-h.github.io/cyRAVEN/reference/spread_positive_check.md)
  : Positive cells that lie within the spreading they receive
- [`unmixing_residual()`](https://bhagesh-h.github.io/cyRAVEN/reference/unmixing_residual.md)
  : What ordinary least-squares unmixing left unexplained
- [`run_unmixing_residual()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_unmixing_residual.md)
  : Unmixing residuals of every sample with a raw file
- [`autofluorescence_spill()`](https://bhagesh-h.github.io/cyRAVEN/reference/autofluorescence_spill.md)
  : Markers that move with the extracted autofluorescence
- [`autofluorescence_levels()`](https://bhagesh-h.github.io/cyRAVEN/reference/autofluorescence_levels.md)
  : Autofluorescence per sample and population
- [`autofluorescence_index()`](https://bhagesh-h.github.io/cyRAVEN/reference/autofluorescence_index.md)
  : Cells per AutoSpectral autofluorescence spectrum
- [`read_reference_spectra()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_reference_spectra.md)
  : Read AutoSpectral's reference spectra for one cytometer
- [`panel_spectral_complexity()`](https://bhagesh-h.github.io/cyRAVEN/reference/panel_spectral_complexity.md)
  : Expected spreading from the panel's reference spectra
- [`spillover_spreading_matrix()`](https://bhagesh-h.github.io/cyRAVEN/reference/spillover_spreading_matrix.md)
  : Spillover spreading matrix from single-stain controls
- [`compute_spillover()`](https://bhagesh-h.github.io/cyRAVEN/reference/compute_spillover.md)
  : Spillover matrix from single-stain controls

## Calibration

Convert intensities to standard units with calibration beads, so that
values from different instruments can be compared.

- [`bead_peaks()`](https://bhagesh-h.github.io/cyRAVEN/reference/bead_peaks.md)
  : Locate bead populations in one channel
- [`fit_bead_calibration()`](https://bhagesh-h.github.io/cyRAVEN/reference/fit_bead_calibration.md)
  : Fit a channel-units to assigned-units calibration from a bead
  acquisition
- [`apply_bead_calibration()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_bead_calibration.md)
  : Apply a fitted calibration to a sample's linear channel values

## Uncertainty

Estimate the uncertainty of each threshold by repeating the gating on
resampled cells and with different settings, and carry it over to the
population frequencies. The uncertainty from the number of counted cells
is reported separately. The frequencies themselves do not change.

- [`threshold_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/threshold_uncertainty.md)
  : Uncertainty in one per-sample threshold
- [`counting_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/counting_uncertainty.md)
  : Counting uncertainty and detection limits for a population frequency
- [`population_frequency_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/population_frequency_uncertainty.md)
  : Propagate threshold uncertainty into one sample's population
  frequencies
- [`run_gate_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_gate_uncertainty.md)
  : Run the uncertainty analysis for all samples
- [`annotate_gate_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/annotate_gate_uncertainty.md)
  : Compare a between-group difference against the gate uncertainty
  behind it
- [`valley_setting_grid()`](https://bhagesh-h.github.io/cyRAVEN/reference/valley_setting_grid.md)
  : Gating settings used to estimate the method uncertainty

## Populations

Define populations and count their cells.

- [`score_populations()`](https://bhagesh-h.github.io/cyRAVEN/reference/score_populations.md)
  : Find the cells of each defined population in one file

- [`resolve_population_parents()`](https://bhagesh-h.github.io/cyRAVEN/reference/resolve_population_parents.md)
  :

  Resolve `parent:` declarations in a population specification

- [`derive_scoped_cuts()`](https://bhagesh-h.github.io/cyRAVEN/reference/derive_scoped_cuts.md)
  : Derive the cuts a specification places within parent populations

- [`default_population_spec()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_population_spec.md)
  : Default population definitions

- [`default_functional_blocks()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_functional_blocks.md)
  : Default functional marker blocks

- [`expected_positive_markers()`](https://bhagesh-h.github.io/cyRAVEN/reference/expected_positive_markers.md)
  : Markers that the definition of a population requires to be positive

- [`compute_population_ratios()`](https://bhagesh-h.github.io/cyRAVEN/reference/compute_population_ratios.md)
  :

  Derived abundance ratios (e.g. CD4:CD8), from the config's `ratios:`
  block

- [`immune_subset_spec()`](https://bhagesh-h.github.io/cyRAVEN/reference/immune_subset_spec.md)
  : Immune subset definitions resolvable from a given marker panel

## Absolute cell counts

Calculate cell numbers from the frequencies and a total cell count
measured separately. Frequencies add up to 100%, so a frequency can also
rise because other populations have become smaller. Cell numbers show
which is the case.

- [`load_total_counts()`](https://bhagesh-h.github.io/cyRAVEN/reference/load_total_counts.md)
  : Load, normalize, parse and sample-match a –total-counts input
- [`attach_absolute_cells()`](https://bhagesh-h.github.io/cyRAVEN/reference/attach_absolute_cells.md)
  : Attach absolute cell numbers to a per-sample abundance table

## Embedding

Calculate one UMAP per marker panel, save it, and place later samples on
it.

- [`select_umap_features()`](https://bhagesh-h.github.io/cyRAVEN/reference/select_umap_features.md)
  : Choose the markers that define the embedding space
- [`plan_subsample()`](https://bhagesh-h.github.io/cyRAVEN/reference/plan_subsample.md)
  : Draw a size-balanced subsample of gated cells across samples
- [`density_weights()`](https://bhagesh-h.github.io/cyRAVEN/reference/density_weights.md)
  : Inverse-density sampling weights in marker space
- [`draw_subsample_rare()`](https://bhagesh-h.github.io/cyRAVEN/reference/draw_subsample_rare.md)
  : Draw a subsample that preserves sparse regions of marker space
- [`run_umap()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_umap.md)
  : Build the UMAP input matrix and run the embedding
- [`save_umap_model()`](https://bhagesh-h.github.io/cyRAVEN/reference/save_umap_model.md)
  : Save a trained UMAP model plus the scaling needed to reproduce its
  input
- [`load_umap_model()`](https://bhagesh-h.github.io/cyRAVEN/reference/load_umap_model.md)
  : Load a saved UMAP model
- [`project_umap()`](https://bhagesh-h.github.io/cyRAVEN/reference/project_umap.md)
  : Project new cells into a saved embedding

## Clustering

Cluster cells without the population definitions, compare the clusters
with the gated populations, and find subclusters within a population.

- [`run_unsupervised_clusters()`](https://bhagesh-h.github.io/cyRAVEN/reference/run_unsupervised_clusters.md)
  : Unsupervised clustering of the embedded cells
- [`cluster_gate_agreement()`](https://bhagesh-h.github.io/cyRAVEN/reference/cluster_gate_agreement.md)
  : Cross-tabulate unsupervised clusters against gate labels
- [`subcluster_by_reference()`](https://bhagesh-h.github.io/cyRAVEN/reference/subcluster_by_reference.md)
  : Split clusters into subclusters defined on the reference group
- [`choose_subcluster_k()`](https://bhagesh-h.github.io/cyRAVEN/reference/choose_subcluster_k.md)
  : Choose k per population from the reference group's cells
- [`write_suggested_config()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_suggested_config.md)
  : Write the declared specification plus a draft entry per uncovered
  cluster

## Learned gates

Find gates on pairs of markers that select a given set of cells, for
example a cluster that matches no defined population. The gates are
suggestions and do not change the scored populations.

- [`learn_convex_gate()`](https://bhagesh-h.github.io/cyRAVEN/reference/learn_convex_gate.md)
  : Learn a convex two-marker gate for a labelled set of cells
- [`explain_cluster()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_cluster.md)
  : Learn a hierarchical gating strategy for one labelled population
- [`explain_unmatched_clusters()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_unmatched_clusters.md)
  : Propose gating strategies for clusters the spec does not describe
- [`rank_gate_markers()`](https://bhagesh-h.github.io/cyRAVEN/reference/rank_gate_markers.md)
  : Rank markers by how differently they are distributed in targets and
  the rest
- [`fig_gate_strategy()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_gate_strategy.md)
  : Draw a proposed gating strategy, one panel per gate

## Labels from another tool

Read cell labels from another tool, for example cyCONDOR clusters, find
gates that select them, and test these gates on donors that were not
used to fit them.

- [`read_external_labels()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_external_labels.md)
  : Read cell labels produced by another tool
- [`join_external_labels()`](https://bhagesh-h.github.io/cyRAVEN/reference/join_external_labels.md)
  : Attach external labels to the embedding cell table
- [`explain_external_labels()`](https://bhagesh-h.github.io/cyRAVEN/reference/explain_external_labels.md)
  : Learn and validate a gate for each externally supplied label
- [`label_disagreement()`](https://bhagesh-h.github.io/cyRAVEN/reference/label_disagreement.md)
  : Where a model trained on the other donors disagrees with a cell's
  label
- [`gate_transferability()`](https://bhagesh-h.github.io/cyRAVEN/reference/gate_transferability.md)
  : Test a learned gate on donors it was not fitted to
- [`apply_gate_strategy()`](https://bhagesh-h.github.io/cyRAVEN/reference/apply_gate_strategy.md)
  : Apply a learned gating strategy to new cells

## Gate export

Write the gates as ISAC Gating-ML 2.0 and as a table of vertices, for
use in other software or on a cell sorter.

- [`write_gating_ml()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_gating_ml.md)
  : Write learned gating strategies as a Gating-ML 2.0 document
- [`write_declared_gating_ml()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_declared_gating_ml.md)
  : Write one sample's declared populations as Gating-ML 2.0
- [`polygons_linear_table()`](https://bhagesh-h.github.io/cyRAVEN/reference/polygons_linear_table.md)
  : The same polygons as a plain table in linear units
- [`polygon_to_linear()`](https://bhagesh-h.github.io/cyRAVEN/reference/polygon_to_linear.md)
  : Subdivide polygon edges and return them in linear units

## Statistics

Compare groups, paired samples and repeated visits. All tests use one
value per sample.

- [`abundance_measure()`](https://bhagesh-h.github.io/cyRAVEN/reference/abundance_measure.md)
  : Choose the abundance measure for the group tests
- [`stats_group_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_group_comparison.md)
  : Test each population's abundance between groups
- [`fig_group_volcano()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_group_volcano.md)
  : Between-group differences for every population in one figure
- [`stats_marker_state()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_marker_state.md)
  : Sample-level differential-state test: population x marker x group
- [`stats_subcluster_shifts()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_subcluster_shifts.md)
  : Marker shifts of each group against the reference, per subcluster
- [`clr_frequencies()`](https://bhagesh-h.github.io/cyRAVEN/reference/clr_frequencies.md)
  : Zero-safe centred log-ratio of each sample's population composition
- [`exclusive_label_frequencies()`](https://bhagesh-h.github.io/cyRAVEN/reference/exclusive_label_frequencies.md)
  : Each sample's composition by exclusive label
- [`compositional_concordance()`](https://bhagesh-h.github.io/cyRAVEN/reference/compositional_concordance.md)
  : Concordance between the raw-percentage test and the CLR test
- [`stats_confounding()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_confounding.md)
  : Test covariates for confounding with the study group
- [`stats_rank_ancova()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_rank_ancova.md)
  : Rank ANCOVA: group effect adjusted for covariates (exploratory)
- [`stats_paired_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_paired_comparison.md)
  : Paired / repeated-measures abundance test
- [`stats_mixed_abundance()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_mixed_abundance.md)
  : Mixed-effects abundance model for repeated measures

## Clinical variables

Test the association of populations and markers with clinical variables,
such as severity scores, laboratory values or outcomes. Numeric
variables are tested with Spearman’s correlation, variables with two
levels with the Wilcoxon test, and variables with more levels with the
Kruskal-Wallis test. p values are adjusted within each variable.
Survival times are not modelled.

- [`stats_clinical_association()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_clinical_association.md)
  : Clinical variables against population frequencies and marker
  intensities
- [`fig_clinical_correlogram()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_clinical_correlogram.md)
  : Spearman correlation between the clinical variables themselves
- [`fig_clinical_landscape()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_clinical_landscape.md)
  : Populations, samples and clinical variables in one figure
- [`fig_clinical_forest()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_clinical_forest.md)
  : Ordered effect sizes with bootstrap intervals for one clinical
  variable
- [`fig_clinical_trajectory()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_clinical_trajectory.md)
  : Per-patient trajectories across timepoints, split by outcome

## Batch structure

Measure differences between batches and correct them on request. The
correction is refused when batch and study group overlap so much that it
would also remove differences between the groups.

- [`acquisition_design()`](https://bhagesh-h.github.io/cyRAVEN/reference/acquisition_design.md)
  : Samples per acquisition day, and the overlap of days and groups
- [`drift_over_time()`](https://bhagesh-h.github.io/cyRAVEN/reference/drift_over_time.md)
  : Drift of cuts, frequencies and intensities with acquisition date, in
  one group
- [`stats_shared_day_sensitivity()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_shared_day_sensitivity.md)
  : Group differences restricted to acquisition days that hold both
  groups
- [`lisi_score()`](https://bhagesh-h.github.io/cyRAVEN/reference/lisi_score.md)
  : Local Inverse Simpson's Index of a label over a neighbourhood graph
- [`batch_mixing_report()`](https://bhagesh-h.github.io/cyRAVEN/reference/batch_mixing_report.md)
  : Batch-mixing diagnostic with a permutation null and a confounding
  check
- [`marker_batch_drift()`](https://bhagesh-h.github.io/cyRAVEN/reference/marker_batch_drift.md)
  : Per-marker distributional drift between acquisition batches
- [`emd_1d()`](https://bhagesh-h.github.io/cyRAVEN/reference/emd_1d.md)
  : One-dimensional Earth Mover's distance between two samples
- [`correct_batch()`](https://bhagesh-h.github.io/cyRAVEN/reference/correct_batch.md)
  : Correct batch effects in the transformed marker matrix

## Diagnostics

Test whether thresholds differ between groups, and write the run record
and the report.

- [`stats_threshold_drift()`](https://bhagesh-h.github.io/cyRAVEN/reference/stats_threshold_drift.md)
  : Test whether thresholds differ between groups
- [`write_run_manifest()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_run_manifest.md)
  : Write the run manifest
- [`write_miflowcyt()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_miflowcyt.md)
  : Write a MIFlowCyt-structured report of the run
- [`write_run_report()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_run_report.md)
  : Write the HTML report of a run

## Conformance across runs

Compare a run with an earlier, accepted run. This shows shifts that
affect all samples of a run, which a comparison within the run cannot
show.

- [`write_spec_baseline()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_spec_baseline.md)
  : Write a conformance baseline from an accepted run
- [`read_spec_baseline()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_spec_baseline.md)
  : Read a conformance baseline
- [`specification_conformance()`](https://bhagesh-h.github.io/cyRAVEN/reference/specification_conformance.md)
  : Test this run against a baseline
- [`spec_fingerprint()`](https://bhagesh-h.github.io/cyRAVEN/reference/spec_fingerprint.md)
  : Canonical text form of a population specification

## Figures

- [`fig_absolute_counts_qc()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_absolute_counts_qc.md)
  : QC heatmap for –absolute-counts: one tile per sample x population
- [`fig_acquisition_qc()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_acquisition_qc.md)
  : Event rate across the acquisition, with the flagged intervals marked
- [`fig_batch_diagnostic()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_batch_diagnostic.md)
  : Batch diagnostic figure: the embedding coloured by batch, plus the
  LISI distribution against its permutation null
- [`fig_clinical_correlogram()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_clinical_correlogram.md)
  : Spearman correlation between the clinical variables themselves
- [`fig_clinical_detail()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_clinical_detail.md)
  : Per-population detail against one clinical variable
- [`fig_clinical_forest()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_clinical_forest.md)
  : Ordered effect sizes with bootstrap intervals for one clinical
  variable
- [`fig_clinical_heatmap()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_clinical_heatmap.md)
  : Heatmap of clinical association across populations or markers
- [`fig_clinical_landscape()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_clinical_landscape.md)
  : Populations, samples and clinical variables in one figure
- [`fig_clinical_trajectory()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_clinical_trajectory.md)
  : Per-patient trajectories across timepoints, split by outcome
- [`fig_cohort_confusion()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_cohort_confusion.md)
  : Cohort composition heatmap ("confusion matrix")
- [`fig_density_by_sample()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_density_by_sample.md)
  : Per-sample (or per-group) density comparison over the shared
  embedding
- [`fig_detection_limits()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_detection_limits.md)
  : Number of samples in which each population can be measured
- [`fig_frequency_uncertainty()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_frequency_uncertainty.md)
  : Population frequencies with the uncertainty of the gate that
  produced them
- [`fig_functional_markers()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_functional_markers.md)
  : Functional-marker positivity figure
- [`fig_gate_strategy()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_gate_strategy.md)
  : Draw a proposed gating strategy, one panel per gate
- [`fig_gating_qc()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_gating_qc.md)
  : Per-gate QC figure: every applied gate shown per sample with its
  threshold
- [`fig_group_comparison()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_group_comparison.md)
  : Grouped abundance figure: one panel per population, bar + SD + every
  sample
- [`fig_group_volcano()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_group_volcano.md)
  : Between-group differences for every population in one figure
- [`fig_marker_grid()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_marker_grid.md)
  : Marker-expression grid over the shared embedding
- [`fig_marker_state()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_marker_state.md)
  : Marker expression per population and group
- [`fig_marker_umaps_by_group()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_marker_umaps_by_group.md)
  : One UMAP per marker, pooled and split by every category present
- [`fig_multigraph_overlay()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_multigraph_overlay.md)
  : FlowJo-style Multigraph Overlay: every cluster x every marker, one
  peak per group
- [`fig_population_frequencies()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_population_frequencies.md)
  : Population frequencies, one panel per population
- [`fig_population_marker_heatmap()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_population_marker_heatmap.md)
  : Population x marker phenotype heatmap
- [`fig_population_ratios()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_population_ratios.md)
  : Population ratios per group
- [`fig_populations_by_batch()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_populations_by_batch.md)
  : Population abundance per batch
- [`fig_recon_diagnostics()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_recon_diagnostics.md)
  : Scatter gate and main marker densities of every sample
- [`fig_threshold_drift()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_threshold_drift.md)
  : Threshold-drift figure: per-sample cut for every marker, coloured by
  cohort
- [`fig_umap_overview()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_umap_overview.md)
  : Population + sample + covariate colouring panel set
- [`fig_umap_overview_by_group()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_umap_overview_by_group.md)
  : Combined + per-group UMAP small multiples
- [`fig_uncertainty_budget()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_uncertainty_budget.md)
  : Where each population's uncertainty comes from
- [`fig_unmixing_qc()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_unmixing_qc.md)
  : Heatmap of each sample's slopes against the panel's
- [`fig_unmixing_sample()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_unmixing_sample.md)
  : Marker shifts of one flagged sample
- [`fig_unsupervised_clusters()`](https://bhagesh-h.github.io/cyRAVEN/reference/fig_unsupervised_clusters.md)
  : Unsupervised-clustering figure: the embedding by cluster, next to
  the same embedding by gate label
- [`theme_cyto()`](https://bhagesh-h.github.io/cyRAVEN/reference/theme_cyto.md)
  : Minimal theme of the figures
- [`theme_panel_borders()`](https://bhagesh-h.github.io/cyRAVEN/reference/theme_panel_borders.md)
  : Panel borders and gutters for any faceted figure
- [`natural_cluster_factor()`](https://bhagesh-h.github.io/cyRAVEN/reference/natural_cluster_factor.md)
  : Order cluster labels by their number

## Inputs

Write the demo data and the config template, and read the sample sheet.
The sheet has one row per FCS file with its sample name, donor, study
variables and measured cell counts. The same information can also be
given in three separate files.

- [`write_demo_cohort()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_demo_cohort.md)
  : Write the demonstration cohort
- [`write_config_template()`](https://bhagesh-h.github.io/cyRAVEN/reference/write_config_template.md)
  : Write the annotated config template
- [`read_samplesheet()`](https://bhagesh-h.github.io/cyRAVEN/reference/read_samplesheet.md)
  : Read the unified sample sheet
- [`samplesheet_columns()`](https://bhagesh-h.github.io/cyRAVEN/reference/samplesheet_columns.md)
  : Reserved column names of the unified sample sheet
- [`load_patient_table()`](https://bhagesh-h.github.io/cyRAVEN/reference/load_patient_table.md)
  : Read, filter, rename and translate the patient table
- [`load_sample_map()`](https://bhagesh-h.github.io/cyRAVEN/reference/load_sample_map.md)
  : Read and validate the sample map
- [`load_absolute_counts()`](https://bhagesh-h.github.io/cyRAVEN/reference/load_absolute_counts.md)
  : Load, normalize, parse and sample-match an –absolute-counts input

## Metadata and export

- [`export_flowjo_fcs()`](https://bhagesh-h.github.io/cyRAVEN/reference/export_flowjo_fcs.md)
  : Write UMAP-annotated FCS files for FlowJo
- [`export_filtered_fcs()`](https://bhagesh-h.github.io/cyRAVEN/reference/export_filtered_fcs.md)
  : Write the events left after each step as FCS files
- [`export_single_cell()`](https://bhagesh-h.github.io/cyRAVEN/reference/export_single_cell.md)
  : Write the gated cells for CATALYST, Spectre and cyCONDOR
- [`as_sce()`](https://bhagesh-h.github.io/cyRAVEN/reference/as_sce.md)
  : Build a SingleCellExperiment laid out as CATALYST expects
- [`as_fcd()`](https://bhagesh-h.github.io/cyRAVEN/reference/as_fcd.md)
  : Build the object cyCONDOR works on

## Example data

A small simulated study, used by the help pages and the worked example.

- [`simulate_cohort()`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)
  [`example_cohort()`](https://bhagesh-h.github.io/cyRAVEN/reference/simulate_cohort.md)
  : A small simulated cohort

## Appearance and session state

- [`default_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/default_colors.md)
  : Default colours of the figures
- [`fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md)
  [`set_fcs_colors()`](https://bhagesh-h.github.io/cyRAVEN/reference/fcs_colors.md)
  : The colour palette every figure draws with
- [`reference_group()`](https://bhagesh-h.github.io/cyRAVEN/reference/reference_group.md)
  [`set_reference_group()`](https://bhagesh-h.github.io/cyRAVEN/reference/reference_group.md)
  : Reference group of all comparisons
