# Run report
#
# A run writes several dozen tables and figures. The report shows them in the
# order in which they should be read: checks before the results that depend on
# them.
#
# The HTML is written directly and not with rmarkdown, which needs pandoc. The
# container image does not include it.
#
# Figures and tables are embedded as data URIs and as JSON, so the report is one
# file that can be moved or sent. Each figure is stored once at full resolution
# and scaled by CSS; the download link reads the same data. An image is decoded
# only when its tab is shown. The size of the file is logged. --report-images
# link writes links to the figures instead.
#
# The numbers of the sections are assigned at the end, after empty sections are
# removed (report_number()). The search index is built in the browser from the
# finished page.
#
# The tables are stored as JSON and rendered in the browser, so search, paging
# and the CSV export use the same data.

#' Size above which a table is named rather than embedded
#'
#' Set with `options(cyRAVEN.report_table_max_mb = )`. The default of 8 MB is
#' larger than every summary table of a run and smaller than the exports with
#' one row per cell.
#' @return the limit in bytes, one number.
#' @keywords internal
report_table_max_bytes <- function() {
    mb <- getOption("cyRAVEN.report_table_max_mb", 8)
    if (!is.numeric(mb) || length(mb) != 1L || is.na(mb) || mb <= 0) {
        mb <- 8
    }
    mb * 1024^2
}

#' Escape text for inclusion in HTML
#' @param x character vector
#' @return a character vector.
#' @keywords internal
html_escape <- function(x) {
    x <- as.character(x)
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    x
}

#' Escape a string for embedding inside a <script> block as JSON
#'
#' `</script>` anywhere inside the data would end the block early, so the slash
#' of any closing tag is escaped. JSON treats `\/` as `/`, so the data is
#' unchanged by it.
#' @param x character vector.
#' @return a character vector.
#' @keywords internal
json_escape <- function(x) {
    x <- as.character(x)
    x[is.na(x)] <- ""
    x <- gsub("\\", "\\\\", x, fixed = TRUE)
    x <- gsub("\"", "\\\"", x, fixed = TRUE)
    x <- gsub("\r", " ", x, fixed = TRUE)
    x <- gsub("\n", " ", x, fixed = TRUE)
    x <- gsub("\t", " ", x, fixed = TRUE)
    # Control characters JSON forbids unescaped.
    x <- gsub("[\001-\037]", " ", x)
    gsub("</", "<\\/", x, fixed = TRUE)
}

#' Render a data.frame as a JSON array-of-arrays with a header
#' @param d a data.frame
#' @return one JSON string with `cols` and `rows`.
#' @keywords internal
json_table <- function(d) {
    cols <- paste0(
        "[",
        paste0("\"", json_escape(names(d)), "\"", collapse = ","),
        "]"
    )
    if (!nrow(d)) {
        return(paste0("{\"cols\":", cols, ",\"rows\":[]}"))
    }
    cells <- lapply(d, function(col) paste0("\"", json_escape(col), "\""))
    rows <- do.call(paste, c(cells, sep = ","))
    paste0(
        "{\"cols\":",
        cols,
        ",\"rows\":[",
        paste0("[", rows, "]", collapse = ","),
        "]}"
    )
}

#' One line saying what a table contains
#'
#' The lines are written by hand, because the column names do not say what a
#' table is for. Keep them short: one fact per sentence, in words that need no
#' other documentation.
#'
#' A run with several marker panels writes `group_comparison_stats_<panel>.csv`,
#' so a name that is not found is looked up again without its last part. An
#' unknown table gets no line.
#' @param file table file name, with or without a directory.
#' @return A single string, or "" when the table is not known.
#' @keywords internal
report_table_note <- function(file) {
    d <- c(
        # ---- quality control ----
        "staining_qc.csv" = "Per sample: whether staining passed, and why a sample was excluded. Also the CD45+ share of live cells and the live share of single cells. pct_live_if_dominant_dead is the live share if the largest viability-dye peak were the dead cells. live_share_outlier is TRUE where the live share is more than 15 points from the median of its panel.",
        "thresholds_used.csv" = "Every cut used in this run, per sample and marker: its value, how it was placed (source), the cofactor, and whether it is far from the cuts of the other samples.",
        "thresholds_within_parents.csv" = "Cuts that were placed on the cells of a parent population (parent: in the config), next to the CD45+ cut for the same marker.",
        "pair_cuts.csv" = "Per sample: each two-marker cut (pair: in the config). The cut is a straight line, given as y = intercept + slope x on the analysis scale. angle_deg is the direction in which the two markers separate the cells best; angle_at_limit means it is at the edge of the range that was tried, so one marker separates them better than both together. The table also gives the depth of the valley and how the cut was placed.",
        "contour_cuts.csv" = "Per sample: each two-marker contour (contour: in the config). A mixture of t distributions is fitted to the cells and one cluster is chosen. K is the number of clusters selected by BIC; k_at_max means it is the largest number tried. The table gives the weight, centre and scale matrix of the chosen cluster, the contour level, and the share of the parent inside the contour.",
        "unlabelled_cells.csv" = "Per sample: the share of CD45+ cells that match no population definition, and their side scatter compared with the labelled cells. Many unlabelled cells with high side scatter are usually granulocytes. They are still counted in the denominator of every percentage.",
        "definition_overlaps.csv" = "Per sample: pairs of population definitions that match some of the same cells, and how many. cross_cut: both are subsets of one declared population. competing: two different lineages match the same cells. outside_label: one of the two has label: false. Many competing cells usually mean that a definition lacks a condition.",
        "population_purity.csv" = "Per sample and population: the share of its cells that are above the cut of a lineage marker from another population. valley_inside is TRUE when that marker has a density minimum inside the population, which suggests two cell types. The table is descriptive and excludes nothing.",
        "overlap_resolution.csv" = "Per sample: how cells matching several competing definitions were given one label, and by which rule (--overlap-label).",
        "lineage_conflicts.csv" = "Per sample: the share of CD45+ events above the cuts of two markers that the configuration keeps apart, such as CD3 and CD19. No population holds them. They are cell conjugates, doublets the singlet gate missed, large autofluorescent cells, or a cell type the configuration does not define. They are not removed. A WARNING is written when more than 2% are above two cuts that lie at density minima; above a cut placed without a minimum the events can be negatives.",
        "lineage_staining.csv" = "Per sample and lineage marker: the share of CD45+ cells above the cut, the median of all samples, and how the cut was placed. suspect_failed_stain marks a marker with almost no positive cells and no reliable cut. The sample is still reported; check its gating figure and leave the sample out if the stain failed.",
        "scatter_core.csv" = "Per file: how tightly the events cluster in FSC-A and SSC-A (log10 area of the smallest ellipse that holds a quarter of them). Beads cluster much more tightly than cells. A file more than ten times tighter than the median sample is marked bead-like, and a bead-like control is not used to set cuts.",
        "detector_settings.csv" = "Per sample and channel: detector voltage ($PnV) or gain ($PnG), instrument ($CYT) and serial number ($CYTSN). Intensities are comparable only between files with the same settings. Differences are listed in the run log.",
        "mass_events.csv" = "Mass cytometry, per sample: calibration beads found and removed, whether the file was normalised, and the events left as cells and as single cells. bead_drift is the highest divided by the lowest bead signal during the acquisition; 1 means a stable signal.",
        "mass_cuts.csv" = "Mass cytometry, per sample: the cuts that remove beads, debris and doublets, in ion counts, and how each was placed.",
        "sample_ordination.csv" = "The positions of the samples in the two PCA figures: one calculated from the population composition, one from the marker medians.",
        "edger_nested_stats.csv" = "edgeR test of each population within its parent population, so that a change of the parent does not count as a change of the population.",
        "manual_agreement.csv" = "Per population: cyRAVEN's frequencies compared with those of the manual gating. bias is the mean difference, the limits of agreement show how far single samples differ, and Lin's concordance is 1 when both give the same values.",
        "manual_agreement_samples.csv" = "Per sample: how far cyRAVEN's frequencies are from those of the manual gating, over all populations, and the population that differs most.",
        "filtered_fcs_index.csv" = "Per sample and filtering step: how many events were left and which FCS file was written.",
        "manual_agreement_events.csv" = "Per sample and manually gated population: events in the manual gate, in the cyRAVEN gate and in both, with precision, recall and F1. f1_in_shared_parent compares only the cells that both methods put in the same parent. first_divergent_gate is the first gate from the top with F1 below 0.95.",
        "mass_spillover_pairs.csv" = "Mass cytometry: channel pairs between which metal signal can spill (neighbouring mass, oxide at +16, isotopes of the same element). route_max is the largest spillover seen on single-stained beads for that route. slope is measured on the cells of this run. bound is the upper limit for this pair; the true spillover can be lower, because cells that carry both markers also raise the slope.",
        "mass_spillover_positive.csv" = "Mass cytometry, per sample, population and marker: positive cells that would fall below the cut without spillover, and the channel that contributes most. basis says whether the number is an upper limit or was calculated with the matrix given by --spillover.",
        "margin_composition.csv" = "Per sample and marker: how many of the events removed as saturated were positive for the marker, against the kept events. An enrichment above 2 means the removal took one kind of cell (large cells saturate scatter), and the populations positive for the marker are under-counted.",
        "margin_events.csv" = "Per file: events removed because they were at the maximum of a channel, events above the declared range and events below the lower limit (both counted, not removed), channels converted from a log to a linear scale ($PnE), and the compensation that was applied.",
        "compensation_status.csv" = "Per file: how the dyes were separated (unmixing for spectral instruments, compensation for conventional ones) and, if the file holds a spillover matrix, what the matrix looks like. Unmixed files usually hold no matrix; their status is then unknown and the matrix columns are empty.",
        "spillover_spreading_matrix.csv" = "Spillover spreading matrix (SSM), calculated from the controls given to --single-stains. Each pair also has its spillover coefficient with standard error, and the same values with negative cells of matching scatter.",
        "single_stain_controls.csv" = "Per single-stain control: its detector, the median of the positives, the share of positives at the top of the range, and whether it looks like beads or cells. The table also says whether the control was used and, if not, why.",
        "spillover_controls.csv" = "Per single-stain control (with --compute-spillover): its detector, whether it was used for the spillover matrix and, if not, why.",
        "spillover_check.csv" = "Per pair of detectors (with --compute-spillover): the spillover coefficient used, the three estimates behind it, and the value in the file's own matrix where it has one.",
        "threshold_scale_qc.csv" = "Per marker: the median cut and its range over the samples, how many cuts are outliers, and how many were placed without a density minimum.",
        "acquisition_qc.csv" = "Per sample: whether event rate and signal were stable during the acquisition, and which time intervals were flagged.",
        "acquisition_qc_bins.csv" = "Per sample and time interval: the event rate, and how far each channel deviates from the rest of the acquisition.",
        "acquisition_qc_impact.csv" = "Per population: its percentage as reported, its percentage without the flagged time intervals, and the difference.",
        "peacoqc_summary.csv" = "Per file: events that PeacoQC removed before gating, and the share flagged by each of its checks (--peacoqc).",
        "fmo_agreement.csv" = "Each cut compared with the cut from the FMO control. distance_in_u is the difference divided by the uncertainty of the cut.",
        "controls_refused.csv" = "Controls that could not be used to place a cut, per channel, with the reason.",
        "spreading_pairs.csv" = "Per pair of channels: how much wider the negative cells of the receiver are in cells positive for the source (median_ratio; 1 means no change). median_trend_rho shows whether the receiver signal rises or falls with the source, which can indicate an error in the @@SEP@@. trend_unresolved means that spreading alone could explain the trend.",
        "spreading_receivers.csv" = "Per marker: the total spreading it receives, the channel that contributes most, and fallback_rate, the share of samples in which its cut had no density minimum.",
        "panel_spectral_complexity.csv" = "Per pair of fluorochromes: how similar their spectra are, according to library spectra for this instrument. A high cosine similarity or hotspot value means that spreading between the two is expected. complexity_index describes the whole panel. These are library values, not measurements from this run.",
        "panel_unmatched_fluorochromes.csv" = "Channels without a library spectrum for this instrument. They are missing from panel_spectral_complexity.csv.",
        "residual_spillover_pairs.csv" = "Per pair of dyes: whether the @@SEP@@ left signal of one dye in the channel of the other, or took away too much. The check looks at cells that are negative for the second marker: their signal must not change when the first dye is bright. Most important columns: median_ssi (size of the shift) and verdict.",
        "residual_spillover_samples.csv" = "The same check for every sample. slope_deviation shows how far a sample is from the other samples, and sample_specific marks the pairs that only this sample has.",
        "unmixing_qc.csv" = "Check of the @@SEP@@, per sample. For each pair of dyes it counts whether too much or too little signal of one dye was subtracted from the channel of the other, and whether the other samples show the same. A sample is marked check if at least three pairs differ from the other samples. No sample is removed.",
        "spread_positive_check.csv" = "Per sample, population and marker (with --single-stains): positive cells so close to the cut that spreading from other dyes could explain them, and the dye that contributes most. They can also be dim positive cells; only an FMO control can tell. No cell is removed.",
        "unmixing_residual.csv" = "Per sample (with --raw-files): the signal left in the raw detectors that the unmixing does not explain (RMSE). Samples with the same matrix_id were unmixed with the same spectra.",
        "unmixing_residual_dyes.csv" = "Per sample and dye: the unexplained signal per unit of the dye, and the detector where it is largest. readable is FALSE when the dye has too little signal. An error that only mixes up the dyes of the panel leaves no unexplained signal; residual_spillover_pairs.csv checks for that case.",
        "autofluorescence_qc.csv" = "Median and 95th percentile of each autofluorescence channel, per sample and population. Compare samples only if they were unmixed with the same autofluorescence reference.",
        "autofluorescence_spill.csv" = "Per autofluorescence channel and marker: whether the marker signal changes in cells with high autofluorescence. A signal below the negative cells means that too much autofluorescence was subtracted. A higher signal can be autofluorescence that was not removed, or real expression.",
        "autofluorescence_index.csv" = "Files unmixed with AutoSpectral: how many cells were assigned to each autofluorescence spectrum, per sample and population. If one spectrum dominates in a single sample only, its unstained control may not fit.",
        "calibration.csv" = "Calibration with beads: the fit per channel (--calibration-beads).",
        "gate_counts.csv" = "Per sample: the number of events left after each gate.",
        "gate_adjustments.csv" = "Gates that --auto-fix-gates skipped, and cuts that it or --peer-cuts replaced, with the original cut, the share of the parent kept, and the reason.",
        "populations_unavailable.csv" = "Populations that could not be scored in a sample, with the reason.",
        # ---- uncertainty ----
        "threshold_uncertainty.csv" = "Per sample and marker: the uncertainty of the cut. u_sampling comes from resampling the cells, u_method from changing the settings of the method, and u_combined is the square root of the sum of their squares. Two-marker cuts have an extra row for the angle, and contours one for the share of cells inside.",
        "uncertainty_budget.csv" = "Per sample and population: how much each marker's cut contributes to the uncertainty of the percentage.",
        # ---- conformance ----
        "specification_conformance.csv" = "The cuts of this run compared with the cuts of the baseline run, with a verdict per marker.",
        "specification_conformance_populations.csv" = "The population percentages of this run compared with those of the baseline run.",
        "specification_changes.csv" = "Populations that were added, removed or redefined since the baseline run.",
        # ---- abundance ----
        "population_frequencies.csv" = "The main result. One row per sample and population: percent of CD45+ cells, number of events, uncertainty, and whether there are enough events to quantify it.",
        "population_marker_mfi.csv" = "Per sample, population and marker: the median intensity in instrument units (mfi) and on the analysis scale (median_asinh), and the percent positive. pct_positive uses a cut placed on the cells of that population; pct_positive_cd45_cut uses the cut placed on all CD45+ cells. Markers that define the population always use the CD45+ cut.",
        "population_mfi_summary.csv" = "Per population and marker: the median of the sample medians (MFI) with its interquartile range, for all samples and per study group, and the median percent positive.",
        "population_composition.csv" = "Per population: its share of the cells in the UMAP, its defining markers and its range over the donors. Each cell is counted once, under its most specific label, so the shares add up to 100. pct_<group> adds up to 100 within a group. pct_of_embedded_<group> adds up over the groups to the population's share.",
        "population_composition_by_timepoint.csv" = "The composition table for each timepoint, with the populations in the same order.",
        "functional_markers.csv" = "Per sample and population: percent positive for the functional markers listed in the config. pct_positive uses a cut placed on the cells of that population; pct_positive_cd45_cut uses the cut placed on all CD45+ cells.",
        "population_ratios.csv" = "Per sample: the population ratios listed in the config.",
        "absolute_counts.csv" = "Per sample and population: cells per microlitre, from --absolute-counts.",
        "absolute_counts_raw.csv" = "The cell-count workbook exactly as it was read. Check this file first if a count looks wrong.",
        "total_counts.csv" = "Per sample: the total cell count from --total-counts, after matching to the samples of this run.",
        "total_counts_raw.csv" = "The total-count sheet exactly as it was read. Check this file first if a number looks wrong.",
        "absolute_counts_stats.csv" = "Group comparison of the cells per microlitre.",
        # ---- inference ----
        "group_comparison_stats.csv" = "Group comparison per population, on one percentage per sample: medians, Cliff's delta (effect size), p-value, BH-adjusted p-value, and the difference divided by the uncertainty of the gate.",
        "compositional_clr_stats.csv" = "The same group comparison on centred log-ratios. Percentages of one parent add up to 100, so if one rises the others must fall; log-ratios take this into account.",
        "compositional_concordance.csv" = "Per population: whether the comparison of percentages and the comparison of log-ratios give the same result.",
        "edger_abundance_stats.csv" = "Group comparison of the cell counts with edgeR (--edger).",
        "marker_state_stats.csv" = "Group comparison of the median marker intensity, per population and marker. Each sample gives one value.",
        "functional_markers_stats.csv" = "Group comparison of the percent positive for the functional markers.",
        "population_ratios_stats.csv" = "Group comparison of the population ratios.",
        "paired_comparison_stats.csv" = "Paired comparison per population. Only donors measured in both conditions are used.",
        "mixed_abundance_stats.csv" = "Binomial mixed model per population for repeated samples of the same donors (--mixed-model). Visit, group and their interaction are tested with likelihood-ratio tests; donor and sample are random effects.",
        "covariate_adjusted_stats.csv" = "Group comparison after adjusting for the named covariates (rank ANCOVA).",
        "subcluster_marker_shifts.csv" = "Marker differences between compartments, calculated on pooled cells. Effect sizes only; there is no p-value, because cells of one donor are not independent.",
        "design_feasibility.csv" = "Which group comparisons were possible with this design, and why the others were not. Read this before the p-values.",
        "parametric_tests.csv" = "t-test or ANOVA for each rank test, with the checks of normality and equal variance that these tests require.",
        "posthoc_tests.csv" = "Pairwise comparisons for three or more groups: Games-Howell, Tukey HSD and Dunn. Tukey and Games-Howell p-values are already adjusted for the number of pairs. Dunn p-values are not (see p_value_adjusted_over_pairs).",
        "normality_tests.csv" = "Shapiro-Wilk test of normality per population and group, and Brown-Forsythe test of equal variance between groups.",
        "statistical_methods.csv" = "Common statistical methods, whether this run used each one, and why.",
        # ---- clinical ----
        "clinical_variables_not_tested.csv" = "Clinical variables that were not tested, with the reason and the number of subjects per level.",
        "clinical_association.csv" = "Per population and clinical variable: the test, the number of samples, the effect size with its interval, the p-value and the BH-adjusted p-value. underpowered marks tests with few samples.",
        "clinical_association_markers.csv" = "The same tests for the median marker intensity of each population.",
        # ---- diagnostics ----
        "threshold_drift_stats.csv" = "Per marker: whether the cuts differ between the study groups. If they do, a difference in abundance can come from the cut and not from the cells.",
        "confounding_diagnostics.csv" = "Per covariate: whether it differs between the groups, and whether it is associated with a population within the groups. A covariate that does both can confound the comparison.",
        "acquisition_design.csv" = "Per acquisition date ($DATE): the number of samples and controls, per group and timepoint, and the batches.",
        "acquisition_design_checks.csv" = "Problems in the acquisition dates: groups never measured on the same day as the reference group, batches that cover several dates, and the number of days between samples and the nearest control.",
        "drift_over_time.csv" = "Reference group only: change of each cut, percentage and intensity with the acquisition date. The table gives Spearman's rho and the slope per 30 days with its bootstrap interval. Descriptive; nothing is excluded.",
        "shared_day_sensitivity.csv" = "Group comparison restricted to days on which both groups were measured (van Elteren test). A group that shares no day with the reference group cannot be separated from a date effect, and is listed as such.",
        "drift_over_time_outside.csv" = "Samples measured outside the dates covered by the reference group. The trend in drift_over_time.csv does not apply to them.",
        "batch_mixing_stats.csv" = "How well the batches mix in the UMAP (iLISI), compared with randomly permuted batch labels.",
        "batch_group_confounding.csv" = "Cramer's V between batch and study group, and between batch and timepoint. 0 means independent, 1 means that batch and group cannot be separated. --correct-batch is refused when the association is substantial.",
        "marker_batch_drift.csv" = "Per marker: the distance between the intensity distributions of the batches (Earth Mover's distance), on the analysis scale and divided by the marker's own spread (MAD).",
        "threshold_batch_drift.csv" = "Per marker: whether the cuts differ between the batches.",
        "anchor_qc.csv" = "With --batch-method anchor, per anchor donor and marker: the distance between batches before and after correction. Judge the correction by the rows with role held out, because those donors were not used to fit it.",
        "anchor_frequencies.csv" = "Per anchor donor and population: mean, standard deviation and coefficient of variation of the percentage over the batches. The same cells were measured each time, so the variation is technical.",
        "batch_correction.csv" = "Whether the batch correction was applied, with which method, and the reason if it was refused.",
        # ---- clustering ----
        "unsupervised_clusters.csv" = "Per cell: its cluster from the unsupervised clustering.",
        "cluster_gate_agreement_clusters.csv" = "Per cluster: the gated population that most of its cells belong to, and the share of its cells in that population (purity).",
        "cluster_gate_agreement_populations.csv" = "Per gated population: the cluster that holds most of its cells, the share of its cells in that cluster, and over how many clusters it is spread.",
        "subcluster_k_selection.csv" = "The number of subclusters, chosen by the silhouette score (--auto-subcluster-k).",
        "cluster_gate_proposals.csv" = "Proposed two-marker gates for clusters that match no declared population, with precision and recall on cells not used for the fit.",
        "cluster_gate_polygons.csv" = "Corner points of the proposed gates, on the analysis scale.",
        # ---- external labels ----
        "external_label_gates.csv" = "Per external label: the learned gates, and how well they recover the label on cells not used for learning, per number of gates.",
        "external_label_polygons.csv" = "Corner points of the learned gates, on the analysis scale.",
        "label_disagreement.csv" = "Per external label: the share of cells that a model trained on the other donors assigns to another label with probability above 0.8, which label that is, and the donor with the largest share.",
        "label_disagreement_donors.csv" = "The same per donor and label, with sensitivity and positive predictive value.",
        "gate_transferability.csv" = "Precision, recall and F1 of the learned gates on each donor, when that donor was left out of the learning.",
        "gate_transferability_summary.csv" = "Minimum, median, maximum and interquartile range of that F1 over the donors.",
        # ---- explore ----
        "explore_cluster_profile.csv" = "Per cluster: its size, its phenotype, and the percent positive and median intensity of each marker.",
        "explore_qc_clusters.csv" = "Quality control by clustering: whether each small cluster of events (SOM node) was kept or removed, and why.",
        "explore_cluster_abundance.csv" = "Per donor and cluster: number of cells, share of the gated cells, counting uncertainty, and whether there are enough cells to quantify it.",
        "explore_cluster_stats.csv" = "Group comparison of the cluster shares, one value per donor, with the check for confounding between batch and group.",
        "explore_cluster_subsets.csv" = "Per cluster: the immune subset that fits its markers best, the markers used for the decision, and the distance to the second-best subset.",
        "explore_cluster_stats_absolute.csv" = "Group comparison of the cells per cluster (share times total cell count).",
        "explore_cluster_count_concordance.csv" = "Per cluster: whether the comparison of shares and the comparison of cell numbers agree. absolute only: the number of cells changed but the share did not. share only: the share changed but the number of cells did not.",
        "explore_cells.csv" = "One row per cell: sample, cluster and UMAP position. file_event is the number of the event in the FCS file, as in cells_umap.csv.",
        "explore_vs_populations.csv" = "Number of cells per cluster and gated population.",
        "explore_cluster_identity.csv" = "Per cluster: the declared population it matches best, with precision, recall and F1, and the second-best match. A cluster with 70% or more unlabelled cells is reported as undescribed: no definition in the config covers it.",
        "explore_findings.csv" = "Clusters that no declared population covers.",
        "explore_population_split.csv" = "Declared populations whose cells are spread over several clusters.",
        "explore_provenance.csv" = "The settings explore mode chose, and the reason for each.",
        "explore_cluster_mfi.csv" = "Per cluster and marker: the median of the sample medians (MFI) with its interquartile range, for all samples and per study group, and the median percent positive.",
        "explore_cluster_composition.csv" = "Per cluster: its share of the cells in the UMAP, its phenotype, the matching subset, its range over the donors and its share in each study group. pct_<group> adds up to 100 within a group.",
        "spec_gaps.csv" = "Cells or clusters that the population definitions do not describe, and definitions that cover several clusters.",
        # ---- auxiliary ----
        "patient_metadata_english.csv" = "The patient table as the pipeline read it, after renaming the columns and translating the values.",
        "population_codes.csv" = "The numbers that stand for populations, samples and cohorts in exported FCS files.",
        "sample_map_template.csv" = "An empty sample map for this directory, written by --write-sample-map.",
        "cells_umap.csv" = "One row per cell in the UMAP: position, marker values on the analysis scale, sample, population, panel and the columns of the sample sheet."
    )
    f <- basename(file)
    if (f %in% names(d)) {
        return(sep_text(unname(d[f])))
    }
    # Panel suffix: group_comparison_stats_panel2.csv ->
    # group_comparison_stats.csv.
    g <- sub("_[^_]+\\.csv$", ".csv", f)
    if (g != f && g %in% names(d)) {
        return(paste0(unname(d[g]), " This copy covers one marker panel only."))
    }
    # ...and the two-part form a multi-panel run writes: _panel_2.
    g <- sub("_panel_[0-9]+\\.csv$", ".csv", f)
    if (g != f && g %in% names(d)) {
        return(paste0(unname(d[g]), " This copy covers one marker panel only."))
    }
    ""
}

#' One line saying what a figure shows
#'
#' The figure counterpart of [report_table_note()]. It is printed under each
#' figure and is what the report's search bar matches when a reader types what
#' they are looking for ("composition", "MFI", "threshold") rather than a file
#' name they have never seen. Figures whose names carry a marker, a variable or
#' a timepoint are matched by pattern, and a panel or timepoint suffix is
#' stripped before the exact lookup. An unknown figure gets no line.
#' @param file figure file name, with or without a directory.
#' @return A single string, or "" when the figure is not known.
#' @keywords internal
report_figure_note <- function(file) {
    d <- c(
        "recon_diagnostics.png" = "Per sample: FSC against SSC with the leukocyte gate, CD45 against SSC with the CD45 cut, and the lineage markers within CD45+ cells. Use it to find debris inside the gate, a misplaced CD45 cut or a failed stain.",
        "gating_qc.png" = "Every applied threshold on the distribution it was derived from. One row per sample, one column per marker. The label says how the cut was placed; red marks a cut to check. gating_qc/ has one page per sample.",
        "acquisition_qc.png" = "Event rate and channel medians over the acquisition time, per file. A drop can be a clog, a spike an air bubble, and a step a change of settings.",
        "population_marker_heatmap.png" = "Median marker intensity per population, as z-scores over all populations. Each population should be high for the markers in its definition. If it is not, check its gate.",
        "cohort_composition_heatmap.png" = "Share of each population that comes from each study group, after scaling all groups to the same number of cells.",
        "population_mfi_heatmap.png" = "Median fluorescence intensity (MFI) per population and marker. The number is the MFI in instrument units. The colour is scaled per marker. The bars show the share of CD45+ cells.",
        "population_mfi_heatmap_by_group.png" = "The MFI heatmap per study group, with one colour scale for all groups.",
        "population_mfi_dotplot.png" = "Per population and marker: dot size is the percent of positive cells, colour is the scaled median intensity.",
        "frequency_uncertainty.png" = "Percentage of each population per sample, with a bar for the uncertainty of the gate. If the bars are as wide as the spread between samples, the differences between samples can come from the cut alone.",
        "uncertainty_budget.png" = "How much each marker's cut contributes to the uncertainty of each population.",
        "detection_limits.png" = "Whether each population has enough events to be detected (LOD) and to be quantified (LOQ).",
        "population_frequencies.png" = "Percent of CD45+ cells per population and sample. This is the main result of the run.",
        "umap_composition.png" = "The UMAP coloured by population. The table beside it gives the defining markers, the share of the cells, the share per study group, and the percent of cells positive for each marker. All numbers are percent of the cells in the UMAP.",
        "umap_populations.png" = "The UMAP coloured by gated population.",
        "umap_overview.png" = "The UMAP coloured by population, by sample and by each column of the sample sheet.",
        "umap_overview_by_group.png" = "The UMAP for all samples, then for each study group on the same axes.",
        "umap_markers.png" = "The UMAP coloured by marker intensity, one panel per marker.",
        "umap_density.png" = "Cell density on the UMAP, per sample.",
        "umap_density_by_group.png" = "Cell density on the UMAP, per study group.",
        "umap_multigraph_overlay.png" = "Distribution of each marker within each cluster, one curve per study group. Every curve is scaled to the same height, so compare positions, not heights.",
        "unmixing_qc.png" = "Check of the @@SEP@@: one row per sample, one column per pair of dyes (bright dye -> affected channel). Blue: more signal was subtracted than in the other samples. Red: less. A dot marks pairs in which only this sample has a problem.",
        "unsupervised_clusters.png" = "The unsupervised clusters and the gated populations on the same UMAP.",
        "group_differences.png" = "All populations in one plot: effect size (Cliff's delta) against the p-value. The colour shows which remain significant after BH adjustment. The line is the smallest p-value possible with this number of samples.",
        "group_comparison.png" = "Percentage of each population per sample and study group, with the adjusted p-value.",
        "marker_state.png" = "Median marker intensity per sample and study group, for each population and marker.",
        "functional_markers.png" = "Percent of cells positive for the functional markers, per study group.",
        "population_ratios.png" = "The population ratios from the config, per study group.",
        "population_ratios_by_cell_type_by_timepoint.png" = "Percent of CD45+ cells at each timepoint, one panel per population. No test is shown, because the same patients are measured at each timepoint.",
        "absolute_counts.png" = "Cells per microlitre per population and study group.",
        "absolute_counts_qc.png" = "The supplied cell counts per sample and population, on a log10 scale. A wrong unit or a typing error appears as an unusual colour, an unmatched sample as a missing row.",
        "absolute_vs_share.png" = "Cells per microlitre against percent of CD45+ cells. It shows whether the number of cells changed or only their share.",
        "population_trajectories.png" = "Percentage of each population per donor over the repeated measurements.",
        "clinical_variables_correlation.png" = "Correlation between the clinical variables. Results for two strongly correlated variables are not independent.",
        "clinical_association.png" = "Association of each population with each clinical variable. The colour shows the effect size.",
        "clinical_association_markers.png" = "Association of the median marker intensity of each population with each clinical variable.",
        "clinical_landscape.png" = "Population percentages and clinical variables of every sample.",
        "timepoint_subset_balance.png" = "Share of two subsets of the same compartment at each timepoint.",
        "timepoint_marker_intensity.png" = "Median marker intensity of each population at each timepoint: the median of the sample medians.",
        "threshold_drift.png" = "The cuts per study group. If the cuts differ between groups, a difference in abundance can come from the cut.",
        "batch_diagnostic.png" = "The UMAP and the mixing of the batches. Separate areas per batch point to a batch effect.",
        "populations_by_batch.png" = "Population percentages per batch. A step between batches points to a batch effect.",
        "sample_ordination.png" = "PCA with one point per sample, from the population composition (centred log-ratios) and from the marker medians. Colour is the study group, shape the batch. Use it to find outlier samples and batch effects.",
        "sample_ordination.csv" = "The coordinates of sample_ordination.png and the variance explained by each component.",
        "total_counts_qc.png" = "The supplied total cell count per sample, on a log scale.",
        "unmixing_residual.png" = "Signal that the unmixing did not explain, per dye and detector, one line per sample (with --raw-files). A flat line at zero means that the reference spectrum fits. The same shape in every sample means that the reference does not match the stain. Dyes with too little signal are shown last and should not be interpreted.",
        "explore_cluster_identity.png" = "Each cluster and the declared population it matches best (F1). Undescribed clusters match no declared population.",
        "explore_umap_clusters.png" = "The UMAP of explore mode coloured by cluster.",
        "explore_umap_composition.png" = "The UMAP of explore mode coloured by cluster. The table beside it gives the phenotype, the matching subset, the share of the cells per group, and the percent of cells positive for each marker. All numbers are percent of the cells in the UMAP.",
        "explore_cluster_heatmap.png" = "Percent of cells above the cut, per cluster and marker.",
        "explore_cluster_median_heatmap.png" = "Median intensity per cluster, as z-scores per marker. Similar clusters and markers are next to each other.",
        "explore_cluster_mfi_heatmap.png" = "Median fluorescence intensity (MFI) per cluster and marker. The number is the MFI in instrument units. The colour is scaled per marker.",
        "explore_cluster_mfi_heatmap_by_group.png" = "The cluster MFI heatmap per study group, with one colour scale for all groups.",
        "explore_cluster_mfi_dotplot.png" = "Per cluster and marker: dot size is the percent of positive cells, colour is the scaled median intensity.",
        "explore_umap_markers.png" = "The UMAP of explore mode coloured by marker intensity.",
        "explore_umap_by_group.png" = "The clusters of explore mode per study group, on the same UMAP.",
        "explore_absolute_vs_share.png" = "Number of cells per cluster against the share of the cluster, from the supplied total counts.",
        "explore_total_counts_qc.png" = "The supplied total cell counts used by explore mode."
    )
    if (grepl("(^|/)gating_qc/[^/]+[.]png$", file)) {
        return(paste(
            "gating_qc.png for this sample alone: each applied cut on its",
            "distribution, with its source and value."
        ))
    }
    if (grepl("(^|/)unmixing_qc/[^/]+[.]png$", file)) {
        return(sep_text(paste(
            "Top: how far the negative cells of each marker move when",
            "another dye is bright. Large dot: this sample; grey: the other",
            "samples; 0 is right. Below: the signal of the marker in cells",
            "that are negative, dim, middle and bright for the other dye.",
            "If the @@SEP@@ is right, the four peaks stand above each",
            "other. A shift to the left means that too much was subtracted.",
            "A shift to the right means that too little was subtracted, or",
            "that the cells carry both markers."
        )))
    }
    f <- basename(file)
    if (f %in% names(d)) {
        return(sep_text(unname(d[f])))
    }
    pat <- c(
        "^umap_(.+)_by_(.+)[.]png$" = "The shared embedding coloured by %s, split by %s.",
        "^explore_umap_(.+)_by_group.*[.]png$" = "The explore embedding coloured by %s, split by study group.",
        "^clinical_effects_(.+)[.]png$" = "Effect sizes with bootstrap intervals for %s, per population.",
        "^clinical_(.+)[.]png$" = "The data behind one column of the clinical heatmap, %s: one point per sample, one panel per population.",
        "^timepoint_trajectories_(.+)[.]png$" = "One line per patient across visits for %s, cohort median drawn over.",
        "^cluster_gate_strategy_(.+)[.]png$" = "The learned two-marker gate for cluster %s.",
        "^external_label_strategy_(.+)[.]png$" = "The learned gating strategy for external label %s.",
        "^umap_(.+)[.]png$" = "The shared embedding coloured by %s."
    )
    # Suffixes first: _panel_N, a timepoint (_d0) or _by_timepoint after a known
    # stem, so umap_density_by_group_panel_1.png reads as its pooled stem rather
    # than being taken apart by the marker patterns below.
    for (rx in c(
        "_panel_[0-9]+(?=[._])",
        "_by_timepoint(?=[.])",
        "_[A-Za-z0-9]+(?=[.]png$)"
    )) {
        g <- sub(rx, "", f, perl = TRUE)
        if (g != f && g %in% names(d)) return(unname(d[g]))
    }
    for (p in names(pat)) {
        if (grepl(p, f)) {
            m <- regmatches(f, regexec(p, f))[[1]][-1]
            return(do.call(
                sprintf,
                c(list(pat[[p]]), as.list(gsub("_", " ", m)))
            ))
        }
    }
    ""
}

#' Legacy HTML table renderer
#'
#' Retained because the interactive tables are rendered from JSON in the
#' browser; this is the static fallback used when a table is too small for
#' searching to be worth the controls.
#' @param d a data.frame
#' @param max_rows rows beyond which the table is truncated, with a note
#' @return the table as one HTML string.
#' @keywords internal
html_table <- function(d, max_rows = 20L) {
    if (is.null(d) || !nrow(d)) {
        return("<p class='none'>No rows.</p>")
    }
    note <- ""
    if (nrow(d) > max_rows) {
        note <- sprintf(
            "<p class='none'>Showing %d of %d rows; the file has the rest.</p>",
            max_rows,
            nrow(d)
        )
        d <- utils::head(d, max_rows)
    }
    hdr <- paste0("<th>", html_escape(names(d)), "</th>", collapse = "")
    body <- apply(d, 1, function(r) {
        paste0(
            "<tr>",
            paste0("<td>", html_escape(r), "</td>", collapse = ""),
            "</tr>"
        )
    })
    paste0(
        "<table><thead><tr>",
        hdr,
        "</tr></thead><tbody>",
        paste(body, collapse = ""),
        "</tbody></table>",
        note
    )
}

#' The package logo as a data URI, or NA when it cannot be found
#'
#' An installed package keeps `man/figures/` at `help/figures/`, and a source
#' tree loaded with pkgload keeps the original path; both are tried. Without the
#' logo the report is still written.
#' @return the data URI as one string, or `NA`.
#' @keywords internal
report_logo_uri <- function() {
    for (p in c(
        system.file("help", "figures", "logo.png", package = "cyRAVEN"),
        system.file("man", "figures", "logo.png", package = "cyRAVEN")
    )) {
        if (nzchar(p) && file.exists(p)) return(file_data_uri(p, "image/png"))
    }
    NA_character_
}

#' The per-marker embeddings, pooled first and then split by category
#'
#' The number of these figures depends on the cohort, so they are listed from
#' the output folder. Paths are relative to `outdir`. The pooled figure of a
#' marker comes before the ones split by category.
#' @param outdir The run directory.
#' @return a character vector of paths relative to `outdir`.
#' @keywords internal
marker_umap_files <- function(outdir) {
    f <- output_list(outdir, "[.]png$", dir = "marker_umaps_by_group")
    if (!length(f)) {
        return(character(0))
    }
    split_by <- grepl("_by_", f, fixed = TRUE)
    file.path("marker_umaps_by_group", c(sort(f[!split_by]), sort(f[split_by])))
}

#' A figure and its split-out variants, pooled one first
#'
#' The order does not depend on the locale: many locales ignore punctuation when
#' sorting and would put "umap_markers_d0.png" before "umap_markers.png". The
#' split figures are ordered by the number in their suffix, so d10 follows d7.
#'
#' @param outdir the results directory.
#' @param stem filename stem, e.g. "umap_markers".
#' @param suffix regex for the split variants' suffix, after the stem and any
#'   `_panel_N`. Defaults to any single alphanumeric run.
#' @return filenames present in `outdir`: pooled first, then the split ones.
#' @keywords internal
pooled_then_split <- function(outdir, stem, suffix = "_[A-Za-z0-9]+") {
    # The stem becomes part of a regular expression and must contain no special
    # characters. Every caller passes the stem of a file name.
    stopifnot(grepl("^[A-Za-z0-9_]+$", stem))
    panel <- "(_panel_[0-9]+)?"
    pooled <- output_list(outdir, paste0("^", stem, panel, "[.]png$"))
    split <- output_list(outdir, paste0("^", stem, panel, suffix, "[.]png$"))
    if (length(split) > 1L) {
        # The LAST digit run in the name, so a _panel_1 prefix does not stand in
        # for the timepoint it precedes.
        num <- suppressWarnings(as.numeric(
            sub(".*[^0-9]([0-9]+)[^0-9]*$", "\\1", sub("[.]png$", "", split))
        ))
        split <- split[order(is.na(num), num, split)]
    }
    c(sort(pooled), split)
}

#' Build one report section, embedding its figures and tables
#'
#' @param outdir the results directory.
#' @param id anchor id, unique per section.
#' @param title section heading, stated as what the section reports.
#' @param description what the figures and tables below show and how to read
#'   them; each element becomes one paragraph.
#' @param figures figure filenames, embedded when present.
#' @param tables table filenames, embedded when present.
#' @param body optional raw HTML inserted before the figures.
#' @param open whether the section starts expanded.
#' @return list(html, nav, n_fig, n_tab, bytes, used)
#' @keywords internal
report_section <- function(
    outdir,
    id,
    title,
    description,
    figures = character(0),
    tables = character(0),
    body = NULL,
    open = FALSE
) {
    title <- sep_text(title)
    description <- sep_text(description)
    # Named as the steps write them; found where organise_outputs() put them.
    figures <- output_find(outdir, figures)
    tables <- output_find(outdir, tables)
    fig_present <- figures[file.exists(file.path(outdir, figures))]
    tab_present <- tables[file.exists(file.path(outdir, tables))]

    # A table with one row per cell has hundreds of thousands of rows. It is
    # named with its size and not embedded.
    oversize <- character(0)
    if (length(tab_present)) {
        big <- vapply(
            tab_present,
            function(t) {
                file.size(file.path(outdir, t)) > report_table_max_bytes()
            },
            logical(1)
        )
        oversize <- tab_present[big]
        tab_present <- tab_present[!big]
    }

    # A section with nothing to show is omitted rather than rendered empty: an
    # empty heading reads as "this check found nothing", which is a different
    # claim from "this check did not run".
    if (
        !length(fig_present) &&
            !length(tab_present) &&
            !length(oversize) &&
            is.null(body)
    ) {
        return(list(
            id = id,
            html = "",
            nav = "",
            n_fig = 0L,
            n_tab = 0L,
            bytes = 0,
            used = character(0)
        ))
    }

    # @@N@@ is replaced by the section number. The sections are built in the
    # order of the code, and the caller sorts them and removes empty ones, so
    # the number is not known here. report_number() fills it in. Figures and
    # tables are numbered "@@N@@.k".
    h <- c(
        sprintf("<section class='sec' id='%s'>", id),
        sprintf(
            "<details%s><summary><span class='chev' aria-hidden='true'></span>",
            if (open) " open" else ""
        ),
        "<span class='sec-num'>@@N@@</span>",
        sprintf("<span class='sec-title'>%s</span>", html_escape(title)),
        sprintf(
            "<span class='sec-count'>%s</span></summary>",
            html_escape(paste0(
                length(fig_present),
                " fig / ",
                length(tab_present),
                " tab"
            ))
        ),
        "<div class='sec-body'>",
        paste0(
            "<p class='q'>",
            gsub(
                "([A-Za-z0-9_]+(/[A-Za-z0-9_]+)*[.](csv|png|yaml|html))\\b",
                "<span class='mono'>\\1</span>",
                description
            ),
            "</p>"
        )
    )
    if (!is.null(body)) {
        h <- c(h, body)
    }

    nav <- character(0)
    bytes <- 0
    # Every figure and table is a named tab, in the order in which the section
    # declares them. Figures and tables have separate strips, because a single
    # one would have more than thirty tabs in the larger sections.
    panes <- list()
    add_pane <- function(label, id, html, grp) {
        panes[[length(panes) + 1L]] <<- list(
            label = label,
            id = id,
            html = html,
            grp = grp
        )
    }
    # Subsection numbers run through the figures and then the tables, in the
    # order the tabs show them, so "4.3" is the third tab of section 4.
    k <- 0L
    linked <- identical(report_image_mode(), "link")
    for (f in fig_present) {
        p <- file.path(outdir, f)
        # With links the report names the file and works only beside its
        # figures. The relative path is URL-encoded, because names of markers
        # can contain a space or "#".
        uri <- if (linked) {
            utils::URLencode(f)
        } else {
            file_data_uri(p, "image/png")
        }
        if (is.na(uri)) {
            next
        }
        if (!linked) {
            bytes <- bytes + file.size(p)
        }
        k <- k + 1L
        num <- paste0("@@N@@.", k)
        # The id keeps the full relative path so two figures with the same file
        # name in different directories cannot collide. Everything the READER
        # sees is the base name: a caption reading
        # marker_umaps_by_group/umap_CD3.png tells them about this report's
        # directory layout, which is not what they are looking at, and the same
        # string was being used as the download file name.
        fid <- paste0("fig-", gsub("[^A-Za-z0-9]+", "-", sub("[.]png$", "", f)))
        fb <- basename(f)
        note <- report_figure_note(f)
        # The image is stored once. The download link reads the address from the
        # image when it is clicked (cyDl).
        #
        # data-src and not src: a browser decodes every <img src>, also when it
        # is hidden. cyImgs() copies data-src to src for the images of the open
        # tab.
        add_pane(
            sub("[.]png$", "", fb),
            fid,
            sprintf(
                paste0(
                    "<figure class='fig' id='%s'><div class='figbox'><img ",
                    "data-src='%s' alt='%s' decoding='async' ",
                    "onclick='cyZoom(this)'/><button class='zoom' ",
                    "title='Zoom' ",
                    "onclick='cyZoom(this.parentNode.querySelector(\"img\"))'>&#9974;</button></div><figcaption><span class='fn'><b class='fnum'>Figure %s</b> %s</span><a class='dl' download='%s' href='%s' onclick='return cyDl(this)'>Full resolution PNG</a></figcaption>%s</figure>"
                ),
                fid,
                uri,
                html_escape(fb),
                num,
                html_escape(fb),
                html_escape(fb),
                if (linked) uri else "#",
                if (nzchar(note)) {
                    sprintf("<p class='fignote'>%s</p>", html_escape(note))
                } else {
                    ""
                }
            ),
            grp = "Figures"
        )
        panes[[length(panes)]]$num <- num
        nav <- c(
            nav,
            sprintf(
                "<a class='nav-fig' href='#%s'><span class='nav-num'>%s</span>%s</a>",
                fid,
                num,
                html_escape(sub("[.]png$", "", fb))
            )
        )
    }

    for (t in tab_present) {
        p <- file.path(outdir, t)
        d <- tryCatch(
            utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE),
            error = function(e) NULL
        )
        if (is.null(d)) {
            next
        }
        bytes <- bytes + file.size(p)
        k <- k + 1L
        num <- paste0("@@N@@.", k)
        tid <- paste0("tab-", gsub("[^A-Za-z0-9]+", "-", sub("[.]csv$", "", t)))
        note <- report_table_note(t)
        .tab_html <- character(0)
        # Each table is a closed toggle that shows its name and number of rows.
        # The description is inside. cyInit() fills only the open tables, and
        # the others are built when they are opened, which shortens the loading
        # time.
        .tab_html <- c(
            .tab_html,
            sprintf(
                paste0(
                    "<div class='tab' id='%s'>",
                    # open: the tab strip already shows one item at a time, so a
                    # second collapsed layer inside it means two clicks to reach
                    # a table the reader has already selected.
                    "<details class='tabdet' open><summary>",
                    "<span class='chev' aria-hidden='true'></span>",
                    # The number sits OUTSIDE the h3: cyCsv() names the exported
                    # file from the h3's text, and "Table 4.3 staining_qc.csv"
                    # is not a file name.
                    "<span class='tnum'>Table %s</span><h3>%s</h3><span ",
                    "class='dim'>%d rows &times; %d ",
                    "cols</span></summary>%s<div class='tabhead'><input ",
                    "class='search' type='search' placeholder='Search this ",
                    "table' oninput='cyFilter(\"%s\")' aria-label='Search ",
                    "%s'/><select class='pagesel' onchange='cyFilter(\"%s\")' ",
                    "aria-label='Rows to show'><option value='10'>10 ",
                    "rows</option><option value='50' selected>50 ",
                    "rows</option><option value='100'>100 ",
                    "rows</option><option value='0'>All ",
                    "rows</option></select><button class='dl' ",
                    "onclick='cyCsv(\"%s\")'>Export CSV</button></div><div ",
                    "class='tabwrap'><table></table></div><p class='none ",
                    "shown'></p></details></div>"
                ),
                tid,
                num,
                html_escape(basename(t)),
                nrow(d),
                ncol(d),
                paste0(
                    if (nzchar(note)) {
                        sprintf("<p class='tabnote'>%s</p>", html_escape(note))
                    } else {
                        ""
                    },
                    report_column_list(t, names(d))
                ),
                tid,
                html_escape(basename(t)),
                tid,
                tid
            )
        )
        .tab_html <- c(
            .tab_html,
            sprintf(
                "<script type='application/json' id='%s-data'>%s</script>",
                tid,
                json_table(d)
            )
        )
        add_pane(
            basename(t),
            tid,
            paste(.tab_html, collapse = "\n"),
            grp = "Tables"
        )
        panes[[length(panes)]]$num <- num
        nav <- c(
            nav,
            sprintf(
                "<a class='nav-tab' href='#%s'><span class='nav-num'>%s</span>%s</a>",
                tid,
                num,
                html_escape(basename(t))
            )
        )
    }

    # One tab strip per group, each wrapped in its own .tabgroup. The wrapper is
    # what keeps the groups independent: cyTab() takes the button's grandparent
    # as the container to search for panes, so two strips sharing one parent
    # would have each click blank the other group's open pane.
    for (g in c("Figures", "Tables")) {
        gp <- Filter(function(p) identical(p$grp, g), panes)
        if (!length(gp)) {
            next
        }
        btns <- vapply(
            seq_along(gp),
            function(i) {
                sprintf(
                    "<button class='tabbtn%s' role='tab' data-pane='%s' onclick='cyTab(this)'><span class='tnum'>%s</span> %s</button>",
                    if (i == 1L) " active" else "",
                    gp[[i]]$id,
                    gp[[i]]$num %||% "",
                    html_escape(gp[[i]]$label)
                )
            },
            character(1)
        )
        bodies <- vapply(
            seq_along(gp),
            function(i) {
                sprintf(
                    "<div class='pane%s' id='pane-%s'>%s</div>",
                    if (i == 1L) " active" else "",
                    gp[[i]]$id,
                    gp[[i]]$html
                )
            },
            character(1)
        )
        h <- c(
            h,
            "<div class='tabgroup'>",
            sprintf(
                "<div class='grouplab'>%s <span class='dim'>%d</span></div>",
                g,
                length(gp)
            ),
            "<div class='tabbar' role='tablist'>",
            btns,
            "</div>",
            "<div class='panes'>",
            bodies,
            "</div>",
            "</div>"
        )
    }

    for (t in oversize) {
        p <- file.path(outdir, t)
        nr <- tryCatch(
            length(readLines(p, warn = FALSE)) - 1L,
            error = function(e) NA_integer_
        )
        h <- c(
            h,
            sprintf(
                paste0(
                    "<p class='none'><b>%s</b> is in the results directory ",
                    "but not embedded here, to keep this report small: %s ",
                    "row(s), %s MB.</p>"
                ),
                html_escape(basename(t)),
                format(nr, big.mark = ","),
                format(round(file.size(p) / 1024^2, 1), nsmall = 1)
            )
        )
    }

    h <- c(h, "</div></details></section>")
    # The id travels with the section so the caller can put the sections into
    # execution order without depending on the order they were constructed in.
    list(
        id = id,
        title = title,
        html = paste(h, collapse = "\n"),
        # The per-figure and per-table links live in their own container so the
        # sidebar can show section titles alone until a section is opened. A
        # twelve-section run lists over a hundred entries otherwise, and the
        # structure of the document, which is what a contents list is for,
        # disappears into them.
        nav = paste0(
            sprintf(
                paste0(
                    "<div class='nav-sec' data-sec='%s'><a class='nav-h' ",
                    "href='#%s'><span class='nav-num'>@@N@@</span>%s</a>"
                ),
                id,
                id,
                html_escape(title)
            ),
            "<div class='nav-kids'>",
            paste(nav, collapse = ""),
            "</div></div>"
        ),
        n_fig = length(fig_present),
        n_tab = length(tab_present),
        bytes = bytes,
        # `oversize` is part of `used`: these tables were named in this section
        # with their size, so the last section must not list them again.
        used = c(fig_present, tab_present, oversize)
    )
}

#' How the report carries its figures: "embed" (default) or "link"
#'
#' Set per run with `--report-images`, or for a session with
#' `options(cyRAVEN.report_images = "link")`. Embedding makes the report one
#' file that survives being moved; linking makes it a few megabytes that opens
#' at once but shows its figures only while it sits in the results directory.
#' @return `"embed"` or `"link"`.
#' @keywords internal
report_image_mode <- function() {
    m <- tolower(as.character(getOption("cyRAVEN.report_images", "embed"))[1])
    if (!is.na(m) && m %in% c("link", "linked")) "link" else "embed"
}

#' Number the sections, and resolve cross-references between them
#'
#' Called once the sections are in reading order and the empty ones are gone,
#' which is the first point at which a section's number is known. Replaces the
#' `@@N@@` token report_section() leaves in each section, and resolves
#' `@@REF:<id>@@` in descriptions to "section N", so prose that points at
#' another section cannot go stale when a section is added or a run omits one.
#' @param secs List of sections from [report_section()].
#' @return The non-empty sections, numbered.
#' @keywords internal
report_number <- function(secs) {
    secs <- Filter(function(s) nzchar(s$html), secs)
    ids <- vapply(secs, function(s) s$id %||% "", character(1))
    for (i in seq_along(secs)) {
        secs[[i]]$num <- as.character(i)
        for (part in c("html", "nav")) {
            secs[[i]][[part]] <- gsub(
                "@@N@@",
                i,
                secs[[i]][[part]],
                fixed = TRUE
            )
        }
    }
    for (i in seq_along(secs)) {
        h <- secs[[i]]$html
        m <- gregexpr("@@REF:[A-Za-z0-9-]+@@", h)
        refs <- unique(regmatches(h, m)[[1]])
        for (r in refs) {
            j <- match(sub("^@@REF:(.*)@@$", "\\1", r), ids)
            h <- gsub(
                r,
                if (is.na(j)) {
                    "a section this run did not write"
                } else {
                    paste0("section ", j)
                },
                h,
                fixed = TRUE
            )
        }
        secs[[i]]$html <- h
    }
    secs
}

#' Assemble a report page around its sections
#'
#' Shared by the run report and the explore report, so both carry the same
#' search bar, numbering, contents and behaviour.
#' @param secs Sections from [report_section()], in reading order.
#' @param title The page title.
#' @param masthead HTML for the masthead.
#' @param banner HTML placed under the masthead.
#' @return A character vector of HTML lines.
#' @keywords internal
report_page <- function(secs, title, masthead, banner = "") {
    c(
        "<!doctype html><html lang='en'><head><meta charset='utf-8'>",
        "<meta name='viewport' content='width=device-width,initial-scale=1'>",
        sprintf("<title>%s</title>", html_escape(title)),
        sprintf("<style>%s</style>", report_css()),
        "</head><body>",
        "<div id='lb' onclick='if(event.target.id===\"lb\")cyClose()'>",
        "<div id='lbbar'><span id='lbname'></span>",
        "<button onclick='cyZset(LBZ/1.25)'>&minus;</button>",
        "<span id='lbpct'>100%</span>",
        "<button onclick='cyZset(LBZ*1.25)'>+</button>",
        "<button onclick='cyZset(1)'>Fit</button>",
        "<a class='dl' id='lbdl' download href='#'>Download</a>",
        "<button onclick='cyClose()'>Close</button></div>",
        "<img id='lbimg' alt='' onclick='event.stopPropagation()'/></div>",
        "<div class='wrap'>",
        "<nav class='side' id='cyside' aria-label='Contents'><h2>Contents</h2>",
        paste(vapply(secs, `[[`, character(1), "nav"), collapse = "\n"),
        # The grip is a sibling of the nav, not a child: as a child of a
        # scrolling sticky column it would scroll away from the edge it resizes.
        "</nav><div class='side-grip'></div><main>",
        # The search bar at the top of the reading column. It searches section
        # titles and descriptions, names and descriptions of figures and tables,
        # column names, and the rows of every table. The index is built in the
        # browser from the page (cyIndex).
        paste0(
            "<div class='topbar' role='search'><button class='navtoggle' ",
            "type='button' onclick='cySide()' aria-controls='cyside' ",
            "aria-label='Show contents'>&#9776;</button><div ",
            "class='sbox'><input id='cyq' type='search' autocomplete='off' ",
            "placeholder='Search sections, figures, tables, descriptions and ",
            "table rows' aria-label='Search the report' aria-controls='cyres' ",
            "oninput='cySearch()' onkeydown='cyKey(event)' ",
            "onfocus='cySearch()'/><kbd class='skey' title='Press / to ",
            "search'>/</kbd><div id='cyres' role='listbox' ",
            "hidden></div></div><button class='dl' type='button' ",
            "onclick='cyAll(true)'>Expand all</button><button class='dl' ",
            "type='button' onclick='cyAll(false)'>Collapse all</button></div>"
        ),
        masthead,
        banner,
        vapply(secs, `[[`, character(1), "html"),
        "</main></div>",
        "<div id='cyscrim' onclick='cySide(false)'></div>",
        paste0(
            "<button id='cytop' type='button' onclick='cyTop()' ",
            "title='Back to top' aria-label='Back to top'>&uarr;</button>"
        ),
        sprintf("<script>%s</script>", report_js()),
        "</body></html>"
    )
}

#' Stylesheet for the run report
#' @return the stylesheet as one string.
#' @keywords internal
report_css <- function() {
    paste0(
        ":root{--fg:#1a1a1a;--mut:#5b6470;--line:#e2e5ea;--bg:#fff;--panel:#f7f8fa;",
        "--accent:#806600;--accent-fill:#ffcc00;--warn:#8a6100;--stop:#a4231c;",
        "--ui:ui-sans-serif,system-ui,-apple-system,'Segoe ",
        "UI',Roboto,Helvetica,Arial,sans-serif;",
        "--mono:ui-monospace,SFMono-Regular,'SF ",
        "Mono',Menlo,Consolas,monospace}",
        # One font for every element, set on the root. Tables, buttons, inputs
        # and selects do not inherit it by default and are named explicitly.
        "*{box-sizing:border-box}html{font-family:var(--ui);font-size:15px;color:var(--fg);background:var(--bg)}body{margin:0;line-height:1.55;font-family:var(--ui)}button,input,select,table,th,td{font-family:var(--ui);font-size:inherit;color:inherit}code,kbd,.mono,.fn,.dim{font-family:var(--mono)}",
        # Layout: fixed sidebar, scrolling main.
        ".wrap{display:flex;align-items:flex-start;min-height:100vh}",
        # The width is a custom property so the drag handle can set it on :root
        # and every rule that depends on it follows. 268px stays the default, so
        # a reader who never touches the handle sees what they always saw.
        "nav.side{position:sticky;top:0;flex:0 0 ",
        "var(--side-w,268px);height:100vh;",
        "overflow-y:auto;background:var(--panel);padding:1rem .75rem}",
        # The line between the sidebar and the content is the drag handle. It is
        # a flex sibling of the nav and not positioned inside it, so it cannot
        # cover the scrollbar of the nav.
        ".side-grip{position:sticky;top:0;flex:0 0 ",
        "9px;height:100vh;cursor:col-resize;",
        "background:var(--panel);border-right:1px solid var(--line);",
        "transition:background .12s ease}",
        # The grip is always drawn and not only on hover, so that it can be seen
        # that the sidebar can be resized.
        ".side-grip:after{content:\"\";position:absolute;top:50%;left:50%;transform:translate(-50%,-50%);width:3px;height:34px;border-radius:2px;background:var(--line);filter:brightness(.82);transition:background .12s ease,height .12s ease}.side-grip:hover,.side-grip.drag{background:#e8ebf0;border-right-color:var(--accent)}.side-grip:hover:after,.side-grip.drag:after{background:var(--accent);filter:none;height:56px}.side-grip:focus-visible{outline:2px solid var(--accent);outline-offset:-2px}",
        # While dragging, the pointer crosses text and iframes; without this the
        # browser starts a text selection and the drag turns into a highlight.
        "body.resizing{user-select:none;cursor:col-resize}nav.side ",
        "h2{font-size:.78rem;text-transform:uppercase;letter-spacing:.08em;color:var(--mut);margin:.2rem 0 .6rem .4rem}.nav-sec{margin-bottom:.35rem}nav.side a{display:block;text-decoration:none;color:var(--fg);border-radius:5px;padding:.22rem .45rem;font-size:.84rem;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}nav.side a:hover{background:#e8ebf0}a.nav-h{font-weight:600;font-size:.87rem}",
        # The entry for the section being read. Without it the sidebar looks
        # identical at the top of section 1 and the bottom of section 9, so a
        # twelve-section report gives no cue where you are or how much is left.
        # Tinted fill plus an accent rule down the left edge, which survives
        # being scrolled past at a glance better than colour alone.
        ".nav-sec.cur>a.nav-h{background:#fff4c2;color:var(--accent);",
        "box-shadow:inset 3px 0 0 var(--accent)}",
        # The contents list shows section titles only until a section is opened,
        # and then shows that section's figures and tables. It mirrors the
        # document rather than duplicating it: over a hundred entries at once
        # buries the twelve-line structure a reader actually navigates by.
        ".nav-kids{display:none}.nav-sec.open>.nav-kids{display:block}",
        # A caret on the title, turned down when the section is open, so the
        # sidebar says which sections are expanded even where the entry is
        # scrolled past.
        "a.nav-h:before{content:'\\25B8';color:var(--mut);display:inline-block;width:.85em;transition:transform .12s ease}.nav-sec.open>a.nav-h:before{transform:rotate(90deg)}a.nav-fig,a.nav-tab{padding-left:1.35rem;color:var(--mut);font-family:var(--mono);font-size:.76rem}a.nav-fig:before{content:'\\25A6\\00a0';color:var(--accent)}a.nav-tab:before{content:'\\2263\\00a0';color:var(--mut)}main{flex:1 1 auto;min-width:0;max-width:1180px;padding:1.5rem 2rem 5rem}h1{font-size:1.6rem;margin:0 0 .15rem}",
        # Masthead: mark, identity, document-level actions, on one rule.
        "header.masthead{display:flex;align-items:flex-start;gap:1.3rem;",
        "flex-wrap:wrap;padding:0 0 1.1rem;margin:0 0 .4rem;",
        "border-bottom:2px solid var(--line)}",
        "img.brand{width:104px;height:104px;flex:0 0 auto;object-fit:contain}",
        ".mast-id{flex:1 1 340px;min-width:0}",
        ".mast-id h1{margin:0 0 .1rem;line-height:1.1}",
        "p.meta{color:var(--mut);margin:0;font-size:.86rem}",
        # The note sits under the run line inside the same column, so it reads
        # as part of the masthead rather than as the first content of the
        # document.
        ".mast-note{margin:.6rem 0 0}.mast-actions{flex:0 0 ",
        "auto;display:flex;gap:.45rem;align-items:center}",
        # Collapsible sections.
        "section.sec{border:1px solid ",
        "var(--line);border-radius:8px;margin:.7rem ",
        "0;background:var(--bg);overflow:hidden}summary{cursor:pointer;padding:.7rem .9rem;display:flex;align-items:center;gap:.6rem;background:var(--panel);user-select:none;list-style:none}summary::-webkit-details-marker{display:none}summary:hover{background:#eef1f5}.chev{width:0;height:0;border-left:6px solid var(--mut);border-top:4.5px solid transparent;border-bottom:4.5px solid transparent;transition:transform .15s;flex:0 0 auto}",
        # Direct child only. The tables are toggles too, and
        # `details[open] .chev` would also turn their arrows when the section is
        # opened.
        "details[open] > summary ",
        ".chev{transform:rotate(90deg)}.sec-title{font-weight:600;flex:1 1 ",
        "auto}.sec-count{color:var(--mut);font-size:.76rem;font-family:var(--mono)}.sec-body{padding:.4rem 1rem 1.1rem}p.q{color:var(--mut);margin:.4rem 0 1rem;max-width:95ch}p.q+p.q{margin-top:-.5rem}p.none{color:var(--mut);font-size:.82rem}",
        # Figures: every figure occupies the same box whatever its native aspect
        # ratio, so the page does not jump between a wide strip and a tall grid.
        "figure.fig{margin:1rem 0 ",
        "1.4rem}.figbox{position:relative;height:min(420px,62vh);border:1px ",
        "solid ",
        "var(--line);border-radius:6px;background:var(--panel);display:flex;align-items:center;justify-content:center;overflow:hidden}.figbox img{max-width:100%;max-height:100%;width:auto;height:auto;object-fit:contain;cursor:zoom-in;display:block}button.zoom{position:absolute;top:.4rem;right:.4rem;border:1px solid var(--line);background:rgba(255,255,255,.92);border-radius:5px;cursor:pointer;padding:.15rem .4rem;font-size:.95rem;line-height:1}button.zoom:hover{background:#fff}figcaption{display:flex;justify-content:space-between;align-items:center;gap:1rem;margin-top:.4rem;font-size:.78rem;color:var(--mut)}a.dl,button.dl{font-size:.76rem;color:var(--accent);text-decoration:none;border:1px solid var(--accent);border-radius:5px;padding:.16rem .5rem;background:none;cursor:pointer;white-space:nowrap}a.dl:hover,button.dl:hover{background:var(--accent-fill);color:var(--fg);border-color:var(--accent-fill)}",
        # Back to top. A run report is tens of screens long and the section a
        # reader wants next is reached from the masthead, so the return trip is
        # otherwise a long scroll or a keyboard shortcut not everyone knows.
        # z-index sits below the lightbox (99/100) so it cannot float over an
        # opened figure, and it is hidden until there is something to go back up
        # to.
        "#cytop{position:fixed;right:1.15rem;bottom:1.15rem;z-index:90;width:2.9rem;height:2.9rem;border-radius:50%;cursor:pointer;border:1px solid var(--accent);background:var(--bg);color:var(--accent);font-size:1.1rem;line-height:1;display:grid;place-items:center;box-shadow:0 2px 10px rgba(12,14,18,.22);font-weight:700;opacity:0;visibility:hidden;transform:translateY(.4rem);transition:opacity .16s ease,transform .16s ease,visibility .16s}#cytop.on{opacity:1;visibility:visible;transform:none}#cytop:hover{background:var(--accent-fill);color:var(--fg);border-color:var(--accent-fill)}#cytop:focus-visible{outline:2px solid var(--accent);outline-offset:2px}",
        # A reader who asked the system for less motion gets the state change
        # without the slide, and cyTop() checks the same query before
        # smooth-scrolling.
        "@media(prefers-reduced-motion:reduce){#cytop{transition:none;transform:none}}",
        # Lightbox. --lbbar-h is shared by the toolbar's height and the image's
        # top margin, so the two cannot drift apart.
        "#lb{position:fixed;inset:0;background:rgba(12,14,18,.93);display:none;z-index:99;overflow:auto;cursor:zoom-out;--lbbar-h:2.6rem}#lb.on{display:block}",
        # The image starts below the toolbar. The toolbar is fixed and would
        # otherwise cover the title of the figure.
        "#lb img{display:block;margin:var(--lbbar-h) auto ",
        "0;max-width:none}#lbbar{position:fixed;top:0;left:0;right:0;height:var(--lbbar-h);box-sizing:border-box;padding:.5rem .9rem;display:flex;gap:.5rem;align-items:center;background:rgba(12,14,18,.86);color:#eef1f5;font-size:.8rem;z-index:100}#lbbar button{background:none;color:#eef1f5;border:1px solid #556;border-radius:5px;padding:.15rem .55rem;cursor:pointer}#lbbar button:hover{background:#2a2f38}#lbname{font-family:var(--mono);flex:1 1 auto;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}",
        # Tables. Each is a toggle inside its section, so its summary is styled
        # a step quieter than a section's: a thinner bar, no background of its
        # own until hovered, and the file name in the mono face it is referred
        # to by everywhere else.
        ".tab{margin:.55rem 0}",
        # --- tab strip --------------------------------------------------------
        # Horizontal, scrollable, and the strip does not wrap: a section with
        # thirty figures becomes a strip you scroll sideways rather than a block
        # of buttons that pushes the content off the screen before you have
        # chosen one.
        ".tabbar{display:flex;gap:.25rem;overflow-x:auto;overflow-y:hidden;border-bottom:1px solid var(--line);margin:.6rem 0 0;padding-bottom:0;scrollbar-width:thin}.tabbar::-webkit-scrollbar{height:6px}.tabbar::-webkit-scrollbar-thumb{background:var(--line);border-radius:3px}.tabbtn{flex:0 0 auto;padding:.35rem .7rem;border:1px solid transparent;border-bottom:none;background:none;cursor:pointer;font:inherit;font-size:.82rem;color:var(--muted);border-radius:6px 6px 0 0;white-space:nowrap;margin-bottom:-1px}.tabbtn:hover{background:var(--bg);color:var(--fg)}.tabbtn.active{background:var(--panel);border-color:var(--line);color:var(--fg);font-weight:600}.pane{display:none;padding-top:.5rem}.pane.active{display:block}",
        # The two groups need a visible boundary or the second strip reads as a
        # second row of the first, and the count tells the reader how far the
        # strip runs before they start scrolling it.
        ".tabgroup{margin-top:.9rem}.tabgroup + .tabgroup{border-top:1px ",
        "solid ",
        "var(--line);padding-top:.5rem}.grouplab{font-size:.72rem;font-weight:600;letter-spacing:.06em;text-transform:uppercase;color:var(--mut)}.grouplab .dim{font-weight:400;letter-spacing:0;text-transform:none}.tabdet{border:1px solid var(--line);border-radius:6px;overflow:hidden}.tabdet > summary{padding:.4rem .6rem;background:var(--bg);gap:.5rem}.tabdet > summary:hover{background:var(--panel)}.tabdet[open] > summary{background:var(--panel);border-bottom:1px solid var(--line)}.tabdet summary h3{margin:0;font-size:.82rem;font-family:var(--mono);font-weight:600;text-transform:none;letter-spacing:0;color:var(--fg);flex:0 1 auto}",
        # The one-line description of what the table holds, between its name and
        # the grid itself.
        ".tabnote{color:var(--mut);font-size:.79rem;margin:.5rem .6rem ",
        ".1rem;max-width:70ch}.cols{margin:.35rem .6rem ",
        ".2rem;font-size:.79rem}.cols ",
        "summary{cursor:pointer;color:var(--accent);font-weight:600}.cols ",
        "dl{display:grid;grid-template-columns:minmax(9rem,max-content) ",
        "1fr;gap:.2rem .9rem;margin:.4rem 0 .5rem;max-width:105ch}.cols ",
        "dt{font-family:var(--mono);overflow-wrap:anywhere}.cols ",
        "dd{margin:0;color:var(--mut)}.tabhead{display:flex;align-items:center;gap:.5rem;flex-wrap:wrap;margin:.45rem .6rem .35rem}.tabdet > .tabwrap,.tabdet > p.shown{margin-left:.6rem;margin-right:.6rem}.tabdet > p.shown{margin-bottom:.5rem}.dim{color:var(--mut);font-size:.74rem;flex:1 1 auto}input.search,select.pagesel{border:1px solid var(--line);border-radius:5px;padding:.2rem .45rem;font-size:.78rem;background:#fff}input.search{width:12rem}.tabwrap{max-height:26rem;overflow:auto;border:1px solid var(--line);border-radius:6px}.tabwrap table{border-collapse:collapse;width:100%;font-size:.78rem}.tabwrap th,.tabwrap td{border-bottom:1px solid var(--line);padding:.26rem .5rem;text-align:left;white-space:nowrap}.tabwrap th{background:var(--panel);position:sticky;top:0;font-weight:600;cursor:pointer}.tabwrap th:hover{background:#e8ebf0}.tabwrap tr:nth-child(even) td{background:#fbfcfd}",
        # Banners.
        # Diagnosis block on a failed run.
        "h3{font-size:.9rem;margin:1.1rem 0 ",
        ".3rem;text-transform:uppercase;letter-spacing:.05em;color:var(--mut)}.sec-body h3:first-of-type{margin-top:.2rem}pre{font-family:var(--mono);font-size:.79rem;line-height:1.45;overflow-x:auto;border:1px solid var(--line);border-radius:6px;padding:.6rem .75rem;background:var(--panel);margin:.2rem 0;white-space:pre-wrap;word-break:break-word}pre.err{background:#fdecea;border-color:#f5b5ae;color:#7d1a15;white-space:pre-wrap}pre.log{max-height:22rem;overflow-y:auto;white-space:pre}pre.cmd{background:#14181d;border-color:#14181d;color:#e6edf3}.banner{padding:.7rem .9rem;border-radius:6px;margin:.8rem 0;font-size:.9rem}.ok{background:#eefaf0;border:1px solid #b6e3c2}.warn{background:#fff6e5;border:1px solid #f0d9a8}.stop{background:#fdecea;border:1px solid #f5b5ae}",
        # ---- numbering -------------------------------------------------------
        # Every section, figure and table carries a number, in the mono face so
        # the numbers line up down the contents list and read as references, not
        # prose.
        ".sec-num{font-family:var(--mono);font-weight:700;font-size:.82rem;color:var(--accent);min-width:1.7rem;flex:0 0 auto}.nav-num{font-family:var(--mono);font-size:.74rem;color:var(--mut);margin-right:.45rem}a.nav-h .nav-num{color:var(--accent);font-weight:700}.tnum,.fnum{font-family:var(--mono);font-size:.74rem;color:var(--mut);font-weight:600}.tabbtn.active .tnum{color:var(--accent)}.tabdet summary .tnum{flex:0 0 auto}.fnum{margin-right:.35rem}.fignote{color:var(--mut);font-size:.8rem;margin:.35rem 0 0;max-width:85ch}",
        # ---- search bar ------------------------------------------------------
        # Sticky inside the reading column, so it stays reachable from anywhere
        # in a long report without covering the contents list. The negative top
        # margin pulls it up into main's own padding, so it sits flush with the
        # top of the window once scrolled.
        ".topbar{position:sticky;top:0;z-index:80;display:flex;gap:.5rem;align-items:center;background:rgba(255,255,255,.97);padding:.55rem 0;margin:-1.5rem 0 .9rem;border-bottom:1px solid var(--line)}.sbox{position:relative;flex:1 1 auto;min-width:0}#cyq{width:100%;padding:.48rem 2.2rem .48rem .75rem;border:1px solid var(--line);border-radius:7px;font-size:.92rem;background:#fff}#cyq:focus{outline:2px solid var(--accent);outline-offset:-1px;border-color:var(--accent)}.skey{position:absolute;right:.55rem;top:50%;transform:translateY(-50%);font-family:var(--mono);font-size:.72rem;color:var(--mut);border:1px solid var(--line);border-radius:4px;padding:0 .32rem;background:var(--panel);pointer-events:none}#cyres{position:absolute;left:0;right:0;top:calc(100% + 4px);max-height:min(72vh,600px);overflow-y:auto;background:#fff;border:1px solid var(--line);border-radius:8px;box-shadow:0 10px 30px rgba(12,14,18,.18);z-index:85}#cyres[hidden]{display:none}.res{display:block;padding:.48rem .75rem;border-bottom:1px solid var(--line);cursor:pointer;color:var(--fg);text-decoration:none}.res:last-child{border-bottom:none}.res:hover,.res.on{background:#fff9e0}.res .k{font-size:.64rem;text-transform:uppercase;letter-spacing:.06em;font-weight:700;color:#fff;background:var(--mut);border-radius:3px;padding:.06rem .36rem;margin-right:.45rem;vertical-align:1px}.res .k.Section{background:var(--accent-fill);color:var(--fg)}.res .k.Figure{background:#2f6db3}.res .k.Table{background:#8a6100}.res .k.Rows{background:#7a4ea3}.res .n{font-family:var(--mono);font-size:.78rem;color:var(--mut);margin-right:.4rem}.res .t{font-weight:600;word-break:break-word}.res .s{display:block;font-size:.78rem;color:var(--mut);margin-top:.12rem;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}.res mark{background:#ffe38a;color:inherit;padding:0 1px;border-radius:2px}.res-none,.res-head{padding:.55rem .8rem;color:var(--mut);font-size:.82rem}.res-head{border-bottom:1px solid var(--line);background:var(--panel);font-size:.74rem}",
        # Where a search result lands: a brief ring, so the eye finds the target
        # after the page has jumped.
        "section.sec,figure.fig,.tab{scroll-margin-top:4.4rem}.flash{animation:cyflash 1.8s ease-out}@keyframes cyflash{0%{box-shadow:0 0 0 3px #ffcc00}100%{box-shadow:0 0 0 3px rgba(255,204,0,0)}}.navtoggle{display:none;flex:0 0 auto;width:2.4rem;height:2.3rem;border:1px solid var(--line);border-radius:7px;background:#fff;cursor:pointer;font-size:1.1rem;line-height:1}#cyscrim{display:none}",
        # ---- rendering cost --------------------------------------------------
        # A section body off screen is not laid out or painted until it scrolls
        # near the viewport, so Expand all on a large report does not stall the
        # page.
        ".sec-body{content-visibility:auto;contain-intrinsic-size:auto 640px}",
        "@media(prefers-reduced-motion:reduce){.flash{animation:none}}",
        "@media print{nav.side,.side-grip,#cytop,.topbar{display:none}",
        ".sec-body{content-visibility:visible}}",
        # Below a width of 900px the contents list becomes a drawer behind the
        # button in the search bar, and the drag handle is removed.
        "@media(max-width:900px){.wrap{display:block}nav.side{position:fixed;top:0;left:0;bottom:0;height:100vh;width:min(86vw,340px);z-index:96;transform:translateX(-105%);transition:transform .18s ease;box-shadow:0 0 32px rgba(12,14,18,.28)}body.side-open nav.side{transform:none}body.side-open #cyscrim{display:block;position:fixed;inset:0;z-index:95;background:rgba(12,14,18,.35)}.side-grip{display:none}.navtoggle{display:inline-block}main{padding:1rem .8rem 4rem}.topbar{margin:-1rem 0 .7rem}.figbox{height:auto;min-height:200px}.figbox img{max-height:68vh}img.brand{width:64px;height:64px}h1{font-size:1.35rem}.sec-body{padding:.4rem .6rem 1rem}input.search{flex:1 1 100%;width:auto}summary{padding:.6rem .7rem}}@media(max-width:600px){.topbar .dl{display:none}.skey{display:none}.res .s{white-space:normal}}"
    )
}

#' Behaviour for the run report
#' @return the script as one string.
#' @keywords internal
report_js <- function() {
    paste0(
        "var CY={};\n",
        # Tables are parsed once on load from their JSON blocks and kept in
        # memory, so search, paging and export all read the same array.
        "function cyInit(){document.querySelectorAll(\"script[type='application/json']\")",
        ".forEach(function(s){CY[s.id.replace(/-data$/,'')]=JSON.parse(s.textContent);});",
        # Only open tables are rendered. cyShow() builds a table the first time
        # it is opened.
        "Object.keys(CY).forEach(function(id){CY[id].sort=-1;",
        "var b=document.getElementById(id);var ",
        "t=b&&b.querySelector('details');",
        "if(!t||t.open)cyShow(id);});",
        "cyIndex();cySync();cyCur();cyImgs();}\n",
        "function cyShow(id){if(!CY[id]||CY[id].drawn)return;CY[id].drawn=1;cyFilter(id);}\n",
        # Switch which pane of a section is showing. The table inside a pane is
        # filled on first reveal rather than at load, for the same reason the
        # toggles were: a report with forty tables would otherwise spend its
        # load time building grids nobody has asked to see.
        "function cyTab(b){var bar=b.parentNode,box=bar.parentNode,i,",
        "bs=bar.querySelectorAll('.tabbtn'),ps=box.querySelectorAll('.pane'),",
        "want='pane-'+b.getAttribute('data-pane');",
        "for(i=0;i<bs.length;i++)bs[i].classList.toggle('active',bs[i]===b);",
        "for(i=0;i<ps.length;i++){var on=ps[i].id===want;",
        "ps[i].classList.toggle('active',on);",
        "if(on){var t=ps[i].querySelector('.tab');if(t)cyShow(t.id);}}",
        "cySync();cyCur();cyImgs();}\n",
        # Activate whichever tab holds this element, if it is inside a pane.
        "function cyTabFor(el){for(var ",
        "n=el;n&&n!==document.body;n=n.parentNode){",
        "if(n.classList&&n.classList.contains('pane')){",
        "var box=n.parentNode,bar=box.previousElementSibling;",
        "if(bar&&bar.classList&&bar.classList.contains('tabbar')){",
        "var want=n.id.replace(/^pane-/,''),bs=bar.querySelectorAll('.tabbtn');",
        "for(var i=0;i<bs.length;i++)if(bs[i].getAttribute('data-pane')===want)",
        "{cyTab(bs[i]);break;}}",
        "return;}}}\n",
        # A table link in the contents opens the table it points at. Without
        # this the browser jumps to a collapsed toggle and the reader sees the
        # name they clicked and no table, which reads as a broken link.
        "function cyReveal(el){for(var n=el;n;n=n.parentNode){",
        "if(n.tagName==='DETAILS'&&!n.open)n.open=true;}",
        # ...and select the tab it sits behind, which opening the section alone
        # does not do now that a section's contents are panes rather than a
        # stack.
        "cyTabFor(el);",
        "var b=el.closest?el.closest('.tab'):null;if(b)cyShow(b.id);}\n",
        "document.addEventListener('click',function(e){",
        "var a=e.target&&e.target.closest?e.target.closest('a.nav-tab,a.nav-fig'):null;",
        "if(!a)return;var ",
        "h=a.getAttribute('href')||'';if(h.charAt(0)!=='#')return;",
        "var el=document.getElementById(h.slice(1));if(!el)return;cyReveal(el);",
        "cySide(false);cyImgs();",
        "setTimeout(function(){el.scrollIntoView({block:'start'});},0);});\n",
        "function cyRows(id){var d=CY[id];var box=document.getElementById(id);",
        "var q=box.querySelector('input.search').value.trim().toLowerCase();",
        "var rows=d.rows;",
        "if(q){var terms=q.split(/\\s+/);rows=rows.filter(function(r){",
        "var hay=r.join(' ').toLowerCase();",
        "return terms.every(function(t){return hay.indexOf(t)>-1;});});}",
        # Sorting is numeric when every value in the column parses as a number,
        # and lexical otherwise. Deciding per column rather than per cell stops
        # a column of p-values sorting as text because one cell reads "NA".
        "if(d.sort>=0){var c=d.sort,dir=d.dir||1;",
        "var num=rows.every(function(r){return ",
        "r[c]===''||!isNaN(parseFloat(r[c]));});",
        "rows=rows.slice().sort(function(a,b){var x=a[c],y=b[c];",
        "if(num){x=parseFloat(x);y=parseFloat(y);",
        "if(isNaN(x))return 1;if(isNaN(y))return -1;return (x-y)*dir;}",
        "return x.localeCompare(y)*dir;});}",
        "return rows;}\n",
        "function cyFilter(id){var d=CY[id];var ",
        "box=document.getElementById(id);",
        "var n=parseInt(box.querySelector('select.pagesel').value,10);",
        "var rows=cyRows(id);var total=rows.length;",
        "var show=(n===0)?rows:rows.slice(0,n);",
        # The explanation of a column is its tooltip, read from the list above
        # the table so that the two cannot differ.
        "if(!d.tips){d.tips={};box.querySelectorAll('.cols ",
        "dt').forEach(function(e){",
        "d.tips[e.textContent]=e.nextElementSibling.textContent;});}",
        "var h='<thead><tr>'+d.cols.map(function(c,i){",
        "var mark=(d.sort===i)?(d.dir===1?' \\u25B2':' \\u25BC'):'';",
        "var tip=d.tips[c]?\" ",
        "title='\"+cyEsc(d.tips[c]).replace(/'/g,'&#39;')+\"'\":'';",
        "return \"<th\"+tip+\" ",
        "onclick='cySort(\\\"\"+id+\"\\\",\"+i+\")'>\"+cyEsc(c)+mark+'</th>';",
        "}).join('')+'</tr></thead><tbody>';",
        "h+=show.map(function(r){return '<tr>'+r.map(function(v){",
        "return '<td>'+cyEsc(v)+'</td>';}).join('')+'</tr>';}).join('');",
        "box.querySelector('table').innerHTML=h+'</tbody>';",
        "box.querySelector('p.shown').textContent='Showing '+show.length+' of ",
        "'+total+",
        "(total===d.rows.length?'':' matching')+' row'+(total===1?'':'s')+",
        "'. Export CSV writes what is shown after search and sorting.';}\n",
        "function cySort(id,i){var d=CY[id];",
        "if(d.sort===i){d.dir=(d.dir===1)?-1:1;}else{d.sort=i;d.dir=1;}cyFilter(id);}\n",
        "function cyEsc(s){return ",
        "String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;')",
        ".replace(/>/g,'&gt;');}\n",
        # The export writes what is shown after search and sorting, so it reads
        # cyRows().
        "function cyCsv(id){var d=CY[id];var box=document.getElementById(id);",
        "var n=parseInt(box.querySelector('select.pagesel').value,10);",
        "var rows=cyRows(id);if(n>0)rows=rows.slice(0,n);",
        "var q=function(v){v=String(v);return ",
        "/[\",\\n]/.test(v)?'\"'+v.replace(/\"/g,'\"\"')+'\"':v;};",
        "var csv=[d.cols.map(q).join(',')].concat(rows.map(function(r){",
        "return r.map(q).join(',');})).join('\\n');",
        "var b=new Blob([csv],{type:'text/csv;charset=utf-8'});",
        "var a=document.createElement('a');a.href=URL.createObjectURL(b);",
        "a.download=box.querySelector('h3').textContent;document.body.appendChild(a);",
        "a.click();document.body.removeChild(a);URL.revokeObjectURL(a.href);}\n",
        # Zoom opens the embedded full-resolution image; there is no second copy
        # and no request, so it works from a file:// path and with no network.
        "var LBZ=1;\n",
        "function cyZoom(img){var lb=document.getElementById('lb');",
        # data-src first: the image may not have been put on screen yet.
        "var u=img.getAttribute('data-src')||img.src;",
        "var i=document.getElementById('lbimg');i.src=u;LBZ=1;cyZset(1);",
        "document.getElementById('lbname').textContent=img.getAttribute('alt')||'';",
        "document.getElementById('lbdl').href=u;",
        "document.getElementById('lbdl').download=img.getAttribute('alt')||'figure.png';",
        "lb.classList.add('on');document.body.style.overflow='hidden';}\n",
        "function cyZset(z){LBZ=Math.min(8,Math.max(0.1,z));var ",
        "i=document.getElementById('lbimg');",
        "i.style.width=(LBZ*100)+'%';document.getElementById('lbpct').textContent=",
        "Math.round(LBZ*100)+'%';}\n",
        "function cyClose(){document.getElementById('lb').classList.remove('on');",
        "document.body.style.overflow='';}\n",
        "document.addEventListener('keydown',function(e){",
        "if(e.key==='Escape')cyClose();",
        "if(document.getElementById('lb').classList.contains('on')){",
        "if(e.key==='+'||e.key==='=')cyZset(LBZ*1.25);",
        "if(e.key==='-')cyZset(LBZ/1.25);}});\n",
        # Expand all reaches the table toggles too, they are part of the
        # document now, and a button that left half the content folded would not
        # be expanding all.
        "function cyAll(open){document.querySelectorAll('details').forEach(function(d){",
        "d.open=open;});",
        "if(open)Object.keys(CY).forEach(cyShow);",
        "cySync();cyCur();cyImgs();}\n",
        # The sidebar shows the links to the figures and tables of a section
        # when that section is open.
        "function cySync(){document.querySelectorAll('section.sec').forEach(function(s){",
        "var d=s.querySelector('details');if(!d)return;",
        "var n=document.querySelector(\".nav-sec[data-sec='\"+s.id+\"']\");",
        "if(n)n.classList.toggle('open',d.open);});}\n",
        # A title in the contents TOGGLES its section: open it if closed, close
        # it if open. The default anchor jump is suppressed, because scrolling
        # to a section in the same gesture that collapses it puts the reader
        # somewhere they did not ask to be; opening still scrolls, which is what
        # a contents entry is for.
        "document.addEventListener('click',function(e){",
        "var a=e.target&&e.target.closest?e.target.closest('a.nav-h'):null;if(!a)return;",
        "var h=a.getAttribute('href')||'';if(h.charAt(0)!=='#')return;",
        "var s=document.getElementById(h.slice(1));if(!s)return;",
        "var d=s.querySelector('details');if(!d)return;",
        "e.preventDefault();d.open=!d.open;",
        "if(d.open){s.scrollIntoView({block:'start'});cySide(false);}",
        "cySync();cyCur();cyImgs();});\n",
        # The current section is the last one whose top has passed a line near
        # the top of the window. IntersectionObserver is not used, because
        # several collapsed sections are visible at the same time.
        "function cyCur(){var ",
        "s=document.querySelectorAll('section.sec'),best=null;for(var ",
        "i=0;i<s.length;i++){if(s[i].getBoundingClientRect().top<=140)best=s[i];}if(!best&&s.length)best=s[0];document.querySelectorAll('.nav-sec.cur').forEach(function(n){n.classList.remove('cur');});if(!best)return;var a=document.querySelector(\".nav-sec a.nav-h[href='#\"+best.id+\"']\");if(!a)return;a.parentNode.classList.add('cur');",
        # Keep the marked entry visible in a sidebar that lists every figure and
        # table and so runs well past one screen. The nav's own scrollTop is set
        # directly rather than calling scrollIntoView, which would also scroll
        # the page and fight the reader.
        "var nv=a.closest('nav.side');if(!nv)return;var at=a.offsetTop;",
        "if(at<nv.scrollTop||at+a.offsetHeight>nv.scrollTop+nv.clientHeight)",
        "nv.scrollTop=Math.max(0,at-nv.clientHeight/3);}\n",
        "window.addEventListener('scroll',cyCur,{passive:true});\n",
        "window.addEventListener('resize',cyCur,{passive:true});\n",
        # Opening or closing a section moves every section below it, so the
        # marked entry has to be recomputed then too.
        "document.addEventListener('toggle',function(e){",
        "if(e.target.tagName!=='DETAILS')return;",
        "if(e.target.open){var b=e.target.parentNode;",
        "if(b&&b.classList&&b.classList.contains('tab'))cyShow(b.id);}",
        "cySync();cyCur();cyImgs();},true);\n",
        # Back to top. Shown once the masthead has scrolled away.
        "function cyTopSync(){var ",
        "b=document.getElementById('cytop');if(!b)return;",
        "b.classList.toggle('on',(window.pageYOffset||document.documentElement.scrollTop)>300);}\n",
        "function cyTop(){var ",
        "m=window.matchMedia('(prefers-reduced-motion:reduce)').matches;",
        "window.scrollTo({top:0,behavior:m?'auto':'smooth'});}\n",
        "window.addEventListener('scroll',cyTopSync,{passive:true});\n",
        # Resizable sidebar. Dragging sets --side-w on :root within limits. The
        # width is stored per report.
        "var SIDE_MIN=180,SIDE_MAX=620;\n",
        "function cySideSet(w,save){w=Math.max(SIDE_MIN,Math.min(SIDE_MAX,Math.round(w)));",
        "document.documentElement.style.setProperty('--side-w',w+'px');",
        "if(save){try{localStorage.setItem('cyraven-side-w',w);}catch(e){}}",
        "return w;}\n",
        "function cySideInit(){var ",
        "g=document.querySelector('.side-grip');if(!g)return;",
        "try{var v=parseInt(localStorage.getItem('cyraven-side-w'),10);",
        "if(v)cySideSet(v,false);}catch(e){}\n",
        "g.addEventListener('pointerdown',function(e){e.preventDefault();",
        "g.setPointerCapture(e.pointerId);g.classList.add('drag');",
        "document.body.classList.add('resizing');});\n",
        "g.addEventListener('pointermove',function(e){",
        "if(!g.hasPointerCapture(e.pointerId))return;",
        "cySideSet(e.clientX,false);});\n",
        "function cySideEnd(e){if(!g.hasPointerCapture(e.pointerId))return;",
        "g.releasePointerCapture(e.pointerId);g.classList.remove('drag');",
        "document.body.classList.remove('resizing');",
        "cySideSet(parseInt(getComputedStyle(document.documentElement)",
        ".getPropertyValue('--side-w'),10)||268,true);cyCur();}\n",
        "g.addEventListener('pointerup',cySideEnd);",
        "g.addEventListener('pointercancel',cySideEnd);\n",
        "g.setAttribute('tabindex','0');g.setAttribute('role','separator');",
        "g.setAttribute('aria-orientation','vertical');",
        "g.setAttribute('aria-label','Resize contents sidebar');\n",
        "g.addEventListener('keydown',function(e){",
        "var d=e.key==='ArrowLeft'?-16:e.key==='ArrowRight'?16:0;if(!d)return;",
        "e.preventDefault();var ",
        "w=parseInt(getComputedStyle(document.documentElement)",
        ".getPropertyValue('--side-w'),10)||268;cySideSet(w+d,true);cyCur();});}\n",
        # ---- lazy images, downloads, the contents drawer, and search ---------
        # Written as one raw string: it is long, it is all one feature, and a
        # raw string spares every quote and backslash the escaping the blocks
        # above need.
        r"---(
function cyVis(el){for(var n=el.parentNode;n&&n!==document.body;n=n.parentNode){
if(n.tagName==='DETAILS'&&!n.open)return false;
if(n.classList&&n.classList.contains('pane')&&!n.classList.contains('active'))return false;}
return true;}
function cyImgs(all){document.querySelectorAll('img[data-src]').forEach(function(i){
if(all||cyVis(i)){i.src=i.getAttribute('data-src');i.removeAttribute('data-src');}});}
function cyDl(a){if(a.getAttribute('href')!=='#')return true;
var f=a.closest?a.closest('figure'):null,i=f?f.querySelector('img'):null;if(!i)return false;
a.href=i.getAttribute('data-src')||i.src;return true;}
function cySide(open){var b=document.body;if(open===undefined)open=!b.classList.contains('side-open');
b.classList.toggle('side-open',!!open);}
var CYIX=[],CYHITS=[],CYSEL=-1;
function cyTxt(el){return el?el.textContent.replace(/\s+/g,' ').trim():'';}
function cyIndex(){CYIX=[];document.querySelectorAll('section.sec').forEach(function(s){
var sn=cyTxt(s.querySelector('.sec-num')),st=cyTxt(s.querySelector('.sec-title')),d=[];
var bd=s.querySelector('.sec-body');
if(bd)for(var c=bd.firstElementChild;c;c=c.nextElementSibling)
if(c.tagName==='P'||(c.classList&&c.classList.contains('banner')))d.push(cyTxt(c));
CYIX.push({k:'Section',n:sn,t:st,d:d.join(' '),el:s,sec:''});
s.querySelectorAll('.tabbtn').forEach(function(b){
var pane=document.getElementById('pane-'+b.getAttribute('data-pane'));if(!pane)return;
var n=cyTxt(b.querySelector('.tnum')),t=cyTxt(b).slice(n.length).trim();
var fig=pane.querySelector('figure.fig'),tab=pane.querySelector('.tab');
if(fig)CYIX.push({k:'Figure',n:n,t:t,d:cyTxt(fig.querySelector('.fignote')),el:fig,sec:sn+' '+st});
if(tab)CYIX.push({k:'Table',n:n,t:t,d:cyTxt(tab.querySelector('.tabnote')),
x:(CY[tab.id]?CY[tab.id].cols.join(' '):'')+' '+cyTxt(tab.querySelector('.cols dl')),el:tab,sec:sn+' '+st,tid:tab.id});});});}
function cyRowCount(id,terms){var d=CY[id];if(!d)return 0;
if(!d.hay)d.hay=d.rows.map(function(r){return r.join(' ').toLowerCase();});
var c=0;for(var i=0;i<d.hay.length;i++){var h=d.hay[i],ok=true;
for(var j=0;j<terms.length;j++)if(h.indexOf(terms[j])<0){ok=false;break;}if(ok)c++;}return c;}
function cySearch(){var q=document.getElementById('cyq').value.trim().toLowerCase();
clearTimeout(cySearch.t);var box=document.getElementById('cyres');
if(!q){box.hidden=true;box.innerHTML='';CYHITS=[];CYSEL=-1;return;}
cySearch.t=setTimeout(function(){cyRun(q);},80);}
function cyRun(q){var terms=q.split(/\s+/).filter(Boolean),hits=[],named={};
CYIX.forEach(function(e,i){var t=e.t.toLowerCase(),n=e.n.toLowerCase(),d=(e.d||'').toLowerCase(),
x=(e.x||'').toLowerCase(),all=n+' '+t+' '+d+' '+x+' '+(e.sec||'').toLowerCase(),sc=0;
for(var j=0;j<terms.length;j++){var w=terms[j],p=t.indexOf(w);if(all.indexOf(w)<0)return;
sc+=p===0?12:p>0?8:(n===w?10:n.indexOf(w)===0?5:d.indexOf(w)>-1?3:x.indexOf(w)>-1?2:1);}
if(e.tid)named[e.tid]=1;hits.push({e:e,s:sc+(e.k==='Section'?2:0),i:i,rows:0});});
CYIX.forEach(function(e,i){if(!e.tid)return;var c=cyRowCount(e.tid,terms);
if(c)hits.push({e:e,s:named[e.tid]?0.5:1.5,i:i+0.5,rows:c});});
hits.sort(function(a,b){return b.s-a.s||a.i-b.i;});
CYHITS=hits.slice(0,40);CYSEL=CYHITS.length?0:-1;cyDraw(terms,hits.length);}
function cyHl(s,terms){s=String(s||'');var l=s.toLowerCase(),on=[],o='',m=false,i;
terms.forEach(function(w){var p=0;while(w&&(p=l.indexOf(w,p))>-1){for(i=p;i<p+w.length;i++)on[i]=1;p+=w.length;}});
for(i=0;i<s.length;i++){if(on[i]&&!m){o+='<mark>';m=true;}else if(!on[i]&&m){o+='</mark>';m=false;}
o+=cyEsc(s.charAt(i));}return o+(m?'</mark>':'');}
function cySnip(d,terms){if(!d)return '';var l=d.toLowerCase(),p=-1;
terms.forEach(function(w){var q=l.indexOf(w);if(q>-1&&(p<0||q<p))p=q;});
if(p<0)return d.length>150?d.slice(0,150)+'\u2026':d;var a=Math.max(0,p-50);
return (a?'\u2026':'')+d.slice(a,a+150)+(a+150<d.length?'\u2026':'');}
function cyDraw(terms,total){var box=document.getElementById('cyres');
if(!CYHITS.length){box.innerHTML="<div class='res-none'>Nothing matches every word. Try fewer or shorter words.</div>";
box.hidden=false;return;}
var h="<div class='res-head'>"+total+" match"+(total===1?'':'es')+
(total>CYHITS.length?', first '+CYHITS.length+' shown':'')+
" &middot; &uarr;&darr; move &middot; Enter opens &middot; Esc closes</div>";
CYHITS.forEach(function(r,i){var e=r.e,k=r.rows?'Rows':e.k,
sub=r.rows?r.rows+' matching row'+(r.rows===1?'':'s')+', opened filtered':cySnip(e.d||e.x||'',terms);
h+="<a class='res"+(i===CYSEL?' on':'')+"' role='option' onmousedown='event.preventDefault()' onclick='cyGo("+i+")'>"+
"<span class='k "+k+"'>"+k+"</span><span class='n'>"+cyEsc(e.n)+"</span><span class='t'>"+cyHl(e.t,terms)+"</span>"+
"<span class='s'>"+(e.sec?'in '+cyEsc(e.sec)+(sub?' &middot; ':''):'')+cyHl(sub,terms)+"</span></a>";});
box.innerHTML=h;box.hidden=false;}
function cyMark(){var rs=document.querySelectorAll('#cyres .res');
for(var i=0;i<rs.length;i++){rs[i].classList.toggle('on',i===CYSEL);
if(i===CYSEL&&rs[i].scrollIntoView)rs[i].scrollIntoView({block:'nearest'});}}
function cyKey(e){var n=CYHITS.length;
if(e.key==='ArrowDown'){e.preventDefault();if(n){CYSEL=(CYSEL+1)%n;cyMark();}}
else if(e.key==='ArrowUp'){e.preventDefault();if(n){CYSEL=(CYSEL-1+n)%n;cyMark();}}
else if(e.key==='Enter'){e.preventDefault();if(CYSEL>-1)cyGo(CYSEL);}
else if(e.key==='Escape'){e.stopPropagation();e.target.value='';cySearch();e.target.blur();}}
function cyGo(i){var r=CYHITS[i];if(!r)return;var e=r.e,el=e.el;
document.getElementById('cyres').hidden=true;cySide(false);
if(e.k==='Section'){var d=el.querySelector('details');if(d&&!d.open)d.open=true;}else cyReveal(el);
if(r.rows&&e.tid){var box=document.getElementById(e.tid),inp=box&&box.querySelector('input.search');
if(inp){inp.value=document.getElementById('cyq').value.trim();cyShow(e.tid);cyFilter(e.tid);}}
cySync();cyCur();cyImgs();
setTimeout(function(){el.scrollIntoView({block:'start'});el.classList.remove('flash');
void el.offsetWidth;el.classList.add('flash');},0);}
document.addEventListener('keydown',function(e){var t=e.target&&e.target.tagName;
if((e.key==='/'&&t!=='INPUT'&&t!=='TEXTAREA'&&t!=='SELECT')||((e.ctrlKey||e.metaKey)&&e.key==='k')){
var q=document.getElementById('cyq');if(q){e.preventDefault();q.focus();q.select();}}});
document.addEventListener('click',function(e){var b=document.querySelector('.sbox'),r=document.getElementById('cyres');
if(b&&r&&!b.contains(e.target))r.hidden=true;});
window.addEventListener('beforeprint',function(){cyImgs(true);});
)---",
        "document.addEventListener('DOMContentLoaded',function(){",
        "cyInit();cySideInit();cyTopSync();});\n"
    )
}

#' Write the HTML report of a run
#'
#' Shows the outputs in the order in which they should be read, since a problem
#' in one step affects the later ones. Sections without files are left out.
#'
#' The file is self-contained: figures are embedded at full resolution as data
#' URIs and tables as JSON, so the report can be moved or sent on its own.
#' Figures can be zoomed and downloaded. Tables can be searched, sorted, paged
#' and exported to CSV.
#'
#' When `failure` is supplied, the report describes a run that stopped early. A
#' section with the diagnosis comes first, followed by every output written
#' before the failure.
#'
#' @param outdir the results directory, which is also where the report is
#'   written
#' @param opt parsed options, used for the header
#' @param verdicts per-sample staining verdicts, used for the summary banner
#' @param failure a condition or message; when given, the report is written as
#'   the record of a failed run rather than a completed one.
#' @param images "embed" to carry every figure inside the file (the default),
#'   or "link" to reference the PNGs beside it, which makes a report of a few
#'   megabytes that shows its figures only while it stays in the results
#'   directory. Defaults to `opt$report_images`, then to
#'   `getOption("cyRAVEN.report_images", "embed")`.
#' @return the path, invisibly, or NULL when there is nothing to report
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' dir <- tempfile("results")
#' dir.create(dir)
#' write.csv(
#'     x$freq,
#'     file.path(dir, "population_frequencies.csv"),
#'     row.names = FALSE
#' )
#' fig_population_frequencies(
#'     x$freq,
#'     file.path(dir, "population_frequencies.png"),
#'     dpi = 100
#' )
#' write_run_report(dir)
#' list.files(dir)
#' @export
write_run_report <- function(
    outdir,
    opt = NULL,
    verdicts = NULL,
    failure = NULL,
    images = NULL
) {
    if (!dir.exists(outdir)) {
        return(invisible(NULL))
    }
    path <- file.path(outdir, "report.html")
    failed <- !is.null(failure)
    images <- images %||% opt$report_images %||% report_image_mode()
    if (!tolower(images[1]) %in% c("embed", "link", "linked")) {
        log_msg(
            "  NOTE --report-images '",
            images[1],
            "' is neither 'embed' nor 'link'; embedding the figures"
        )
    }
    .op <- options(
        cyRAVEN.report_images = images[1],
        cyRAVEN.separation = separation_word_of(outdir)
    )
    on.exit(options(.op), add = TRUE)
    linked <- identical(report_image_mode(), "link")
    # Files a multi-panel run writes once per panel, as stem_panel_N.
    panels_of <- function(stem, ext = "png") {
        output_list(outdir, paste0("^", stem, "(_panel_[0-9]+)?[.]", ext, "$"))
    }

    # The banner. A run whose staining QC excluded samples says so before
    # anything else, because every frequency below is computed without them.
    banner <- ""
    if (failed) {
        banner <- failure_block(failure, outdir, opt)
    } else if (!is.null(verdicts) && length(verdicts)) {
        st <- vapply(
            verdicts,
            function(v) v$qc_status %||% "pass",
            character(1)
        )
        ctl <- vapply(verdicts, function(v) isTRUE(v$is_control), logical(1))
        nfail <- sum(st == "failed" & !ctl)
        banner <- if (nfail) {
            sprintf(
                "<div class='banner stop'><b>%d of %d sample(s) failed staining QC and are left out of all tests.</b> The reason is given in staining_qc.csv.</div>",
                nfail,
                length(st)
            )
        } else {
            sprintf(
                "<div class='banner ok'>All %d declared sample(s) passed staining QC.</div>",
                sum(!ctl)
            )
        }
    }

    secs <- list(
        report_section(
            outdir,
            "s1",
            "Gate placement",
            c(
                paste(
                    "The figures show the scatter gate and the cut for each",
                    "marker in every sample, drawn on the density of the",
                    "cells it was calculated from. Look at these figures",
                    "before using any number in this report."
                ),
                paste(
                    "A cut in the valley between two peaks is well supported",
                    "by the data. If a marker has only one peak, there is no",
                    "valley. The cut is then placed at the upper edge of the",
                    "peak (tail gate) or at a fixed quantile. Such a cut can",
                    "be correct, but the data do not show two separate",
                    "populations. These cuts are drawn in red."
                )
            ),
            figures = c("recon_diagnostics.png", "gating_qc.png"),
            open = TRUE
        ),

        report_section(
            outdir,
            "s2",
            "Acquisition stability",
            c(
                paste(
                    "The acquisition is divided into time intervals of equal",
                    "length. For each interval the event rate and the median",
                    "of each channel are compared with the rest of the file.",
                    "A long drop in the event rate can be a partial clog, a",
                    "short spike an air bubble, and a step a change of",
                    "settings. If the signal changes during the acquisition,",
                    "one cut does not fit the whole file."
                ),
                paste(
                    "acquisition_qc.csv gives the result per file.",
                    "acquisition_qc_impact.csv shows how much each percentage",
                    "would change without the flagged intervals. Compare this",
                    "change with the gate uncertainty in @@REF:s6@@. If it is",
                    "smaller, the flagged intervals have little influence on",
                    "the result."
                ),
                paste(
                    "Flagged events are kept unless --drop-unstable-events",
                    "was set."
                )
            ),
            figures = "acquisition_qc.png",
            tables = c(
                "acquisition_qc.csv",
                "acquisition_qc_impact.csv",
                "acquisition_qc_bins.csv"
            )
        ),

        report_section(
            outdir,
            "s3",
            "Staining quality control",
            c(
                paste(
                    "Each sample passes or fails. A sample fails if no CD45+",
                    "peak can be found, because its percentages would then",
                    "not refer to leukocytes. Failed samples are left out of",
                    "all tests, unless --include-qc-failed was set. The",
                    "reason is given in staining_qc.csv."
                ),
                paste(
                    "margin_events.csv shows the events removed at the",
                    "maximum of a channel. compensation_status.csv shows for",
                    "each file how the dyes were separated: by unmixing",
                    "(spectral instruments) or by compensation with a",
                    "spillover matrix."
                )
            ),
            tables = c(
                "staining_qc.csv",
                "lineage_staining.csv",
                "lineage_conflicts.csv",
                "mass_events.csv",
                "mass_cuts.csv",
                "margin_events.csv",
                "compensation_status.csv",
                "spillover_controls.csv",
                "spillover_check.csv",
                "detector_settings.csv",
                "scatter_core.csv"
            )
        ),

        report_section(
            outdir,
            "s4",
            "Phenotype concordance",
            c(
                paste(
                    "The heatmap shows the median intensity of each marker in",
                    "each population, as z-scores over the populations. A",
                    "population should be high for the markers in its",
                    "definition. If it is not, its gate is probably wrong."
                ),
                paste(
                    "population_purity.csv looks for other cell types inside",
                    "a population. It gives the share of cells that are",
                    "positive for a lineage marker of another population, and",
                    "whether that marker has two peaks inside the population."
                ),
                paste(
                    "The second heatmap shows how each population is divided",
                    "between the study groups. All groups are first scaled to",
                    "the same number of cells, so group size has no influence."
                )
            ),
            figures = c(
                "population_marker_heatmap.png",
                "cohort_composition_heatmap.png"
            ),
            tables = c("population_purity.csv")
        ),

        report_section(
            outdir,
            "s4b",
            "Marker intensity (MFI)",
            c(
                paste(
                    "Median fluorescence intensity (MFI) per population and",
                    "marker, in instrument units. The median is calculated",
                    "per sample first, and then over the samples. Every",
                    "sample therefore has the same weight, whatever its",
                    "number of cells."
                ),
                paste(
                    "<b>Heatmap:</b> the number is the MFI. The colour is",
                    "scaled per marker, so compare colours within a marker",
                    "and not between markers. The bar shows the share of",
                    "CD45+ cells."
                ),
                paste(
                    "<b>Dot plot:</b> the size is the percent of positive",
                    "cells. The colour is the scaled median of all cells of",
                    "the population, from dark (low) to yellow (high). If",
                    "only a few cells are positive, the median stays low even",
                    "when these cells are bright."
                ),
                "Group comparisons of these values are in @@REF:s8@@."
            ),
            figures = c(
                panels_of("population_mfi_heatmap"),
                panels_of("population_mfi_dotplot"),
                panels_of("population_mfi_heatmap_by_group")
            ),
            tables = c(
                "population_mfi_summary.csv",
                "population_marker_mfi.csv"
            )
        ),

        report_section(
            outdir,
            "s5",
            "Cut sources, spillover spreading and @@SEP@@",
            c(
                paste(
                    "<b>Source of the cuts.</b> A cut is placed at the",
                    "density minimum (valley) between negative and positive",
                    "cells. If there is no valley, it is placed at the upper",
                    "edge of the main peak (tail gate) or at a fixed",
                    "quantile. A cut can also come from an unstained or FMO",
                    "control, from the other samples (peer_median), or be set",
                    "by hand. The source column of thresholds_used.csv says",
                    "which was used."
                ),
                paste(
                    "<b>Spillover spreading.</b> Light from a bright dye also",
                    "reaches the detectors of other dyes. @@Sep@@ removes",
                    "this signal on average, but its random variation stays.",
                    "The negative cells of the other channel therefore become",
                    "wider, and the valley can disappear. In",
                    "spreading_receivers.csv, fallback_rate is the share of",
                    "samples in which a marker had no valley. If a marker has",
                    "both a high fallback_rate and strong spreading,",
                    "spreading is the likely cause. Moving the gate does not",
                    "help; another dye for one of the two markers does. If",
                    "spreading is low, possible causes are too few positive",
                    "cells or a poorly titrated antibody."
                ),
                paste(
                    "<b>Errors in the @@SEP@@.</b> Here the negative cells of",
                    "one channel move up or down in cells that are bright in",
                    "another channel. Down means that too much was",
                    "subtracted. Up means that too little was subtracted, or",
                    "that the cells carry both markers. unmixing_qc.csv lists",
                    "the samples with shifts that the other samples do not",
                    "have, and each listed sample has its own figure."
                )
            ),
            figures = c(
                "unmixing_residual.png",
                "unmixing_qc.png",
                file.path(
                    "unmixing_qc",
                    output_list(outdir, "[.]png$", dir = "unmixing_qc")
                ),
                output_list(outdir, "^(pair|contour)_gates_.*[.]png$")
            ),
            tables = c(
                "thresholds_used.csv",
                "thresholds_within_parents.csv",
                "pair_cuts.csv",
                "contour_cuts.csv",
                "threshold_scale_qc.csv",
                "fmo_agreement.csv",
                "spreading_receivers.csv",
                "spreading_pairs.csv",
                "panel_spectral_complexity.csv",
                "residual_spillover_pairs.csv",
                "unmixing_qc.csv",
                "unmixing_residual.csv",
                "unmixing_residual_dyes.csv",
                "autofluorescence_spill.csv",
                "autofluorescence_qc.csv",
                "autofluorescence_index.csv",
                "spillover_spreading_matrix.csv",
                "single_stain_controls.csv",
                "spread_positive_check.csv",
                "mass_spillover_positive.csv",
                "mass_spillover_pairs.csv"
            )
        ),

        report_section(
            outdir,
            "s6",
            "Gate uncertainty and detection limits",
            c(
                paste(
                    "Each percentage has two kinds of uncertainty. The gate",
                    "uncertainty shows how much the percentage changes if the",
                    "cut moves within its own uncertainty.",
                    "uncertainty_budget.csv shows which marker contributes",
                    "most. The counting uncertainty depends on the number of",
                    "events."
                ),
                paste(
                    "The two are independent. A cut in a wide valley is",
                    "precise even if few cells lie above it, but the",
                    "percentage of those few cells is still imprecise."
                ),
                paste(
                    "detection_limits.png shows whether a population has",
                    "enough events to be detected (LOD) and to be quantified",
                    "(LOQ). If it has too few, moving the gate does not help;",
                    "more events must be acquired."
                )
            ),
            figures = c(
                "frequency_uncertainty.png",
                "uncertainty_budget.png",
                "detection_limits.png"
            ),
            tables = c("uncertainty_budget.csv", "threshold_uncertainty.csv")
        ),

        report_section(
            outdir,
            "s7",
            "Population abundance and the shared embedding",
            c(
                paste(
                    "The main result is pct_of_cd45_pos, the percent of CD45+",
                    "cells. The column count is the number of recorded",
                    "events. It depends on how long the sample was acquired",
                    "and is not a cell concentration."
                ),
                paste(
                    "One UMAP is calculated for all samples together, so",
                    "positions can be compared between samples."
                ),
                paste(
                    "The unsupervised clustering does not use the population",
                    "definitions and can be used to check them. A cluster of",
                    "mostly unlabelled cells is a cell type that the",
                    "definitions do not cover. A population that is spread",
                    "over many clusters probably contains several cell types."
                )
            ),
            # The stem and not the bare name, so that the marker grids per
            # timepoint are listed beside the pooled one, pooled first.
            # umap_composition comes first among the embeddings, because it
            # explains the colours.
            figures = c(
                "population_frequencies.png",
                pooled_then_split(outdir, "umap_composition"),
                "umap_populations.png",
                "umap_overview.png",
                "umap_overview_by_group.png",
                pooled_then_split(outdir, "umap_markers"),
                "umap_density.png",
                "umap_density_by_group.png",
                "umap_multigraph_overlay.png",
                "unsupervised_clusters.png"
            ),
            tables = c(
                "population_frequencies.csv",
                panels_of("population_composition", "csv"),
                sort(output_list(
                    outdir,
                    paste0(
                        "^population_composition(_panel_[0-9]+)?_by_timepoint[.]csv$"
                    )
                )),
                "gate_counts.csv",
                "cluster_gate_agreement_populations.csv",
                "cluster_gate_agreement_clusters.csv",
                "subcluster_marker_shifts.csv",
                "unsupervised_clusters.csv",
                "cells_umap.csv"
            )
        ),

        # The per-marker embeddings sit in their own directory because a run
        # writes one per marker and again per category, which is dozens of
        # files. They are the same shared embedding as section 7 with one
        # marker's intensity on it, so they belong beside it. Numbered 7b rather
        # than renumbering everything below, which would break every anchor an
        # existing report already carries.
        report_section(
            outdir,
            "s7b",
            "The embedding, one marker at a time",
            c(
                paste(
                    "The same UMAP, coloured by one marker per figure. Each",
                    "marker is shown for all samples together and then split",
                    "by each column of the sample sheet."
                ),
                paste(
                    "Start with the figure for all samples. The split figures",
                    "show the same cells at the same positions. If an area",
                    "looks fuller in one group, that group has more cells",
                    "there. If its colour differs, the marker intensity",
                    "differs."
                )
            ),
            figures = marker_umap_files(outdir)
        ),

        report_section(
            outdir,
            "s8",
            "Between-group differences",
            c(
                paste(
                    "Each sample gives one value per population. The tests",
                    "compare samples, not single cells. If a donor has",
                    "several samples in one group, their median is used, so",
                    "each donor counts once."
                ),
                paste(
                    "Read the tables in this order: first the adjusted",
                    "p-value, then Cliff's delta (effect size, from -1 to 1),",
                    "then difference_over_gate_u, the difference between the",
                    "groups divided by the gate uncertainty. If this value is",
                    "below 1, the difference is smaller than the uncertainty",
                    "of the gate and can come from the position of the cut.",
                    "difference_over_total_u also includes the counting",
                    "uncertainty. Both describe how repeatable the cut is,",
                    "not whether it is in the right place. Check",
                    "no_minimum_reference and no_minimum_comparison for that:",
                    "they count the samples whose cut had no density minimum."
                ),
                paste(
                    "Percentages of the same parent depend on each other: if",
                    "one rises, others must fall. The comparison is therefore",
                    "repeated on centred log-ratios.",
                    "compositional_concordance.csv shows whether both give",
                    "the same result."
                ),
                paste(
                    "design_feasibility.csv lists the comparisons that were",
                    "not possible with this design. They are missing from the",
                    "results, which does not mean that there was no",
                    "difference."
                )
            ),
            # group_differences.png comes first, because it shows the whole
            # comparison on one pair of axes. population_trajectories.png comes
            # last and exists only for repeated measures. The figure by
            # timepoint follows its pooled version.
            figures = c(
                "group_differences.png",
                "group_comparison.png",
                "marker_state.png",
                pooled_then_split(
                    outdir,
                    "functional_markers",
                    suffix = "_by_timepoint"
                ),
                pooled_then_split(
                    outdir,
                    "population_ratios",
                    suffix = "_by_timepoint"
                ),
                "absolute_counts.png",
                "absolute_counts_qc.png",
                # absolute_vs_share was named by no section at all and reached
                # the reader only through the catch-all. It is a counting
                # figure and belongs beside the other two.
                "absolute_vs_share.png",
                "absolute_vs_share_by_timepoint.png",
                "population_trajectories.png"
            ),
            # design_feasibility comes first because it decides which of the
            # tests below exist at all: a comparison it rules out is absent from
            # the results rather than negative, and a reader who meets that
            # table after the p-values has already drawn the wrong conclusion
            # from their absence. The four tables after it were reaching section
            # 11, the catch-all, whose own comment says a non-empty section 11
            # means a named section is missing an entry. These are those
            # entries.
            tables = c(
                "design_feasibility.csv",
                "group_comparison_stats.csv",
                "compositional_concordance.csv",
                "compositional_clr_stats.csv",
                "marker_state_stats.csv",
                "functional_markers.csv",
                "functional_markers_stats.csv",
                "population_ratios.csv",
                "population_ratios_stats.csv",
                "absolute_counts.csv",
                "absolute_counts_stats.csv",
                "absolute_counts_raw.csv",
                # These were reaching the catch-all, whose whole purpose is to
                # be empty. Paired, mixed-model and covariate-adjusted tests are
                # between-group results and belong beside the others.
                "paired_comparison_stats.csv",
                "mixed_abundance_stats.csv",
                "covariate_adjusted_stats.csv",
                "subcluster_marker_shifts.csv",
                "normality_tests.csv",
                "parametric_tests.csv",
                "posthoc_tests.csv",
                "statistical_methods.csv"
            )
        ),

        report_section(
            outdir,
            "s8b",
            "Clinical variables",
            c(
                paste(
                    "Each clinical variable is compared with each population,",
                    "and with the marker intensities in the populations",
                    "listed in functional_markers.csv. Numeric variables are",
                    "tested with Spearman's correlation, variables with two",
                    "levels with the Wilcoxon test, and variables with more",
                    "levels with the Kruskal-Wallis test. p-values are",
                    "adjusted within each variable, not over all variables."
                ),
                paste(
                    "With few samples only very large effects can be",
                    "detected, so a non-significant result does not show that",
                    "there is no effect. Look at the effect size as well. The",
                    "column underpowered marks tests with fewer than ten",
                    "samples."
                ),
                paste(
                    "The first figure shows how the clinical variables",
                    "correlate with each other. If two variables are strongly",
                    "correlated, their results are not independent."
                ),
                paste(
                    "An outcome with two levels is compared as two groups.",
                    "This is not a survival analysis, because the time to the",
                    "event is not used."
                )
            ),
            # In explicit order: the correlogram first, as the description of
            # the section says. The pattern at the end adds the figures of the
            # single variables. It accepts capital letters, because the file
            # name keeps the case of the column (clinical_SOFA.png).
            figures = unique(c(
                "clinical_variables_correlation.png",
                "clinical_association.png",
                "clinical_association_markers.png",
                "clinical_landscape.png",
                output_list(outdir, "^clinical_effects_[A-Za-z0-9_]+[.]png$"),
                output_list(outdir, "^clinical_[A-Za-z0-9_]+[.]png$")
            )),
            tables = c(
                "clinical_association.csv",
                "clinical_association_markers.csv"
            )
        ),

        # s8c, not s8b: the clinical section above already claims s8b, and two
        # sections sharing an HTML id means every "#s8b" link, the sidebar entry
        # for this section included, lands on the first of them, so this section
        # was unreachable from the contents.
        report_section(
            outdir,
            "s8c",
            "Change between timepoints",
            c(
                paste(
                    "The same patients were sampled at each timepoint, so the",
                    "samples are paired. Each line is one patient, and the",
                    "thick line is the median. Look at whether the lines of",
                    "most patients go in the same direction."
                ),
                paste(
                    "The trajectories use a log axis, so a doubling and a",
                    "halving have the same height. If total cell counts were",
                    "supplied, compare cells_per_ml between timepoints and",
                    "not cells_absolute, because the volume of blood can",
                    "differ."
                ),
                paste(
                    "The balance figure shows the ratio of two subsets of one",
                    "compartment. This ratio can change while the size of the",
                    "compartment stays the same."
                ),
                paste(
                    "The figures show no p-values. A paired test is available",
                    "with --paired-column and is written to",
                    "paired_comparison_stats.csv."
                )
            ),
            figures = c(
                output_list(
                    outdir,
                    "^timepoint_trajectories_[A-Za-z0-9_]+[.]png$"
                ),
                "timepoint_subset_balance.png",
                "timepoint_marker_intensity.png"
            )
        ),

        report_section(
            outdir,
            "s9",
            "Batch effects and confounding",
            c(
                paste(
                    "A variable such as age or batch can confound a",
                    "comparison if it differs between the groups and is also",
                    "associated with the measured value within the groups.",
                    "confounding_diagnostics.csv tests both."
                ),
                paste(
                    "threshold_drift.png shows whether the cuts differ",
                    "between the study groups. If they do, a difference in",
                    "abundance can come from the cut."
                ),
                paste(
                    "batch_group_confounding.csv gives Cramer's V between",
                    "batch and group (0: independent, 1: fully linked). If",
                    "the value is too high, --correct-batch is refused,",
                    "because removing the batch effect would also remove the",
                    "difference between the groups."
                )
            ),
            # populations_by_batch shows whether the reported frequencies differ
            # between batches, batch_diagnostic whether the embedding does.
            figures = c(
                "threshold_drift.png",
                "drift_over_time.png",
                "batch_diagnostic.png",
                "populations_by_batch.png",
                "sample_ordination.png"
            ),
            tables = c(
                "threshold_drift_stats.csv",
                "confounding_diagnostics.csv",
                "acquisition_design_checks.csv",
                "acquisition_design.csv",
                "drift_over_time.csv",
                "drift_over_time_outside.csv",
                "shared_day_sensitivity.csv",
                "batch_group_confounding.csv",
                "batch_mixing_stats.csv",
                "marker_batch_drift.csv"
            )
        ),

        report_section(
            outdir,
            "s10",
            "Comparison with a baseline run",
            c(
                paste(
                    "The cuts and percentages of this run are compared with an",
                    "earlier accepted run (--baseline)."
                ),
                paste(
                    "The check within a run compares each sample with the",
                    "other samples and finds single outliers. If all samples",
                    "have shifted together, only a comparison with an earlier",
                    "run shows it."
                )
            ),
            tables = c(
                "specification_conformance.csv",
                "specification_changes.csv"
            )
        )
    )

    # Unsupervised discovery. The main figures of explore, placed after
    # Provenance and before the declared analysis, because they do not depend on
    # the specification. Within a run explore is computed last and does not
    # affect the declared figures. spec_gaps.csv and
    # suggested_config_next_run.yaml can be used as --config of a later run.
    if (length(output_list(outdir, dir = "explore", recursive = TRUE))) {
        .exfig <- c(
            "explore_cluster_identity.png",
            "explore_umap_composition.png",
            "explore_umap_clusters.png",
            "explore_cluster_mfi_heatmap.png",
            "explore_cluster_mfi_dotplot.png",
            "explore_cluster_mfi_heatmap_by_group.png",
            "explore_cluster_median_heatmap.png",
            "explore_cluster_heatmap.png",
            "explore_umap_markers.png",
            "explore_umap_by_group.png",
            "explore_absolute_vs_share.png",
            "explore_total_counts_qc.png"
        )
        .exfig <- .exfig[file.exists(output_path(
            outdir,
            file.path("explore", .exfig)
        ))]
        .extab <- c(
            "explore_cluster_identity.csv",
            "explore_findings.csv",
            "explore_cluster_composition.csv",
            "explore_cluster_mfi.csv",
            "explore_cluster_profile.csv",
            "explore_vs_populations.csv",
            "explore_population_split.csv",
            "explore_cluster_abundance.csv",
            "explore_provenance.csv"
        )
        .extab <- .extab[file.exists(output_path(
            outdir,
            file.path("explore", .extab)
        ))]
        if (length(.exfig) || length(.extab)) {
            secs <- c(
                secs,
                list(report_section(
                    outdir,
                    "s0b",
                    "Unsupervised discovery",
                    c(
                        paste(
                            "These clusters were calculated without the",
                            "population definitions, so they can be used to",
                            "check them. Start with the identity figure. It",
                            "shows which declared population each cluster",
                            "matches best. An undescribed cluster matches",
                            "none of them: its cells are missing from the",
                            "definitions."
                        ),
                        paste(
                            "The results in the other sections do not use",
                            "these clusters. Suggestions for the next run are",
                            "in spec_gaps.csv and",
                            "suggested_config_next_run.yaml. All figures are",
                            "in explore_report.html."
                        )
                    ),
                    figures = file.path("explore", .exfig),
                    tables = file.path("explore", .extab)
                ))
            )
        }
    }

    # The figures split by timepoint. One section per visit, because each visit
    # writes the same file names, which label the tabs.
    .bytp <- output_list_dirs(outdir, "by_timepoint")
    if (length(.bytp)) {
        for (.lv in .bytp) {
            .figs <- output_list(
                outdir,
                "[.]png$",
                dir = file.path("by_timepoint", .lv)
            )
            if (!length(.figs)) {
                next
            }
            secs <- c(
                secs,
                list(report_section(
                    outdir,
                    paste0("s7e-", gsub("[^A-Za-z0-9]+", "-", .lv)),
                    paste0("The figure set at ", .lv),
                    c(
                        paste(
                            "The same figures as in the sections above, with",
                            "only the samples of this timepoint. The UMAP and",
                            "the cuts are the same as for all samples, so the",
                            "figures of different timepoints can be compared",
                            "directly."
                        ),
                        paste(
                            "No p-values are shown, because one timepoint",
                            "usually has too few samples per group for a test."
                        )
                    ),
                    figures = file.path("by_timepoint", .lv, .figs)
                ))
            )
        }
    }

    # Reading order. The sections follow the order in which the run computes
    # them, so that a result comes after the checks it depends on. There are two
    # exceptions, both above: Provenance comes first, and unsupervised discovery
    # comes before the declared analysis. Sections that are not named here
    # follow at the end.
    .reading_order <- c(
        "s0", # provenance: what produced this folder
        "s0b", # unsupervised discovery, pulled forward
        "s2", # STEP 1b  acquisition stability
        "s1", # STEP 2   gate placement
        "s5", # STEP 2/3 threshold provenance and spreading
        "s3", # STEP 3   staining quality control
        "s4", # STEP 4   phenotype concordance
        "s4b", # STEP 7   marker intensity (MFI), read with the phenotype
        "s6", # STEP 4b  gate uncertainty and detection limits
        "s7", # STEP 6/7 abundance and the shared embedding
        "s7b", # STEP 6   the embedding, one marker at a time
        "s8", # STEP 7   between-group differences
        "s8b", # STEP 7   clinical variables
        "s8c", # STEP 7d  change over the admission course
        "s9", # STEP 7c  confounding and batch structure
        "s10"
    ) # STEP 7c  agreement with a baseline
    .ids <- vapply(secs, function(s) s$id %||% "", character(1))
    .rank <- match(.ids, .reading_order)
    # The by-timepoint sections (STEP 7e) sort after everything named above and
    # among themselves by visit, which list.dirs already returned in order.
    secs <- secs[order(is.na(.rank), .rank, seq_along(secs))]

    # Files that no section names are collected in a last section. If it is not
    # empty for a standard run, an entry is missing above. The listing is
    # recursive, so that files in subfolders are found.
    #
    # patient_metadata_english.csv is named here, because the Provenance section
    # that shows it is built after this step.
    provenance_tables <- output_find(outdir, "patient_metadata_english.csv")
    used <- c(unlist(lapply(secs, `[[`, "used")), provenance_tables)
    rest_fig <- setdiff(list.files(outdir, "[.]png$", recursive = TRUE), used)
    rest_tab <- setdiff(list.files(outdir, "[.]csv$", recursive = TRUE), used)
    # An HTML output cannot be embedded as a figure or a table, so it would be
    # invisible here however the listing is done. It is named instead.
    other_html <- setdiff(
        list.files(outdir, "[.]html$", recursive = TRUE),
        "report.html"
    )
    secs <- c(
        secs,
        list(report_section(
            outdir,
            "s11",
            "Further outputs",
            paste(
                "All other files of this run. They come from optional",
                "settings or from steps that the sections above do not cover.",
                "Each file is described under \"Every output file\" in the",
                "Advanced article."
            ),
            figures = rest_fig,
            tables = rest_tab,
            body = if (length(other_html)) {
                paste0(
                    "<p>This run also wrote ",
                    paste(
                        sprintf(
                            "<span class='mono'>%s</span>",
                            html_escape(other_html)
                        ),
                        collapse = ", "
                    ),
                    ". Open it from the results directory.</p>"
                )
            } else {
                NULL
            }
        ))
    )

    # Provenance (which run, input, options and package versions) is written
    # only when there are other sections, and comes first.
    if (length(Filter(function(s) nzchar(s$html), secs)) || failed) {
        secs <- c(
            list(report_section(
                outdir,
                "s0",
                "Provenance",
                "How this folder was made, and how to use this report.",
                tables = provenance_tables,
                body = paste0(
                    if (linked) {
                        paste0(
                            "<p>The figures are linked (--report-images ",
                            "link). They are shown only while this file stays ",
                            "in the results directory. The tables are part of ",
                            "the file."
                        )
                    } else {
                        paste0(
                            "<p>All figures and tables are part of this file. ",
                            "It can be moved, sent or archived on its own and ",
                            "needs no network. --report-images link writes a ",
                            "smaller file that links to the figures."
                        )
                    },
                    "</p><p>The search bar at the top finds sections, ",
                    "figures, tables and table rows (press / to start). Click ",
                    "a figure to zoom. Tables can be searched, sorted by a ",
                    "click on a column heading, and exported to CSV as ",
                    "shown.</p><p>Package versions, the command and all ",
                    "options are recorded in <span ",
                    "class='mono'>00_run/txt/run_manifest.txt</span>",
                    if (file.exists(output_path(outdir, "miflowcyt.md"))) {
                        " and <span class='mono'>miflowcyt.md</span>"
                    } else {
                        ""
                    },
                    " in the results directory.</p>"
                ),
                open = TRUE
            )),
            secs
        )
    }

    secs <- report_number(secs)
    # A failed run without any output still gets a report with the diagnosis.
    if (!length(secs) && !failed) {
        return(invisible(NULL))
    }

    nfig <- sum(vapply(secs, `[[`, integer(1), "n_fig"))
    ntab <- sum(vapply(secs, `[[`, integer(1), "n_tab"))

    # One masthead block: the mark, and to its right the name, then what this
    # file is and when, then the note on how to read it. Everything identifying
    # the document sits in one column against the logo instead of trailing down
    # the page as three unrelated blocks. Expand and Collapse all live in the
    # search bar above it, which stays on screen.
    masthead <- local({
        logo <- report_logo_uri()
        paste0(
            "<header class='masthead'>",
            if (!is.na(logo)) {
                sprintf("<img class='brand' src='%s' alt='cyRAVEN'/>", logo)
            } else {
                ""
            },
            "<div class='mast-id'>",
            sprintf(
                "<h1>cyRAVEN%s</h1>",
                if (failed) " &mdash; FAILED" else ""
            ),
            sprintf(
                paste0(
                    "<p class='meta'>Run report &middot; %s &middot; cyRAVEN ",
                    "%s &middot; %d sections, %d figures, %d tables, %s</p>"
                ),
                html_escape(format(Sys.time(), tz = "UTC", usetz = TRUE)),
                html_escape(tryCatch(
                    as.character(utils::packageVersion("cyRAVEN")),
                    error = function(e) "unknown"
                )),
                length(secs),
                nfig,
                ntab,
                if (linked) {
                    "figures linked from this directory"
                } else {
                    "all embedded"
                }
            ),
            # Only the failed run carries a masthead note. A completed one used
            # to carry a reading-order instruction here; it said nothing the
            # section order does not already say, and it sat above every report
            # whether or not the reader had asked for guidance.
            if (failed) {
                sprintf(
                    "<div class='banner warn mast-note'>%s</div>",
                    paste(
                        "This report shows what was written before the run",
                        "stopped. Later steps did not run, so their sections",
                        "are missing."
                    )
                )
            } else {
                ""
            },
            "</div></header>"
        )
    })

    writeLines(
        report_page(secs, "cyRAVEN run report", masthead, banner),
        path,
        useBytes = TRUE
    )
    sz <- file.size(path)
    log_msg(
        "wrote report.html (",
        if (failed) "FAILED run, " else "",
        length(secs),
        " numbered section(s), ",
        nfig,
        " figure(s) ",
        if (linked) "linked" else "embedded",
        " and ",
        ntab,
        " table(s) embedded, ",
        format(round(sz / 1024^2, 1), nsmall = 1),
        " MB, ",
        if (linked) {
            "figures read from this directory"
        } else {
            "self-contained: it references no other file"
        },
        ")"
    )
    invisible(path)
}
