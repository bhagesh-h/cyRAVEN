#' @keywords internal
"_PACKAGE"

#' @section Overview: [run_cyraven()] analyses a folder of FCS files or a
#' `flowSet` in the stages below and returns the population table as a
#' `SummarizedExperiment`. Each stage can also be called on its own:
#'
#' \enumerate{
#'   \item **Read**: [read_fcs_resolved()] resolves `$PnN`/`$PnS` to marker
#'     symbols, one channel per detector, linearises log-amplified channels,
#'     removes margin events, and applies the spillover matrix when the file
#'     carries one.
#'   \item **Transform**: [derive_cofactor_pooled()] derives the arcsinh
#'     cofactor from the scatter-gated single cells, per panel or per marker.
#'   \item **Gate**: [apply_gate_hierarchy()] derives scatter, singlet,
#'     viability and CD45 gates per sample; [density_valley()] places each
#'     marker threshold in the gap between negative and positive cells of that
#'     sample.
#'   \item **Score**: [score_populations()] counts the populations defined in the
#'     config (see "Config" in
#'     `vignette("options", package = "cyRAVEN")`).
#'   \item **Embed**: [run_umap()] builds one shared embedding per marker
#'     panel from a size-balanced subsample.
#'   \item **Test**: [stats_group_comparison()] for abundance,
#'     [stats_marker_state()] for marker state, both on per-sample values.
#'   \item **Diagnose**: [batch_mixing_report()], [stats_threshold_drift()],
#'     [stats_confounding()] and [cluster_gate_agreement()].
#'   \item **Explain**: [explain_cluster()] takes a cluster that matches no defined
#'     population and finds gates on pairs of markers that select its cells. It
#'     does not change the scored populations.
#'   \item **Report**: figures and CSVs, plus [write_run_manifest()].
#' }
#'
#' `system.file("scripts", "cyraven.R", package = "cyRAVEN")` runs the same
#' function from the command line.
#'
#' @section Statistics:
#' Tests use one value per sample. Cells of one sample are not independent
#' observations, so results computed on pooled cells have no p-value and are
#' labelled descriptive. See "Statistics" in
#' `vignette("advanced", package = "cyRAVEN")`.
#'
#' @section Options:
#' \describe{
#'   \item{`cyRAVEN.verbose`}{one of `"none"`, `"inform"` (default) or
#'     `"debug"`; controls progress messaging. All messaging goes through
#'     [message()], so [suppressMessages()] also works.}
#'   \item{`cyRAVEN.max_raster_px`}{hard ceiling on any figure's pixel
#'     dimension (default 30000), below the graphics device limit.}
#' }
#'
#' @name cyRAVEN-package
#' @aliases cyRAVEN
#'
#' @import ggplot2
#' @import stats
#' @importFrom grDevices col2rgb convertColor
#' @importFrom grid unit gpar viewport pushViewport popViewport grid.newpage
#'   grid.draw grid.text grid.layout
#' @importFrom utils capture.output head modifyList packageVersion read.csv
#'   sessionInfo str tail write.csv
NULL

# Names that R CMD check cannot resolve statically because they are column names
# evaluated inside ggplot2 aesthetics or data.table expressions. Declaring them
# is the documented remedy; it is not a way of silencing a genuine unbound
# variable, and every name below is a column that exists in the data frame the
# expression is evaluated against.
utils::globalVariables(c(
    "PC1",
    "PC2",
    # ggplot2 non-standard evaluation in explore_figures()
    "cluster",
    ".batch",
    ".cluster",
    ".lisi",
    ".txt_col",
    "cells_per_ul",
    "clr",
    "cond",
    "count",
    "density",
    "event_index",
    "file_event",
    "facet",
    "group",
    "is_control",
    "label",
    "lisi",
    "marker",
    "md",
    "mean_val",
    "median_asinh",
    "n_cells",
    "pair",
    "panel",
    "pct",
    "pct_of_cd45_pos",
    "pct_positive",
    "population",
    "population_label",
    "qc_status",
    "sample_id",
    "sub",
    "threshold",
    "umap_1",
    "umap_2",
    "value",
    "x",
    "y",
    "shift",
    "side",
    "med",
    "cut",
    "step",
    "who",
    "dev",
    "fill",
    "role",
    "rsd",
    # ggplot2 aesthetics evaluated against columns built inside the figure
    # functions themselves, and therefore invisible to static analysis.
    # `hj` is the label justification fig_gating_qc() assigns per cut, so a
    # label in the right half of a panel is written to the left of its line.
    "cd45",
    "fsc",
    "hj",
    "lab",
    "needs_review",
    "row_label",
    "ssc",
    "tag",
    # Uncertainty figures: `lo`/`hi` are the interval bounds and `grp` the study
    # group, all three assigned onto the frame a few lines above the plot call;
    # `u_pct_points` and `term` are columns of the budget table.
    "grp",
    "hi",
    "lo",
    "term",
    "u_pct_points",
    # Detection limits figure: `detection` is the verdict column and `n` the
    # tabulated sample count, both columns of the frame built from table().
    "detection",
    "n",
    # Acquisition-time QC figure: columns of the per-bin table, plus the
    # midpoint assigned onto it immediately before the plot call.
    "n_events",
    "t_mid",
    "flagged",
    # Clinical association figures. All seven are assigned onto the frame in the
    # lines directly above each plot call: `.key` and `.var` are the two axes of
    # the heatmap, `.eff` the signed effect it fills by, `.lab` and `.mark` the
    # tile text and its significance asterisk, and `.x`/`.y` the plotted pair in
    # the detail figure. `batch` is a column of the frame built in
    # fig_populations_by_batch().
    ".key",
    ".var",
    ".eff",
    ".lab",
    ".mark",
    ".x",
    ".y",
    "batch",
    # Clinical forest, correlogram, landscape and trajectory, and the
    # between-group volcano. Same rule as above: every one is a column assigned
    # onto the frame in the lines immediately above its plot call. `.lo`/`.hi`
    # are the bootstrap interval, `.sig` the three-state significance label,
    # `.a`/`.b`/`.r`/`.absr` the correlogram's two axes and its coefficient,
    # `.samp`/`.pop`/`.z`/`.val` the landscape's columns, rows, z-score and
    # strip value, `.t`/`.pid`/`.out` the trajectory's timepoint, patient and
    # outcome. `estimate`, `comparison_group`, `n_reference` and `n_comparison`
    # are columns of the stats tables the figures are handed.
    ".a",
    ".absr",
    ".b",
    ".hi",
    ".lo",
    ".n",
    ".out",
    ".pid",
    ".pop",
    ".r",
    ".fly",
    ".hj",
    ".samp",
    ".sig",
    ".t",
    ".ty",
    ".val",
    ".z",
    "comparison_group",
    "estimate",
    "n_comparison",
    "n_reference",
    # Per-timepoint figures and the total-count QC. Same rule again: each is a
    # column of the frame the figure is handed or assigns just above its plot
    # call. `timepoint` and `patient_id` carry the repeated-measures design
    # through the trajectory, subset-balance and marker-by-visit figures;
    # `ratio` is the subset share those figures plot; `total_cells` is the
    # measured yield drawn by fig_total_counts_qc().
    "patient_id",
    "ratio",
    "timepoint",
    "total_cells",
    # MFI heatmap and dot plot, and the composition legend (R/figures-mfi.R):
    # `scaled`, `txt` and `ink` are the per-marker colour, tile text and its
    # ink, `pct_positive_median` a column of the MFI summary, `line1`/`ph` the
    # two text lines of a legend row, `v` the percent positive in the marker
    # grid.
    "ink",
    "line1",
    "pct_positive_median",
    "ph",
    "scaled",
    "txt",
    "v"
))
