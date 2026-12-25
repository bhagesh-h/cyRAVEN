#' Fill an option list from the command-line defaults
#'
#' `run_cyraven()` accepts a list with only some of the options. The missing
#' ones are filled from `build_option_list()`, so a call from R and a call from
#' the command line use the same defaults.
#'
#' @param opt Named list, possibly partial.
#' @return `opt` with every unset option filled from its command-line default.
#' @keywords internal
fill_option_defaults <- function(opt) {
    ol <- build_option_list()
    dest <- vapply(ol, function(o) o@dest, character(1))
    defs <- lapply(ol, function(o) o@default)
    names(defs) <- dest
    defs <- defs[nzchar(dest) & !vapply(defs, is.null, logical(1))]
    # modifyList drops NULL entries on the right-hand side, which is what we
    # want: explicitly passing NULL should mean "unset", not "override the
    # default".
    utils::modifyList(defs, opt %||% list())
}

#' Number of threads to use
#' @param threads the option `threads`; `0` or `NULL` means all cores but one.
#' @return An integer of at least 1.
#' @keywords internal
n_cores <- function(threads) {
    n <- suppressWarnings(as.integer(threads %||% 0L))
    if (!is.na(n) && n >= 1L) {
        return(n)
    }
    all <- parallel::detectCores()
    if (is.na(all)) 1L else max(1L, all - 1L)
}

#' Run the complete analysis
#'
#' Reads the FCS files, gates them, counts the populations, calculates the UMAP,
#' compares the groups and writes tables, figures and `report.html` to a results
#' folder. If a run stops with an error, the report is still written. It then
#' shows the error and the results produced up to that point.
#'
#' The options are those of the command line, with underscores instead of
#' dashes: `--group-column` is `group_column`. The article "Inputs and options"
#' (`vignette("options", package = "cyRAVEN")`) describes all of them. The most
#' used are:
#'
#' * `samples`: the sample sheet, a CSV file or a data frame with one row per
#'   file and the column `file`; see [samplesheet_columns()]
#' * `config`: the populations, a YAML file or a list such as
#'   `list(populations = list("T cells" = list(CD3 = "above")))`
#' * `outdir`: the results folder. Default: a new folder in [tempdir()]
#' * `group_column`, `reference_group`: the groups to compare
#' * `batch_column`: the column with the measurement batches
#' * `threads`: number of threads, 2 by default; `0` uses all cores but one
#' * `check`: `TRUE` reads the inputs, reports problems and stops
#'
#' An option that takes several values accepts a vector.
#'
#' @param x the data: a folder with FCS files, a vector of file names, or a
#'   [flowCore::flowSet]. A named list of options is accepted too.
#'
#'   The values of a `flowSet` must be untransformed
#'   (`read.flowSet(..., transformation = FALSE, truncate_max_range = FALSE)`)
#'   and not yet compensated if the files contain a spillover matrix, because
#'   cyRAVEN does both. Its phenotype data are used as the sample sheet unless
#'   `samples` is given.
#' @param ... options by name.
#' @return Invisibly, a [SummarizedExperiment::SummarizedExperiment] with the
#'   cell counts and percentages per population and sample, as [read_results()]
#'   returns it. The other results are files in `metadata(result)$outdir`.
#'   `NULL` when the run only checked the input, wrote a template, or scored no
#'   populations (`explore_only`).
#' @seealso [read_results()], [as_sce()], [simulate_cohort()]
#' @examples
#' set.seed(1)
#' paths <- simulate_cohort(tempfile("cohort"), n_donors = 4, n_cells = 500)
#'
#' # read the inputs and report problems, without an analysis
#' run_cyraven(
#'     paths$fcs,
#'     samples = paths$samples,
#'     config = paths$config,
#'     check = TRUE
#' )
#'
#' # the analysis; without the resampling of the cuts, to save time
#' res <- run_cyraven(
#'     paths$fcs,
#'     samples = paths$samples,
#'     config = paths$config,
#'     group_column = "cohort",
#'     reference_group = "control",
#'     no_uncertainty = TRUE,
#'     threads = 1
#' )
#' res
#' SummarizedExperiment::assay(res, "counts")
#' @export
run_cyraven <- function(x = NULL, ...) {
    opt <- prepare_run_input(x, list(...))
    log_reset()
    # The report is written here and not in on.exit(), because an exit handler
    # does not know the condition that ended the call. The error is raised again
    # afterwards.
    done <- tryCatch(run_cyraven_impl(opt), error = function(e) {
        od <- tryCatch(fill_option_defaults(opt)$outdir, error = function(...) {
            NULL
        })
        if (
            !is.null(od) &&
                dir.exists(od) &&
                !isTRUE(fill_option_defaults(opt)[["check_only", exact = TRUE]])
        ) {
            try(write_run_report(od, opt = opt, failure = e), silent = TRUE)
        }
        stop(e)
    })
    if (!isTRUE(done) || isTRUE(opt$explore_only)) {
        return(invisible(NULL))
    }
    # The files are complete at this point, so a problem here is only a warning.
    invisible(tryCatch(
        read_results(opt$outdir, samples = opt$samples),
        error = function(e) {
            warning(
                "the run is complete, but its tables could not be ",
                "read into R: ",
                conditionMessage(e),
                call. = FALSE
            )
            NULL
        }
    ))
}

#' The pipeline itself
#'
#' The phases of the analysis in their order. Each phase is a function below
#' that calls its steps; the steps are in the files `run-*.R`.
#'
#' @param opt Parsed options.
#' @return invisibly, `TRUE` after a run and `NULL` when a mode that only
#'   writes a template or checks the input was asked for.
#' @keywords internal
run_cyraven_impl <- function(opt) {
    opt <- fill_option_defaults(opt)
    local_draws(opt$seed) # the caller's own stream comes back at the end
    if (write_starter_files(opt)) {
        return(invisible(NULL))
    }
    fcs <- resolve_input_files(opt)
    if (describe_files(opt, fcs)) {
        return(invisible(NULL))
    }

    run <- new_run(opt, fcs)
    # --check reads headers and stops: it writes nothing, so it needs no output
    # directory and leaves no manifest claiming a run that never happened.
    check_only <- isTRUE(opt[["check_only", exact = TRUE]])
    if (!check_only) {
        dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
        # From here every file built with out_file() lands in its step folder,
        # <outdir>/<NN_step>/<format>/ (R/output-layout.R), as it is written.
        local_output_root(opt$outdir)
    }
    log_step("INPUT: ", length(fcs), " FCS file(s) -> ", opt$outdir)
    if (!check_only) {
        start_manifest(run)
        # on.exit fires on error and on interrupt too, so a run that crashed is
        # recorded as "failed" and not as still running.
        on.exit(finish_manifest(run), add = TRUE)
        run$previous_outputs <- read_run_outputs(opt$outdir)
        on.exit(finish_output_folder(run), add = TRUE)
    }
    old_labels <- options(
        cyraven.ambiguous_label = isTRUE(opt$ambiguous_label),
        cyraven.overlap_label = opt$overlap_label %||% default_overlap_rule()
    )
    on.exit(options(old_labels), add = TRUE)

    run$cfg <- if (!is.null(opt$config)) yaml::read_yaml(opt$config) else list()
    check_run_options(opt)
    if (is_mass_run(opt)) {
        run$opt <- mass_run_options(opt)
        old_scale <- options(count_scale_option(run$opt[[
            "cofactor",
            exact = TRUE
        ]]))
        on.exit(options(old_scale), add = TRUE)
    }
    read_settings(run)
    if (check_only) {
        # A run over a large cohort costs many minutes, and the errors this
        # catches (a filename the sheet does not cover, a marker name the
        # specification does not match, a subject whose rows disagree) are all
        # knowable from the headers alone. Reading only headers makes the check
        # cost seconds.
        log_step("CHECK - validating inputs, no analysis")
        run_step(run, report_input_check)
        return(invisible(NULL))
    }

    read_samples(run)
    check_signal(run)
    if (isTRUE(run$opt$explore_only)) {
        # Clusters without a specification, a gate hierarchy or declared
        # populations. Only the transform is needed, and
        # explore_without_config() derives it, so this path cannot fail for a
        # reason that belongs to the declared analysis.
        run_step(run, explore_without_config)
        run$finished <- TRUE
        return(invisible(TRUE))
    }

    gate_samples(run)
    choose_controls(run)
    draw_first_diagnostics(run)
    score_samples(run)
    revise_cuts(run)
    report_populations(run)
    if (!is.null(run$opt$write_config)) {
        # Writing the config is where this run ends by design, so it is
        # complete.
        run_step(run, write_derived_config)
        run$finished <- TRUE
        return(invisible(NULL))
    }
    measure_uncertainty(run)
    embed_cells(run)
    write_cut_tables(run)
    report_spillover(run)
    write_population_tables(run)
    export_results(run)
    compare_study_groups(run)
    extend_analysis(run)
    compare_other_sources(run)
    check_batches(run)
    explain_and_explore(run)
    finish_run(run)
}

# ---- modes without an analysis ----------------------------------------------

# The modes that need no input: a demo cohort and a config template. They are
# handled before the FCS files are looked for, because a new user who asks for
# them has none yet. TRUE when one of them was asked for.
write_starter_files <- function(opt) {
    if (!is.null(opt[["demo", exact = TRUE]])) {
        write_demo_cohort(opt$demo)
        return(TRUE)
    }
    if (!is.null(opt[["write_template", exact = TRUE]])) {
        write_config_template(opt$write_template)
        return(TRUE)
    }
    FALSE
}

# The modes that write one file or a list about the FCS files and analyse
# nothing. They come before the output directory is made, because none of them
# needs one, and --list-channels before the config is read, because it answers
# what to write in the config. TRUE when one of them was asked for.
describe_files <- function(opt, fcs) {
    if (!is.null(opt$write_sample_map)) {
        write_sample_map_template(fcs, opt$write_sample_map)
        return(TRUE)
    }
    if (!is.null(opt[["write_samples", exact = TRUE]])) {
        write_samplesheet_template(fcs, opt$write_samples)
        return(TRUE)
    }
    if (isTRUE(opt$list_channels)) {
        names_in <- function(v) {
            if (!is.null(v) && nzchar(v)) {
                trimws(strsplit(v, ",")[[1]])
            } else {
                NULL
            }
        }
        list_channels(
            fcs,
            ignore = names_in(opt[["ignore_channels", exact = TRUE]]),
            optional = names_in(opt[["panel_optional_markers", exact = TRUE]]),
            platform = opt$platform,
            keep = names_in(opt$viability_marker)
        )
        return(TRUE)
    }
    FALSE
}

# ---- the record of the run --------------------------------------------------

# Written before the long steps, so that a run that is stopped leaves a record
# of its options, files and package versions, with `status: running`.
start_manifest <- function(run) {
    run$manifest <- out_file(run$opt$outdir, "run_manifest.txt")
    try(
        write_run_manifest(
            run$manifest,
            opt = run$opt,
            files = run$fcs,
            status = "running",
            started = run$started
        ),
        silent = TRUE
    )
}

# Writes the manifest again when the run ends, however it ends.
finish_manifest <- function(run) {
    try(
        write_run_manifest(
            run$manifest,
            opt = run$opt,
            files = run$fcs,
            extra = manifest_extra(run$cofactors, run$cfg_ovr),
            status = if (run$finished) "completed" else "failed",
            started = run$started
        ),
        silent = TRUE
    )
}

# The cofactors and the manual cuts, for the manifest. Manual corrections belong
# in the record of the run and not only in the table they changed: whether a run
# was touched by hand should not need a search through a CSV.
manifest_extra <- function(cofactors, cfg_ovr) {
    extra <- list()
    extra$cofactors <- unlist(cofactors)
    if (length(cfg_ovr)) {
        extra$manual_threshold_overrides <- unlist(
            lapply(names(cfg_ovr), function(s) {
                vapply(
                    names(cfg_ovr[[s]]),
                    function(m) {
                        e <- cfg_ovr[[s]][[m]]
                        if (!is.list(e)) {
                            e <- list(threshold = e)
                        }
                        paste0(
                            s,
                            " / ",
                            m,
                            " = ",
                            e$threshold,
                            "  by=",
                            e$set_by %||% "unattributed",
                            "  reason=",
                            e$reason %||% "none given"
                        )
                    },
                    character(1)
                )
            }),
            use.names = FALSE
        )
    }
    if (length(extra)) extra else NULL
}

# Puts the files into the NN_step/format/ layout (R/output-layout.R) however the
# run ended, so that the partial results of a failed run are laid out like those
# of a full run. Then removes the files that the previous run in this folder
# wrote and a completed run did not write again; see tidy_run_outputs().
finish_output_folder <- function(run) {
    try(move_stray_files(run$opt$outdir, run$started), silent = TRUE)
    gone <- try(
        tidy_run_outputs(
            run$opt$outdir,
            run$started,
            run$previous_outputs,
            completed = run$finished
        ),
        silent = TRUE
    )
    if (!inherits(gone, "try-error") && length(gone)) {
        log_msg(
            "Removed ",
            length(gone),
            " file(s) left in ",
            run$opt$outdir,
            " by the previous run that this run did not write again: ",
            first_ten(gone)
        )
    }
}

# Files are written into <outdir>/<NN_step>/<format>/ as they are made
# (out_file()). Any that was written by its flat name is moved, and named in the
# log.
move_stray_files <- function(outdir, started) {
    moved <- organise_outputs(outdir, since = started - 1)
    if (length(moved)) {
        log_msg(
            "NOTE layout: moved ",
            length(moved),
            " file(s) written outside their step folder: ",
            first_ten(moved)
        )
    }
}

first_ten <- function(x) {
    paste0(
        paste(utils::head(x, 10), collapse = ", "),
        if (length(x) > 10) ", ..."
    )
}

# ---- settings and files -----------------------------------------------------

# The options of a mass cytometry run. One published scale for the technique, so
# no cofactor is estimated.
mass_run_options <- function(opt) {
    check_mass_options(opt)
    if (is.null(opt[["cofactor", exact = TRUE]])) {
        opt[["cofactor"]] <- MASS_COFACTOR
    }
    # Both reports describe photon noise and emission overlap.
    opt$no_spreading <- TRUE
    log_msg(
        "platform: mass cytometry. arcsinh cofactor ",
        opt[["cofactor", exact = TRUE]],
        "; cells and singlets from the DNA intercalator, event length and ",
        "Gaussian parameters; spreading and compensation checks off"
    )
    opt
}

# The config, the sample sheet and the controls it names.
read_settings <- function(run) {
    parse_filter_steps(run$opt[["export_filtered_fcs", exact = TRUE]])
    if (
        isTRUE(run$opt$drop_unstable_events) &&
            isTRUE(run$opt$no_acquisition_qc) &&
            !isTRUE(run$opt$peacoqc)
    ) {
        stop(
            "--drop-unstable-events removes the intervals acquisition QC ",
            "flags and cannot be combined with --no-acquisition-qc",
            call. = FALSE
        )
    }
    keep(run, run_step(run, read_config_settings))
    keep(run, run_step(run, read_run_sheet))
    run$smap <- if (!is.null(run$sheet)) {
        run$sheet$smap
    } else if (!is.null(run$opt$sample_map)) {
        load_sample_map(run$opt$sample_map, run$fcs)
    } else {
        NULL
    }
    keep(run, run_step(run, read_control_map))
}

# STEP 1: reads the files and resolves the markers.
#
# The subset layer is not added to the declared specification. It would change
# the frequency tables, the legends and the number of panels, and a subset
# defined by CD69 is always CD69-positive. Subsets are used in explore mode to
# name clusters; see annotate_clusters_with_subsets() in R/subsets.R.
read_samples <- function(run) {
    log_step("STEP 1 - reading files and resolving markers")
    ignored <- run$opt$ignore_channels
    run$ignore_ch <- if (!is.null(ignored) && nzchar(ignored)) {
        trimws(strsplit(ignored, ",")[[1]])
    } else {
        NULL
    }
    if (length(run$ignore_ch)) {
        log_msg(
            "ignoring channel(s) before panel fingerprinting: ",
            paste(run$ignore_ch, collapse = ", ")
        )
    }
    keep(run, run_step(run, spillover_to_apply))
    named_markers <- unique(c(
        spec_marker_names(run$spec),
        unlist(lapply(run$blocks, `[[`, "markers"), use.names = FALSE)
    ))
    run$read_one <- run_step(run, file_reader, named_markers = named_markers)
    run$reads <- run_step(run, read_all_files)
    run$reads <- run_step(run, unique_sample_ids, release = "reads")
    run_step(run, write_read_qc)
    keep(run, run_step(run, find_panels))
    run$reads <- run_step(run, calibrate_to_beads, release = "reads")
    run_step(run, write_detector_settings)
    keep(run, run_step(run, find_bead_controls))
}

# The signal over time in each file, and the removal of unstable events.
check_signal <- function(run) {
    keep(run, run_step(run, check_acquisition, release = "reads"))
    keep(run, run_step(run, clean_with_peacoqc, release = "reads"))
}

# ---- gates and populations --------------------------------------------------

# STEP 2: the transform of each panel and the gates of each sample.
gate_samples <- function(run) {
    log_step("STEP 2 - deriving transform and gates")
    keep(
        run,
        list(
            cofactors = list(),
            transforms = list(),
            gates = list(),
            verdicts = list(),
            recon = list()
        )
    )
    for (p in run$fpr$panels) {
        keep(run, run_step(run, fit_panel_transform, p = p, sids = p$samples))
        for (s in p$samples) {
            keep(run, run_step(run, gate_sample, p = p, s = s))
        }
    }
    run$core <- run_step(run, add_debris_test)
}

# The unstained reference of each panel, for markers with one mode.
choose_controls <- function(run) {
    run$ctrl_by_panel <- list()
    run_step(run, report_failed_samples)
    keep(run, run_step(run, choose_references))
    keep(run, run_step(run, mark_anchors))
    run$ctrl_by_panel <- run_step(run, reference_per_panel)
    run$gadj <- run_step(run, report_gate_changes)
}

# STEP 3: the figures to look at before any number.
draw_first_diagnostics <- function(run) {
    log_step("STEP 3 - initial QC diagnostics")
    keep(run, run_step(run, draw_gate_diagnostics))
    run_step(run, report_mass_cleanup)
}

# STEP 4: the cuts and populations of each sample.
score_samples <- function(run) {
    log_step("STEP 4 - scoring populations")
    keep(
        run,
        list(
            pops = list(),
            thr_rows = list(),
            qc_recon = list(),
            scoped_rows = list(),
            margin_comp = list(),
            pair_rows = list(),
            contour_rows = list()
        )
    )
    run$rules <- run_step(run, scoring_rules)
    run$bmap <- background_map(run$smap, names(run$gates))
    for (s in names(run$gates)) {
        keep(run, run_step(run, score_sample, s = s))
        release_raw_values(run, s)
    }
    run_step(run, report_margin_events)
    run_step(run, stop_without_populations)
}

# What the scoring of a sample needs and what is the same for all samples.
scoring_rules <- function(
    opt,
    spec,
    cfg_thr,
    cfg_ovr,
    blocks,
    fpr,
    transforms,
    ctrl_by_panel,
    fmo_map,
    fmo_group
) {
    pairs <- attr(spec, "pairs") %||% list()
    contours <- attr(spec, "contours") %||% list()
    lowest_mk <- lowest_valley_markers(spec)
    if (length(lowest_mk)) {
        log_msg(
            "  cuts on all cells of markers that define a population as ",
            "positive (",
            paste(lowest_mk, collapse = ", "),
            ") choose between the valley next to the negative mode and the ",
            "deepest one by the cells the configuration excludes"
        )
    }
    named <- function(x) stats::setNames(names(x), names(x))
    list(
        opt = opt,
        spec = spec,
        cfg_thr = cfg_thr,
        pairs = pairs,
        pair_scopes = lapply(named(pairs), pair_scope, spec = spec),
        contours = contours,
        contour_scopes = lapply(named(contours), contour_scope, spec = spec),
        lowest_mk = lowest_mk,
        blocks = blocks,
        fpr = fpr,
        transforms = transforms,
        ctrl_by_panel = ctrl_by_panel,
        cfg_ovr = cfg_ovr,
        fmo_map = fmo_map,
        fmo_group = fmo_group
    )
}

# Releases the raw expression matrix of a scored sample. Until here every sample
# holds two matrices, the raw `exprs` and the transformed `tmat`, together about
# 60-70 MB for 300,000 events. Only `tmat` is used later. This is done after
# each sample, so that the matrices do not add up over the samples.
#
# Three exceptions:
# * an unstained control is read by later samples of the panel as the
#   reference for markers with one mode (see resolve_threshold());
# * so is every FMO named in `fmo_for`;
# * --keep-exprs keeps the matrices for session_state.RData.
release_raw_values <- function(run, s) {
    run$reads[[s]]$margin_removed <- NULL
    if (
        !isTRUE(run$opt$keep_exprs) &&
            !identical(s, run$ctrl_s) &&
            !(s %in% (run$fmo_map$sample_id %||% character(0)))
    ) {
        run$reads[[s]]$exprs <- NULL
    }
}

# Cuts that other samples or a background well set.
revise_cuts <- function(run) {
    # A cut the sample's own density could not support is replaced by what the
    # other samples' cuts say, and the sample is scored again. See
    # peer_cut_replacements() in gate-autofix.R. --auto-fix-gates implies it.
    if (
        (isTRUE(run$opt$peer_cuts) || isTRUE(run$opt$auto_fix_gates)) &&
            length(run$thr_rows)
    ) {
        keep(run, run_step(run, use_peer_cuts))
    }
    # Unstimulated background wells (R/background.R). Each functional-block
    # marker cut within a parent is set, in the wells that name a background and
    # in the background well itself, at the 99.9th percentile of the same parent
    # in the background well. The background well is scored first, as it stands;
    # then every well of its set is scored again with those cuts.
    if (length(run$bmap)) keep(run, run_step(run, use_background_cuts))
}

# What the scored populations say about the config and the staining.
report_populations <- function(run) {
    run$thr_rows <- run_step(run, report_lineage_staining)
    run_step(run, report_lineage_conflicts)
    run_step(run, report_purity)
    run_step(run, report_unlabelled)
    run$overlaps <- run_step(run, report_overlaps)
    run$reads <- run_step(run, finish_scoring, release = "reads")
}

# STEP 4b and 5: the uncertainty of the cuts, and the subjects.
measure_uncertainty <- function(run) {
    run_step(run, report_unstable_impact)
    # From here on the pipeline forks workers, and a forked R worker copies the
    # parent's heap once its garbage collector runs (see memory_safe_cores()). A
    # container memory limit then kills the whole run, which no tryCatch can
    # catch. The counts and percentages are final here, so they are written now
    # under a .partial name, and replaced by the full tables at STEP 7, which
    # also deletes the partial files. A partial file left in an output folder
    # means the run stopped after STEP 4; the manifest says how. The table is
    # built by core_frequencies() in both places.
    run_step(run, write_partial_tables)
    run$unc <- run_step(run, estimate_uncertainty)
    run$patients <- run_step(run, load_patients)
}

# STEP 6: the UMAP of each panel.
embed_cells <- function(run) {
    log_step("STEP 6 - embedding")
    keep(
        run,
        list(
            embeddings = list(),
            all_cells = list(),
            split_panels = list(),
            anchor_qc = list()
        )
    )
    for (p in run$fpr$panels) {
        keep(run, run_step(run, embed_panel, p = p))
    }
}

# ---- tables -----------------------------------------------------------------

# STEP 7: the staining check and every cut.
write_cut_tables <- function(run) {
    log_step("STEP 7 - writing tables")
    keep(run, run_step(run, write_staining_table))
    run$thr_all <- run_step(run, write_threshold_table)
    run$parent_cuts <- run_step(run, write_parent_cut_tables)
}

# Spillover, spreading and what the controls say about the cuts.
report_spillover <- function(run) {
    run_step(run, report_spreading_matrix)
    run_step(run, report_mass_spillover)
    run$predicted_spread <- run_step(run, report_expected_spreading)
    run$spread_receivers <- run_step(run, report_spreading)
    run_step(run, report_residual_spillover)
    run_step(run, report_unmixing)
    run_step(run, report_autofluorescence)
    run_step(run, report_refused_controls)
    run_step(run, report_fmo_agreement)
}

# Frequencies, marker intensities, functional markers and ratios.
#
# Two reasons to exclude a sample are recorded separately, because mixing them
# gives a false statement in every figure caption:
#   is_control = TRUE: an unstained control tube. Its CD45+ parent is a
#     quantile-fallback slice, so every percentage is a fraction of an arbitrary
#     top-N% cut.
#   qc_status = "failed": a biological sample whose staining or CD45 gate did
#     not work. Also not comparable, but it is a patient, not a control, and a
#     caption that reports it as a control misstates the cohort.
# Rows are retained either way (useful for spotting reagent carry-over and for
# auditing exclusions) but neither may be compared against stained samples,
# which is why the figures plot only `qc_status == "pass"`.
write_population_tables <- function(run) {
    run$freq <- run_step(run, core_frequencies)
    run$freq <- run_step(run, add_concentration)
    run$freq <- run_step(run, add_uncertainty)
    run$freq <- run_step(run, add_concentration_uncertainty)
    keep(run, run_step(run, add_total_counts))
    run$freq <- run_step(run, add_cut_notes)
    run$unav <- run_step(run, write_frequencies)
    run$within_cut <- run_step(run, positivity_cuts)
    keep(run, run_step(run, write_marker_mfi))
    run$fx <- run_step(run, write_functional_markers)
    run$rt <- run_step(run, write_ratios)
}

# Gates and cells for other programs.
export_results <- function(run) {
    keep(run, run_step(run, groups_of_samples))
    # One Gating-ML document per sample, since every sample has its own cuts.
    # See R/export-declared.R.
    if (isTRUE(run$opt$export_gates) && length(run$pops)) {
        run_step(run, export_declared_gates)
    }
    run_step(run, write_filtered_files)
    run_step(run, export_cells)
}

# ---- comparisons ------------------------------------------------------------

# The study groups and visits.
compare_study_groups <- function(run) {
    keep(run, run_step(run, study_design))
    run$gstats <- run_step(run, compare_groups)
    run_step(run, draw_timepoint_figures)
    run_step(run, draw_total_counts)
    run_step(run, report_absolute_counts)
}

# STEP 7c: further analyses. They run after every basic table and figure is
# written, each in ext_ok(), so an error here does not lose the results.
extend_analysis <- function(run) {
    log_step("STEP 7c - extension analyses")
    run$cells_all <- if (length(run$all_cells)) {
        as.data.frame(data.table::rbindlist(
            run$all_cells,
            use.names = TRUE,
            fill = TRUE
        ))
    }
    run_step(run, draw_uncertainty)
    run_step(run, test_marker_state)
    run_step(run, draw_heatmaps)
    run_step(run, summarise_marker_intensity)
    run_step(run, test_composition)
    run_step(run, test_with_edger)
    run_step(run, report_confounding)
    run_step(run, test_with_covariates)
    keep(run, run_step(run, test_clinical))
}

# Batches, manual gates and repeated samples.
compare_other_sources <- function(run) {
    run$by_batch <- run_step(run, draw_batches)
    run_step(run, compare_manual_cells)
    run_step(run, compare_manual_frequencies)
    run_step(run, draw_sample_similarity)
    run_step(run, compare_paired)
}

# Drift over time and the mixing of the batches.
check_batches <- function(run) {
    run_step(run, report_threshold_drift)
    keep(run, run_step(run, describe_acquisition_days))
    run_step(run, report_calendar_drift)
    run_step(run, test_shared_days)
    run_step(run, test_mixed_model)
    run_step(run, diagnose_batches)
}

# Clusters, labels of other tools, the baseline and the reports on methods.
explain_and_explore <- function(run) {
    run_step(run, cluster_cells)
    run_step(run, explain_labels)
    run$drift_failed <- run_step(run, compare_with_baseline)
    run_step(run, write_run_baseline)
    run_step(run, write_miflowcyt_report)
    run_step(run, write_method_tables)
    run_step(run, explore_cells)
    run_step(run, draw_figures_by_timepoint)
}

# The report, the session state and the verdict of --fail-on-drift.
finish_run <- function(run) {
    opt <- run$opt
    ext_ok("output folder layout", move_stray_files(opt$outdir, run$started))
    # Written last so it can index everything the run produced, and written by
    # default because a directory listing does not give the reading order.
    if (!isTRUE(opt$no_report)) {
        ext_ok(
            "run report",
            write_run_report(opt$outdir, opt = opt, verdicts = run$verdicts)
        )
    }
    run_step(run, save_run_state)
    log_step("DONE - outputs in ", normalizePath(opt$outdir))
    log_msg(
        "INSPECT 02_gating/png/recon_diagnostics.png AND ",
        "02_gating/png/gating_qc.png BEFORE using any numbers."
    )
    # Set here, at the last statement, so the manifest can only say "completed"
    # if everything above ran.
    run$finished <- TRUE
    # --fail-on-drift raises after the run is marked completed, because it is
    # not a run failure: every output was produced and is on disk. It says
    # whether this cohort is comparable to the baseline, as an error only so
    # that a scheduled job can act on it.
    if (isTRUE(opt$fail_on_drift) && isTRUE(run$drift_failed)) {
        stop(
            "specification conformance failed against ",
            opt$baseline,
            ": see specification_conformance.csv. Every output was written; ",
            "this is --fail-on-drift reporting the verdict as an exit code.",
            call. = FALSE
        )
    }
    invisible(TRUE)
}
