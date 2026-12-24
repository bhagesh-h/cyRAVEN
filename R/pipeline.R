#' Fill an option list from the command-line defaults
#'
#' WHY THIS EXISTS. `run_cyraven()` is documented -- in the README, in the
#' vignette, in its own examples -- as taking a PARTIAL list: name the two or
#' three options that matter and let the rest default. That only worked when the
#' list arrived from `optparse`, which supplies every default itself. Called
#' directly with a short list, every unnamed option was NULL, and the failures
#' that produced were silent and remote from their cause: `singlet_mad_k`
#' missing made the singlet band `median +/- NULL * mad`, which selects no
#' events, so every marker threshold resolved over an empty vector to NA, and
#' the run reported that every population's markers were "not in panel" --
#' naming the panel for a fault in the caller's option list.
#'
#' Taking the defaults from `build_option_list()` rather than restating them
#' means there is one place a default is written down, and the programmatic and
#' command-line paths cannot drift apart.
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
  # modifyList drops NULL entries on the right-hand side, which is what we want:
  # explicitly passing NULL should mean "unset", not "override the default".
  utils::modifyList(defs, opt %||% list())
}

#' Run the complete analysis
#'
#' Reads the FCS files, gates them, counts the populations, calculates the UMAP,
#' compares the groups and writes tables, figures and `report.html` to
#' `opt$outdir`. If a run stops with an error, the report is still written. It then
#' shows the error and the results produced up to that point.
#'
#' @param opt Named list of options; anything omitted takes its command-line
#'   default. See build_option_list() for the full set.
#' @return invisibly, `TRUE` after a run and `NULL` when a mode that only
#'   writes a template or checks the input was asked for. The results are the
#'   files in `opt$outdir`.
#' @keywords internal
#' @examples
#' set.seed(1)
#' paths <- simulate_cohort(tempfile("cohort"), n_donors = 4, n_cells = 500)
#' # `check_only` reads the inputs and reports what the run would do; leave it out
#' # to run the analysis
#' if (requireNamespace("optparse", quietly = TRUE)) {
#'   run_cyraven(list(dir = paths$fcs, samples = paths$samples, config = paths$config,
#'                    outdir = tempfile("results"), check_only = TRUE))
#' }
#' @export
run_cyraven <- function(opt) {
  log_reset()
  # WHY THE REPORT IS WRITTEN HERE AND NOT IN on.exit(): an exit handler cannot
  # see the condition that ended the call, only that it ended, and "something
  # failed" is not a diagnosis. Catching it here gives the report the message,
  # the call and the stage; re-raising immediately afterwards leaves the caller's
  # view of the failure untouched.
  tryCatch(run_cyraven_impl(opt), error = function(e) {
    od <- tryCatch(fill_option_defaults(opt)$outdir, error = function(...) NULL)
    if (!is.null(od) && dir.exists(od) &&
        !isTRUE(fill_option_defaults(opt)[["check_only", exact = TRUE]]))
      try(write_run_report(od, opt = opt, failure = e), silent = TRUE)
    stop(e)
  })
}

#' The pipeline itself
#' @param opt Parsed options.
#' @return invisibly, `TRUE` after a run and `NULL` when a mode that only
#'   writes a template or checks the input was asked for.
#' @keywords internal
run_cyraven_impl <- function(opt) {
  opt <- fill_option_defaults(opt)
  local_draws(opt$seed)      # the caller's own stream comes back at the end

  # ---- modes that need no input at all --------------------------------------
  # Handled before the FCS directory is resolved, because neither has one: they
  # are how a new user gets something to run on and something to edit, so
  # requiring --dir would ask for the very thing they do not have yet.
  if (!is.null(opt[["demo", exact = TRUE]])) {
    write_demo_cohort(opt$demo); return(invisible(NULL))
  }
  if (!is.null(opt[["write_template", exact = TRUE]])) {
    write_config_template(opt$write_template); return(invisible(NULL))
  }

  fcs <- resolve_input_files(opt)

  # ---- modes that write one file and analyse nothing ------------------------
  # These return before the output directory is touched, because none of them
  # needs one. Registering the manifest first meant its exit handler fired on
  # the way out and tried to write into the default `results`, which is a
  # relative path that does not exist in a container whose working directory is
  # read-only -- so a successful `--write-samples` ended with a WARNING about a
  # file the user never asked for. --list-channels runs before the config is
  # parsed, deliberately: it answers "what do I write in the config", so
  # requiring one would be circular.
  if (!is.null(opt$write_sample_map)) {
    write_sample_map_template(fcs, opt$write_sample_map); return(invisible(NULL))
  }
  if (!is.null(opt[["write_samples", exact = TRUE]])) {
    write_samplesheet_template(fcs, opt$write_samples); return(invisible(NULL))
  }
  if (isTRUE(opt$list_channels)) {
    .sp <- function(v) if (!is.null(v) && nzchar(v)) trimws(strsplit(v, ",")[[1]]) else NULL
    list_channels(fcs, ignore = .sp(opt[["ignore_channels", exact = TRUE]]),
                  optional = .sp(opt[["panel_optional_markers", exact = TRUE]]),
                  platform = opt$platform, keep = .sp(opt$viability_marker))
    return(invisible(NULL))
  }

  # --check reads headers and stops: it writes nothing, so it needs no output
  # directory and leaves no manifest claiming a run that never happened.
  .check_only <- isTRUE(opt[["check_only", exact = TRUE]])
  if (!.check_only)
    dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
  # From here every file built with out_file() lands in its step folder,
  # <outdir>/<NN_step>/<format>/ (R/output-layout.R), as it is written.
  if (!.check_only) local_output_root(opt$outdir)
  log_step("INPUT: ", length(fcs), " FCS file(s) -> ", opt$outdir)

  # ---- run manifest, written NOW and rewritten at the end -------------------
  # Written before the expensive steps on purpose: a run that dies at STEP 6 is
  # exactly when you want to know what it was invoked with, which files it had,
  # and which package versions were loaded. A manifest still reading
  # status: running is itself the diagnosis.
  .run_started <- Sys.time()
  .manifest <- out_file(opt$outdir, "run_manifest.txt")
  if (!.check_only)
    try(write_run_manifest(.manifest, opt = opt, files = fcs,
                           status = "running", started = .run_started),
        silent = TRUE)
  # Rewrite on the way out however the run ends. on.exit fires on error and on
  # interrupt too, so a crashed run leaves "failed" rather than a stale
  # "running" that a later reader would mistake for a run still in progress.
  .finished_ok <- FALSE
  on.exit({
    if (!.check_only)
      try(write_run_manifest(
            .manifest, opt = opt, files = fcs,
            extra = {
              .x <- list()
              if (exists("cofactors", inherits = FALSE))
                .x$cofactors <- unlist(cofactors)
              # Manual threshold corrections belong in the provenance record, not
              # only in the table they altered. A reader asking "was this run
              # touched by hand" should not have to grep a CSV to find out.
              if (exists("cfg_ovr", inherits = FALSE) && length(cfg_ovr))
                .x$manual_threshold_overrides <- unlist(lapply(names(cfg_ovr),
                  function(s) vapply(names(cfg_ovr[[s]]), function(m) {
                    e <- cfg_ovr[[s]][[m]]
                    if (!is.list(e)) e <- list(threshold = e)
                    paste0(s, " / ", m, " = ", e$threshold,
                           "  by=", e$set_by %||% "unattributed",
                           "  reason=", e$reason %||% "none given")
                  }, character(1))), use.names = FALSE)
              if (length(.x)) .x else NULL
            },
            status = if (.finished_ok) "completed" else "failed",
            started = .run_started), silent = TRUE)
  }, add = TRUE)
  # Files the previous run in this folder wrote and this one does not write
  # again are removed at the end of a completed run; see tidy_run_outputs().
  .prev_outputs <- if (.check_only) character(0) else read_run_outputs(opt$outdir)
  on.exit({
    if (!.check_only) {
      # Into the NN_step/format/ layout (R/output-layout.R) before the list of
      # written files is made, however the run ended, so that a failed run's
      # partial results and its failure report are laid out like a full run's.
      .mv <- try(organise_outputs(opt$outdir, since = .run_started - 1), silent = TRUE)
      if (!inherits(.mv, "try-error") && length(.mv))
        log_msg("NOTE layout: moved ", length(.mv), " file(s) written outside their ",
                "step folder: ", paste(utils::head(.mv, 10), collapse = ", "),
                if (length(.mv) > 10) ", ..." else "")
      .rm <- try(tidy_run_outputs(opt$outdir, .run_started, .prev_outputs,
                                  completed = .finished_ok), silent = TRUE)
      if (!inherits(.rm, "try-error") && length(.rm))
        log_msg("Removed ", length(.rm), " file(s) left in ", opt$outdir, " by the ",
                "previous run that this run did not write again: ",
                paste(utils::head(.rm, 10), collapse = ", "),
                if (length(.rm) > 10) ", ..." else "")
    }
  }, add = TRUE)
  # Figure pages are drawn serially. Forked workers deadlocked once the main
  # process had drawn with cairo (fontconfig holds locks across the fork); see
  # figure_lapply(), which forks only when cyraven.figure_cores is set above 1.
  .amb_opt <- options(cyraven.ambiguous_label = isTRUE(opt$ambiguous_label),
                      cyraven.overlap_label = opt$overlap_label %||% default_overlap_rule())
  on.exit(options(.amb_opt), add = TRUE)

  cfg <- if (!is.null(opt$config)) yaml::read_yaml(opt$config) else list()
  # Asked-for methods that cannot run stop the run here, before any file is
  # read. --peacoqc changes every count, so continuing without it would report
  # uncleaned numbers from a run that asked for cleaned ones.
  if (isTRUE(opt$peacoqc) && !requireNamespace("PeacoQC", quietly = TRUE))
    stop("--peacoqc needs the Bioconductor package PeacoQC (installed in the ",
         "cyRAVEN image)", call. = FALSE)
  if (isTRUE(opt$edger) && !requireNamespace("edgeR", quietly = TRUE))
    stop("--edger needs the Bioconductor package edgeR (installed in the ",
         "cyRAVEN image)", call. = FALSE)
  # Options with a fixed set of values are checked here rather than read with a
  # fallback: --subsample Rare silently ran the uniform draw.
  for (.ch in list(list("subsample", c("uniform", "rare")),
                   list("p_adjust_display", c("raw", "BH")),
                   list("transform", c("arcsinh", "logicle", "none")),
                   list("platform", c("fluorescence", "mass")),
                   list("overlap_label", c("ambiguous", "conditions")),
                   list("filtered_values", c("stored", "compensated")))) {
    .v <- opt[[.ch[[1]], exact = TRUE]]
    if (!is.null(.v) && !.v %in% .ch[[2]])
      stop("--", gsub("_", "-", .ch[[1]]), " must be one of ",
           paste(.ch[[2]], collapse = ", "), "; got '", .v, "'", call. = FALSE)
  }
  if (isTRUE(opt$compute_spillover)) {
    if (is.null(opt[["single_stains", exact = TRUE]]))
      stop("--compute-spillover needs the single-stain controls: --single-stains <directory>",
           call. = FALSE)
    if (!is.null(opt[["spillover", exact = TRUE]]))
      stop("--compute-spillover and --spillover both say which matrix to use; give one",
           call. = FALSE)
    if (!requireNamespace("MASS", quietly = TRUE))
      stop("--compute-spillover needs the R package MASS (installed in the cyRAVEN image)",
           call. = FALSE)
  }
  if (is_mass_run(opt)) {
    check_mass_options(opt)
    # One published scale for the technique, so nothing is estimated here.
    if (is.null(opt[["cofactor", exact = TRUE]])) opt[["cofactor"]] <- MASS_COFACTOR
    .cs_opt <- options(count_scale_option(opt[["cofactor", exact = TRUE]]))
    on.exit(options(.cs_opt), add = TRUE)
    # Both reports describe photon noise and emission overlap.
    opt$no_spreading <- TRUE
    log_msg("platform: mass cytometry. arcsinh cofactor ", opt[["cofactor", exact = TRUE]],
            "; cells and singlets from the DNA intercalator, event length and ",
            "Gaussian parameters; spreading and compensation checks off")
  }
  parse_filter_steps(opt[["export_filtered_fcs", exact = TRUE]])
  if (isTRUE(opt$drop_unstable_events) && isTRUE(opt$no_acquisition_qc) &&
      !isTRUE(opt$peacoqc))
    stop("--drop-unstable-events removes the intervals acquisition QC flags and ",
         "cannot be combined with --no-acquisition-qc", call. = FALSE)
  # `parent:` keys resolved here, once: every consumer below sees each
  # population's complete conditions, and the cuts a child places within its
  # parent are derived per sample at scoring. See resolve_population_parents().
  spec   <- resolve_population_parents(cfg$populations %||% default_population_spec())
  # The built-in specification transcribes one laboratory's gating document,
  # and its myeloid entries are sets defined by marker, not the monocyte subsets
  # of the consensus nomenclature (Ziegler-Heitbrock et al. 2010): "CD16 pos"
  # holds NK cells and neutrophils as well as monocytes, and intermediate
  # monocytes are CD14-high, not CD14-intermediate. Said every time it is used,
  # because a run without --config gets it silently otherwise.
  if (is.null(cfg$populations))
    log_msg("NOTE no --config: scoring the built-in population specification, ",
            "a transcription of one lab's gating document. Its CD14/CD16 ",
            "populations are marker-defined sets, not the classical, ",
            "intermediate and non-classical monocytes; for those, and for a ",
            "consensus panel, pass --config ",
            "system.file('config', 'config_cohorts.yaml', package = 'cyRAVEN')")
  blocks <- cfg$functional_blocks %||% default_functional_blocks()
  # Unlike `blocks`, no built-in default: a ratio hardcoded to population
  # names from one study's panel would be silently wrong (or absent) on
  # another, so this is opt-in per config (see compute_population_ratios()).
  ratios <- cfg$ratios %||% list()
  cfg_thr <- cfg$thresholds       %||% list()
  # Per-sample, per-marker manual corrections. Distinct from cfg_thr, which
  # applies one number to every sample. See resolve_threshold() for why the two
  # are not the same claim. `.ovr_applied` accumulates the keys that actually
  # matched, so an entry naming a sample this cohort does not contain is
  # reported rather than silently ignored.
  cfg_ovr <- cfg$sample_overrides %||% list()
  .ovr_applied <- character(0)
  # Fluorescence-minus-one controls, declared through the sample map rather than
  # the config because which tube is a control is a property of the acquisition.
  # Both are absent on a run that declares none, and nothing below changes.
  .fmo_map <- NULL; .fmo_group <- NULL; .fmo_used <- list()
  .ctrl_refused <- list()
  # Every fig_*() call below defaults to `colors = fcs_colors()`, resolved as a
  # default ARGUMENT at call time -- setting the package's palette here is what
  # makes a --config `colors:` override reach every figure with no other change.
  # See default_colors() for the full key list.
  set_fcs_colors(cfg$colors)
  # Anchors the study colours (green = reference) for every discrete scale.
  set_reference_group(opt$reference_group)
  min_cd45 <- cfg$gating$staining_qc$min_cd45_pct_of_live %||% opt$min_cd45_pct
  # No published minimum exists, so the share is reported and judged only
  # against one the assay declares.
  min_live <- as.numeric(cfg$gating$staining_qc$min_live_pct_of_singlets %||%
                           opt[["min_live_pct", exact = TRUE]] %||% NA_real_)
  mad_k    <- cfg$gating$singlet_band$mad_k %||% opt$singlet_mad_k

  # ---- inputs: one sheet, or the three separate tables ----------------------
  # `.sheet` is non-NULL only on the unified route. Its three components are the
  # same structures the separate loaders return, so every consumer below reads
  # one of them without knowing which route supplied it.
  .sheet <- NULL
  if (!is.null(opt[["samples", exact = TRUE]])) {
    clash <- c("--sample-map"      = !is.null(opt$sample_map),
               "--patient-table"   = !is.null(opt$patient_table),
               "--absolute-counts" = !is.null(opt[["absolute_counts", exact = TRUE]]))
    if (any(clash))
      stop("--samples supersedes ", paste(names(clash)[clash], collapse = ", "),
           " and cannot be combined with ", if (sum(clash) > 1L) "them" else "it",
           ".\n  The sheet carries the same facts in one file; two sources of ",
           "truth for one fact is what this format removes.", call. = FALSE)
    log_step("STEP 0b - reading the sample sheet")
    .refd_sheet <- if (!is.null(opt$reference_date)) {
      rr <- as.Date(opt$reference_date, format = "%Y-%m-%d")
      if (is.na(rr)) stop("--reference-date must be YYYY-MM-DD, got: ",
                          opt$reference_date, call. = FALSE)
      rr
    } else Sys.Date()
    .sheet <- read_samplesheet(
      opt$samples, fcs,
      column_map = cfg$metadata$column_map %||% default_column_map(),
      value_map  = cfg$metadata$value_translations %||% default_value_map(),
      reference_date = .refd_sheet,
      count_unit = cfg$samples$count_unit %||% "cells/uL")
    # The YAML may name which study column plays which role, so that the pair of
    # files specifies a run without further flags. An explicit flag still wins:
    # a config is a study's standing choice, a flag is this run's.
    for (r in c("group_column", "batch_column", "tissue_column")) {
      v <- cfg$samples[[r]]
      if (!is.null(v) && is.null(opt[[r]])) {
        opt[[r]] <- v
        log_msg("  ", sub("_", "-", paste0("--", r)), " ", v, " (from the config)")
      }
    }
    # clinical_columns is a LIST in the YAML and a comma-separated string on the
    # command line, so it is collapsed to one form here rather than handled
    # twice downstream.
    if (is.null(opt[["clinical_columns", exact = TRUE]]) &&
        !is.null(cfg$samples[["clinical_columns"]])) {
      opt$clinical_columns <- paste(unlist(cfg$samples[["clinical_columns"]]),
                                    collapse = ",")
      log_msg("  --clinical-columns ", opt$clinical_columns, " (from the config)")
    }
  }

  smap <- if (!is.null(.sheet)) .sheet$smap
          else if (!is.null(opt$sample_map)) load_sample_map(opt$sample_map, fcs)
          else NULL
  if (!is.null(smap)) {
    .fmo_map <- parse_fmo_map(smap)
    if (!is.null(.fmo_map)) {
      .sid <- smap$sample_id %||% smap$well %||% smap$file
      .fmo_group <- if ("control_group" %in% names(smap))
        setNames(trimws(as.character(smap$control_group)), as.character(.sid)) else NULL
      log_msg("reference control(s) declared for ",
              length(unique(.fmo_map$marker)), " marker(s) across ",
              length(unique(.fmo_map$sample_id)), " file(s): ",
              paste(utils::head(sort(unique(.fmo_map$marker)), 8), collapse = ", "),
              if (length(unique(.fmo_map$marker)) > 8) ", ..." else "")
      # Say which kind they are. A tube missing several reagents at once is not
      # the control the FMO literature describes: the reagents it also leaves
      # out are not spilling into the channel either, so its negative is
      # narrower than a true FMO's and the cut it anchors is permissive. The
      # run uses it regardless, because it is still a far better reference than
      # a quantile of the parent, and records it as `fmm_q995` so the reader can
      # see which thresholds rest on it.
      .mm <- unique(.fmo_map$sample_id[.fmo_map$control_kind == "minus_multiple"])
      for (.f in .mm) {
        .n <- sum(.fmo_map$sample_id == .f)
        log_msg("  NOTE ", .f, " leaves out ", .n, " reagents at once, so it is ",
                "fluorescence-minus-multiple rather than minus-one. Its negative ",
                "carries no spreading from the other ", .n - 1L, ", which makes it ",
                "narrower than a true FMO and the cuts it anchors permissive. ",
                "Recorded as fmm_q995 in thresholds_used.csv.")
      }
    }
  }

  # ---- validate and stop, without analysing ---------------------------------
  # A run over a large cohort costs many minutes, and the errors this catches
  # (a filename the sheet does not cover, a marker name the specification does
  # not match, a subject whose rows disagree) are all knowable from the headers
  # alone. Reading only headers makes the check cost seconds.
  if (isTRUE(opt[["check_only", exact = TRUE]])) {
    log_step("CHECK - validating inputs, no analysis")
    report_input_check(fcs, smap, .sheet, spec, opt)
    return(invisible(NULL))
  }

  # ---- read -----------------------------------------------------------------
  log_step("STEP 1 - reading files and resolving markers")
  ignore_ch <- if (!is.null(opt$ignore_channels) && nzchar(opt$ignore_channels))
    trimws(strsplit(opt$ignore_channels, ",")[[1]]) else NULL
  if (length(ignore_ch))
    log_msg("ignoring channel(s) before panel fingerprinting: ",
            paste(ignore_ch, collapse = ", "))

  .sid_for <- function(f) {
    sid <- if (!is.null(smap)) {
      row <- smap[smap$file == basename(f), ]
      (row$sample_id %||% row$well %||% NA)[1]
    } else NA
    if (is.na(sid) || !nzchar(as.character(sid))) NULL else sid
  }
  # A spillover matrix supplied on the command line replaces every file's own.
  # Read once, before any file, so a malformed matrix stops the run here.
  # --compute-spillover computes one first and hands it on as --spillover, so
  # everything that reads the files again (--explore, the exports) uses it too.
  .computed <- isTRUE(opt[["compute_spillover", exact = TRUE]])
  if (.computed) opt$spillover <- run_compute_spillover(opt, fcs, ignore_ch)
  .ext_spill <- read_spillover_file(opt[["spillover", exact = TRUE]],
                                    opt$platform %||% "fluorescence")
  if (.computed) attr(.ext_spill, "origin") <- "matrix from single stains (--compute-spillover)"
  if (!is.null(.ext_spill))
    log_msg("compensating every file with the ",
            if (.computed) "computed" else "supplied", " spillover matrix (",
            ncol(.ext_spill), " detectors) in place of its own $SPILLOVER")
  .named_markers <- unique(c(spec_marker_names(spec),
                             unlist(lapply(blocks, `[[`, "markers"), use.names = FALSE)))
  .read_one <- function(f, external = .ext_spill) {
    rd <- read_fcs_resolved(f, sample_id = .sid_for(f),
                            max_events = opt$max_events_per_file %||% 0L,
                            ignore_channels = ignore_ch,
                            # a viability metal often has no label to find it by
                            keep_af = c(.named_markers, if (is_mass_run(opt)) opt$viability_marker),
                            margins = if (isTRUE(opt$keep_margin_events)) "cap" else "remove",
                            platform = opt$platform %||% "fluorescence")
    rd$exprs <- maybe_compensate(rd$exprs, rd$keywords, external = external,
                                 platform = rd$platform)
    rd$compensation <- attr(rd$exprs, "compensation") %||% NA_character_
    rd$spillover <- attr(rd$exprs, "spillover")
    attr(rd$exprs, "compensation") <- attr(rd$exprs, "spillover") <- NULL
    # the removed events get the matrix the kept ones got
    if (!is.null(rd$margin_removed) && startsWith(rd$compensation %||% "", "compensated") &&
        !is.null(rd$spillover) && all(colnames(rd$spillover) %in% colnames(rd$margin_removed))) {
      .cn <- colnames(rd$spillover)
      rd$margin_removed[, .cn] <- as.matrix(rd$margin_removed[, .cn]) %*% solve(rd$spillover)
    }
    rd$path <- f
    if (length(rd$af_cols)) {
      rd$af <- rd$exprs[, unlist(rd$af_cols), drop = FALSE]
      colnames(rd$af) <- names(rd$af_cols)
    }
    rd$lower_limit <- lower_limit_outliers(rd$exprs, unname(rd$marker_cols))
    rd
  }

  # ---- reading, optionally in parallel --------------------------------------
  # Files are independent of one another, and reading is the slowest stage on a
  # large cohort, so this is the one place parallelism pays. Everything after it
  # stays sequential: cofactors, thresholds and the embedding are derived across
  # samples, and the seeded RNG that places them has to be consumed in one
  # order or a run stops reproducing itself.
  #
  # WHY FORKING AND NOT A SOCKET CLUSTER. Workers need the FCS data and give
  # back a matrix each. A fork shares memory copy-on-write and returns the
  # result directly; a socket cluster would serialise every matrix twice. Fork
  # is Unix-only, which is what the container is, and Windows falls back to
  # sequential reading with a note rather than silently ignoring the flag.
  n_threads <- suppressWarnings(as.integer(opt$read_threads %||% 1L))
  if (is.na(n_threads) || n_threads < 1L) n_threads <- 1L
  n_threads <- min(n_threads, length(fcs))
  if (n_threads > 1L && .Platform$OS.type != "unix") {
    log_msg("--read-threads ", n_threads, " ignored: forking needs a Unix host, ",
            "reading sequentially")
    n_threads <- 1L
  }

  if (n_threads > 1L) {
    log_msg("reading ", length(fcs), " file(s) on ", n_threads, " thread(s). ",
            "Peak memory scales with the thread count.")
    reads <- parallel::mclapply(fcs, .read_one, mc.cores = n_threads,
                                mc.preschedule = FALSE)
    bad <- vapply(reads, function(r) inherits(r, "try-error") || is.null(r$sample_id),
                  logical(1))
    if (any(bad))
      stop("parallel read failed for ", sum(bad), " file(s): ",
           paste(basename(fcs[bad]), collapse = ", "),
           ". Re-run with --threads 1 for the actual error.")
    names(reads) <- vapply(reads, `[[`, "", "sample_id")
    for (rd in reads)
      log_msg("  ", basename(rd$file), ": ", rd$n_events, " events",
              if (isTRUE(rd$subsampled))
                paste0(" (evenly sampled from ", rd$n_events_file, " in file)") else "",
              ", ", length(rd$marker_cols),
              " markers, sample_id '", rd$sample_id, "'")
  } else {
    reads <- list()
    for (f in fcs) {
      log_msg("reading ", basename(f), " (", round(file.size(f) / 1e6), " MB)")
      rd <- .read_one(f)
      log_msg("  ", rd$n_events, " events",
              if (isTRUE(rd$subsampled))
                paste0(" (evenly sampled from ", rd$n_events_file, " in file)") else "",
              ", ", length(rd$marker_cols),
              " markers, sample_id '", rd$sample_id, "'")
      reads[[length(reads) + 1L]] <- rd
    }
  }
  .af_set <- unique(unlist(lapply(reads, function(r)
    setdiff(names(r$af_cols), names(r$marker_cols))), use.names = FALSE))
  if (length(.af_set))
    log_msg("autofluorescence channel(s) set aside, not markers: ",
            paste(sort(.af_set), collapse = ", "), " (in ",
            sum(vapply(reads, function(r) length(r$af_cols) > 0L, logical(1))), " of ",
            length(reads), " file(s); see autofluorescence_qc.csv)")
  # ONE FILE, ONE SAMPLE ID. The reads are keyed by sample_id, and a second file
  # with the same id replaced the first, which then left the analysis with no
  # message. Ids from the sheet are the user's: two files given one id stop the
  # run. Ids derived without a sheet ($WELLID, $SRC, a well-like prefix such as
  # "B01" shared by a plate's files) fall back to the file name where they clash.
  .ids <- vapply(reads, `[[`, "", "sample_id")
  if (anyDuplicated(.ids)) {
    .from_sheet <- vapply(reads, function(r) !is.null(.sid_for(r$file)), logical(1))
    .clash <- .ids %in% .ids[duplicated(.ids)]
    if (any(.clash & .from_sheet))
      stop("the sample sheet gives the same sample_id to more than one file: ",
           paste(unique(.ids[.clash & .from_sheet]), collapse = ", "),
           ". Each acquisition needs its own sample_id.", call. = FALSE)
    .stem <- sub("\\.fcs$", "", vapply(reads, function(r) basename(r$file), ""),
                 ignore.case = TRUE)
    log_msg("  NOTE ", sum(.clash), " file(s) derived the same sample_id (",
            paste(utils::head(unique(.ids[.clash]), 5), collapse = ", "),
            "); their file names are used instead")
    .ids[.clash] <- make.unique(.stem[.clash])
    for (.i in which(.clash)) reads[[.i]]$sample_id <- .ids[.i]
  }
  names(reads) <- .ids
  # ---- what reading did to each file ------------------------------------------
  # Saturated events removed (or capped under --keep-margin-events), values
  # above a declared range that is too low counted and kept, log channels
  # linearised, and the compensation actually applied. Written for every run,
  # because each of these changes the events every later number is computed
  # from, and none of them is visible in the files themselves.
  .rq <- do.call(rbind, lapply(reads, function(r) {
    mg <- r$margin %||% list()
    sc <- r$channel_scale
    data.frame(sample_id = r$sample_id, file = basename(r$file %||% NA_character_),
               events_kept = r$n_events,
               margin_events = mg$n_at_margin %||% 0L,
               margin_removed = mg$n %||% 0L,
               # saturated in scatter only: kept, see read_fcs_resolved()
               scatter_saturated_kept = mg$n_scatter_kept %||% 0L,
               pct_margin = round(100 * (mg$n_at_margin %||% 0L) /
                                    max(1L, r$n_events + (mg$n %||% 0L)), 4),
               margin_channels = paste(sprintf("%s %d", names(mg$by_channel),
                                               mg$by_channel), collapse = "; "),
               # Not saturated: values spread on above a declared range that is
               # too low, kept as measured (capped under --keep-margin-events).
               above_declared_range = mg$n_above_range %||% 0L,
               pct_above_declared_range = round(100 * (mg$n_above_range %||% 0L) /
                                                  max(1L, r$n_events + (mg$n %||% 0L)), 4),
               above_range_channels = paste(sprintf("%s %d", names(mg$above_range),
                                                    mg$above_range), collapse = "; "),
               # counted, not removed: see lower_limit_outliers()
               below_lower_limit = attr(r$lower_limit, "events") %||% 0L,
               lower_limit_channels = paste(sprintf("%s %d", names(r$lower_limit),
                                                    r$lower_limit), collapse = "; "),
               linearised_channels = if (is.null(sc)) "" else
                 paste(sc$channel[sc$stored == "log, linearised"], collapse = "; "),
               range_not_used = if (is.null(sc)) "" else
                 paste(sc$channel[sc$stored == "log declared on floats, used as stored"],
                       collapse = "; "),
               compensation = r$compensation %||% NA_character_,
               stringsAsFactors = FALSE)
  }))
  if (!is.null(.rq) && nrow(.rq)) {
    write.csv(.rq, out_file(opt$outdir, "margin_events.csv"), row.names = FALSE)
    log_msg("wrote margin_events.csv (", sum(.rq$margin_events), " saturated event(s) ",
            "across ", sum(.rq$margin_events > 0), " of ", nrow(.rq), " file(s), ",
            sum(.rq$margin_removed), if (isTRUE(opt$keep_margin_events)) " capped" else " removed",
            ", ", sum(.rq$scatter_saturated_kept), " saturated in scatter only and kept; ",
            sum(.rq$above_declared_range), " event(s) above a declared range ",
            if (isTRUE(opt$keep_margin_events)) "capped" else "kept", ")")
  }
  # ---- what compensation each file had ----------------------------------------
  .cst <- compensation_status(reads)
  .sepw <- separation_word(.cst$method)   # the word the figures use
  if (!is.null(.cst)) {
    write.csv(.cst, out_file(opt$outdir, "compensation_status.csv"), row.names = FALSE)
    .cst_n <- table(.cst$status)
    log_msg("wrote compensation_status.csv (",
            paste(.cst_n, names(.cst_n), collapse = ", "), ")")
    if (length(.cst_n) > 1L)
      log_msg("  WARNING the files do not share one compensation status; a ",
              "population compared across them may differ for that reason alone")
    .cst_long <- which.max(.cst$matrix_n_dates)
    if (length(.cst_long) && .cst$matrix_n_dates[.cst_long] > 1L)
      log_msg("  NOTE one spillover matrix was used on ", .cst$matrix_n_dates[.cst_long],
              " acquisition dates over ", .cst$matrix_span_days[.cst_long],
              " days; residual_spillover_pairs.csv shows whether it still fits")
    if (any(nzchar(.cst$flags)))
      log_msg("  NOTE ", sum(nzchar(.cst$flags)), " file(s) with a matrix to check: ",
              paste(unique(unlist(strsplit(.cst$flags[nzchar(.cst$flags)], "; "))),
                    collapse = "; "))
  }
  .opt_mk <- if (!is.null(opt$panel_optional_markers))
    trimws(strsplit(opt$panel_optional_markers, ",")[[1]]) else character(0)
  if (length(.opt_mk))
    log_msg("  panel fingerprint ignores: ", paste(.opt_mk, collapse = ", "),
            " (scored where present, UNAVAILABLE where absent)")
  fpr <- fingerprint_panels(reads, optional = .opt_mk)

  # THE SUBSET LAYER IS NOT ADDED TO THE DECLARED SPECIFICATION.
  #
  # It was, briefly, and that was the wrong place for it. Appending 42 generated
  # subsets to `spec` changed everything downstream of scoring: the frequency
  # table grew from 11 populations to 52, the UMAP legend with it, and
  # marker_state went from 275 panels to 1,275 and could not be rendered. It
  # also asks a partly circular question -- a subset DEFINED by CD69 positivity
  # is trivially 100% CD69-positive, so its row in a marker-state figure carries
  # no information about the marker that named it.
  #
  # The subsets belong to explore mode, where the question is "what is this
  # cluster", and a cluster is named from its own marker profile rather than
  # from a gate. See annotate_clusters_with_subsets() in R/subsets.R. The
  # declared specification stays exactly as the user wrote it.

  # ---- bead calibration ------------------------------------------------------
  # Applied here, before any cofactor or threshold is derived, because the point
  # is to change the units everything downstream is expressed in. Applying it
  # later would leave the thresholds on one scale and the medians on another.
  if (!is.null(opt$calibration_beads)) {
    .cal <- tryCatch({
      if (is.null(opt$calibration_values))
        stop("--calibration-beads needs --calibration-values", call. = FALSE)
      bd <- read_fcs_resolved(opt$calibration_beads)
      av <- read.csv(opt$calibration_values, stringsAsFactors = FALSE,
                     check.names = FALSE)
      fit_bead_calibration(bd$exprs, bd$marker_cols, av,
                           min_r2 = opt$calibration_min_r2 %||% 0.98,
                           channel_names = bd$channel_names)
    }, error = function(e) {
      log_msg("WARNING bead calibration failed: ", conditionMessage(e),
              ". The run continues in instrument units")
      NULL
    })
    if (!is.null(.cal)) {
      write.csv(.cal, out_file(opt$outdir, "calibration.csv"), row.names = FALSE)
      .nok <- sum(grepl("^calibrated", .cal$verdict))
      log_msg("wrote calibration.csv (", .nok, " of ", nrow(.cal),
              " channel(s) converted to the assigned units)")
      if (.nok < nrow(.cal))
        log_msg("  NOTE ", nrow(.cal) - .nok, " channel(s) were NOT converted ",
                "and remain in instrument units. Intensities from calibrated ",
                "and uncalibrated channels are not on the same scale and must ",
                "not be compared. See the verdict column")
      if (.nok) {
        for (s in names(reads)) {
          ap <- apply_bead_calibration(reads[[s]]$exprs, reads[[s]]$marker_cols, .cal,
                                       channel_names = reads[[s]]$channel_names)
          reads[[s]]$exprs <- ap$exprs
        }
        log_msg("  applied to ", length(reads), " sample(s); every intensity ",
                "below is in the assigned units, not channel units")
      }
    }
  }

  # ---- acquisition-time stability -------------------------------------------
  # Placed here, before any threshold is derived, because this is the last point
  # at which excluding events is still a coherent operation: every cofactor,
  # threshold and frequency below is computed from whatever events survive this
  # step. Reporting is unconditional; removal is not.
  # Detector settings across files, and between samples and their controls.
  if (!.check_only) {
    .ds <- tryCatch(detector_settings(reads, controls = declared_controls(smap)),
                    error = function(e) NULL)
    if (!is.null(.ds$table)) {
      write.csv(.ds$table, out_file(opt$outdir, "detector_settings.csv"), row.names = FALSE)
      for (.n in .ds$notes) log_msg("  ", .n)
    }
  }
  # Beads or cells: a control that is a bead tube sets cuts at bead background.
  .bead_controls <- character(0)
  .core <- NULL
  if (!.check_only && !is_mass_run(opt)) {
    .core <- tryCatch(scatter_core_table(reads, controls = declared_controls(smap)),
                      error = function(e) NULL)
    if (!is.null(.core)) {
      write.csv(.core, out_file(opt$outdir, "scatter_core.csv"), row.names = FALSE)
      .bl <- .core$sample_id[.core$bead_like]
      if (length(.bl))
        log_msg("  WARNING ", length(.bl), " file(s) have a scatter core more than ten times ",
                "tighter than the samples' median, as beads do: ", paste(utils::head(.bl, 6), collapse = ", "))
      .bead_controls <- intersect(.bl, declared_controls(smap))
      if (length(.bead_controls) && !isTRUE(opt$allow_bead_controls)) {
        log_msg("  control(s) ", paste(.bead_controls, collapse = ", "), " look like beads and ",
                "are NOT used to set cuts (--allow-bead-controls to use them anyway)")
        if (!is.null(.fmo_map))
          .fmo_map <- .fmo_map[!.fmo_map$sample_id %in% .bead_controls, , drop = FALSE]
        for (.b in .bead_controls)
          .ctrl_refused[[length(.ctrl_refused) + 1L]] <- data.frame(
            sample_id = NA_character_, marker = NA_character_, control = .b,
            reason = "scatter core as tight as beads (scatter_core.csv)", stringsAsFactors = FALSE)
      } else .bead_controls <- character(0)
    }
  }
  .aqc <- NULL
  # What removed events before gating, if anything did; the MIFlowCyt record
  # states it.
  .removal <- NULL
  if (!isTRUE(opt$no_acquisition_qc)) {
    log_step("STEP 1b - acquisition-time stability")
    .aqc <- tryCatch(
      run_acquisition_qc(reads, n_bins = opt$acquisition_bins %||% 40L,
                         mad_k = opt$acquisition_mad_k %||% 5),
      error = function(e) {
        log_msg("  WARNING acquisition QC failed: ", conditionMessage(e),
                ", every other output is unaffected")
        NULL
      })
    if (!is.null(.aqc)) {
      write.csv(.aqc$summary, out_file(opt$outdir, "acquisition_qc.csv"),
                row.names = FALSE)
      n_un <- sum(.aqc$summary$verdict %in% c("unstable", "unstable, minor"))
      log_msg("wrote acquisition_qc.csv (", n_un, " of ", nrow(.aqc$summary),
              " sample(s) carry a flagged interval)")
      if (!is.null(.aqc$bins))
        write.csv(.aqc$bins, out_file(opt$outdir, "acquisition_qc_bins.csv"),
                  row.names = FALSE)
      # The FIGURE is deliberately not drawn here. Drawing it at this point
      # changes the rendering of nine of the figures drawn later: the data
      # behind them is provably unaffected -- every table is byte-identical
      # either way -- but the pixels are not, through session state in the
      # ggplot2 and grid stack that could not be reproduced outside a full run.
      # A new diagnostic that silently re-renders every existing figure is
      # exactly the kind of change this package treats as unacceptable, so the
      # plot is drawn with the other figures instead, after them. See STEP 7c.
      if (any(.aqc$summary$verdict == "no Time channel"))
        log_msg("  NOTE ", sum(.aqc$summary$verdict == "no Time channel"),
                " file(s) carry no Time channel, so acquisition stability ",
                "cannot be assessed for them")

      # Removal, when asked for. Done by rewriting the event matrix, so every
      # stage below sees the cleaned file and nothing needs to know this
      # happened. The counts change, which is exactly why it is opt-in.
      if (isTRUE(opt$drop_unstable_events) && !isTRUE(opt$peacoqc)) {
        n_drop <- 0L; n_files <- 0L
        for (s in names(.aqc$flagged)) {
          fl <- .aqc$flagged[[s]]
          if (is.null(fl) || !any(fl) || length(fl) != nrow(reads[[s]]$exprs)) next
          reads[[s]]$exprs <- reads[[s]]$exprs[!fl, , drop = FALSE]
          if (!is.null(reads[[s]][["af"]])) reads[[s]][["af"]] <- reads[[s]][["af"]][!fl, , drop = FALSE]
          if (!is.null(reads[[s]]$file_event))
            reads[[s]]$file_event <- reads[[s]]$file_event[!fl]
          if (!is.null(reads[[s]]$scatter_saturated))
            reads[[s]]$scatter_saturated <- lapply(reads[[s]]$scatter_saturated, `[`, !fl)
          reads[[s]]$n_events <- nrow(reads[[s]]$exprs)
          n_drop <- n_drop + sum(fl); n_files <- n_files + 1L
        }
        log_msg("--drop-unstable-events removed ", n_drop, " event(s) from ",
                n_files, " file(s). Every count, threshold and frequency below ",
                "is computed on the remaining events, and the decision is ",
                "recorded in the run manifest")
        .removal <- "drop_unstable_events"
      }
    }
    if (isTRUE(opt$drop_unstable_events) && !isTRUE(opt$peacoqc) && is.null(.aqc))
      log_msg("  WARNING --drop-unstable-events: acquisition QC did not run, so ",
              "no events were removed")
  }

  # ---- PeacoQC, opt-in -------------------------------------------------------
  # The validated alternative to removing the in-house detector's intervals:
  # PeacoQC's flagged events are removed before any cofactor, threshold or
  # frequency is derived. Run after the report above, so acquisition_qc.csv
  # still describes the acquisition as it was. Replaces --drop-unstable-events
  # when both are given.
  if (isTRUE(opt$peacoqc)) {
    log_step("STEP 1c - PeacoQC")
    if (isTRUE(opt$drop_unstable_events))
      log_msg("  --peacoqc given: its flagged events are removed instead of the ",
              "in-house detector's (--drop-unstable-events ignored)")
    .pq <- list()
    for (s in names(reads)) {
      r <- tryCatch(peacoqc_one(reads[[s]]), error = function(e) {
        log_msg("  WARNING PeacoQC on ", s, ": ", conditionMessage(e))
        NULL
      })
      if (is.null(r)) next
      n0 <- nrow(reads[[s]]$exprs)
      ok <- !is.null(r$good) && length(r$good) == n0
      if (ok) {
        reads[[s]]$exprs <- reads[[s]]$exprs[r$good, , drop = FALSE]
        if (!is.null(reads[[s]][["af"]])) reads[[s]][["af"]] <- reads[[s]][["af"]][r$good, , drop = FALSE]
        if (!is.null(reads[[s]]$file_event))
          reads[[s]]$file_event <- reads[[s]]$file_event[r$good]
        if (!is.null(reads[[s]]$scatter_saturated))
          reads[[s]]$scatter_saturated <- lapply(reads[[s]]$scatter_saturated, `[`, r$good)
        reads[[s]]$n_events <- nrow(reads[[s]]$exprs)
      }
      .pq[[s]] <- data.frame(sample_id = s, events_before = n0,
                             events_removed = if (ok) n0 - sum(r$good) else 0L,
                             pct_removed = if (ok) round(r$pct_removed, 3) else NA_real_,
                             pct_isolation_tree = round(r$pct_it, 3),
                             pct_mad = round(r$pct_mad, 3),
                             pct_consecutive = round(r$pct_consecutive, 3),
                             note = if (ok) r$reason %||% NA_character_ else
                               (r$reason %||% "no events removed"),
                             stringsAsFactors = FALSE)
    }
    if (length(.pq)) {
      .pq <- do.call(rbind, .pq)
      write.csv(.pq, out_file(opt$outdir, "peacoqc_summary.csv"), row.names = FALSE)
      log_msg("wrote peacoqc_summary.csv (", sum(.pq$events_removed), " event(s) ",
              "removed across ", sum(.pq$events_removed > 0), " of ", nrow(.pq),
              " file(s); median ", round(stats::median(.pq$pct_removed, na.rm = TRUE), 2),
              "% per file). Every count, threshold and frequency below is on ",
              "the remaining events")
      .big <- .pq[is.finite(.pq$pct_removed) & .pq$pct_removed > 30, , drop = FALSE]
      if (nrow(.big))
        log_msg("  NOTE PeacoQC removed more than 30% of ", nrow(.big), " file(s): ",
                paste(.big$sample_id, collapse = ", "), ". Look at those acquisitions")
      .removal <- "peacoqc"
    } else {
      log_msg("  WARNING --peacoqc: PeacoQC ran on no file, so no events were removed")
    }
  }

  # ---- explore-only ---------------------------------------------------------
  # Standalone unsupervised discovery: no specification, no gate hierarchy, no
  # declared populations. Only the transform is needed, and it is derived here
  # rather than by borrowing STEP 2, so this path cannot fail for a reason that
  # belongs to the declared analysis. Everything else below is skipped.
  if (isTRUE(opt$explore_only)) {
    log_step("EXPLORE ONLY - unsupervised discovery, declared analysis skipped")
    tr_only <- list()
    for (p in fpr$panels) {
      # The transform asked for, as STEP 2 builds it; this path always built
      # arcsinh, so --transform logicle was ignored here without a word.
      if (identical(opt$transform %||% "arcsinh", "logicle")) {
        .lp <- derive_logicle_pooled(reads, transform_samples(p$samples, smap),
                                     m = opt$logicle_m %||% 4.5,
                                     seed = opt$seed %||% 42L)
        if (is.null(.lp))
          stop("panel '", p$name, "': no logicle parameters could be derived")
        tr_only[[p$name]] <- make_transform("logicle", logicle = .lp)
        next
      }
      cf <- opt[["cofactor", exact = TRUE]] %||%
        derive_cofactor_pooled(reads, transform_samples(p$samples, smap),
                               cells = !isTRUE(opt$all_events_cofactor))
      tr_only[[p$name]] <- make_transform(
        "arcsinh", cofactor = cf,
        per_marker = if (isTRUE(opt$per_marker_cofactor) &&
                         is.null(opt[["cofactor", exact = TRUE]]))
          attr(cf, "per_marker_negative") else NULL)
    }

    # THE GROUPING, RESOLVED HERE RATHER THAN BORROWED FROM STEP 6.
    # This path returns long before the declared run assembles group_of, so
    # until now --explore-only silently produced no between-group statistics
    # even when the sheet named a perfectly good group column: the clusters
    # were found, and then nothing was tested on them. The resolution order is
    # the same one STEP 6 uses (patient table first, sample map second) so that
    # the two paths cannot disagree about which column the group lives in.
    .ex_patients <- if (!is.null(.sheet)) .sheet$patients else NULL
    .ex_gcol <- opt$group_column %||% "cohort"
    .ex_group <- NULL
    if (!is.null(.ex_patients) && .ex_gcol %in% names(.ex_patients) &&
        !is.null(smap) && "patient_id" %in% names(smap)) {
      .ex_group <- resolve_group_of(.ex_patients, smap, .ex_gcol)
    } else if (!is.null(smap) && .ex_gcol %in% names(smap) &&
               "sample_id" %in% names(smap)) {
      g <- as.character(smap[[.ex_gcol]])
      keep <- !is.na(g) & nzchar(g) & !is.na(smap$sample_id)
      if (any(keep)) .ex_group <- setNames(g[keep], smap$sample_id[keep])
    }
    if (!is.null(.ex_group))
      log_msg("  group column '", .ex_gcol, "' -> ",
              length(unique(.ex_group)), " group(s) across ",
              length(.ex_group), " acquisition(s)")
    else if (!is.null(opt$group_column))
      log_msg("  NOTE --group-column '", .ex_gcol, "' resolved to nothing; the ",
              "explore clusters will be described but not tested")

    # --total-counts. Loaded on this path too, because the compositional limit
    # it lifts applies to explore's clusters exactly as it applies to declared
    # populations -- arguably more, since a cluster has no external definition
    # to fall back on.
    .ex_tc <- NULL
    if (!is.null(opt[["total_counts", exact = TRUE]])) {
      log_step("EXPLORE ONLY - external total cell counts")
      .ex_tc <- tryCatch(
        load_total_counts(opt[["total_counts", exact = TRUE]], smap, opt$outdir),
        error = function(e) {
          log_msg("  WARNING --total-counts failed: ", conditionMessage(e),
                  ". Every other output is unaffected.")
          NULL
        })
      if (!is.null(.ex_tc))
        write.csv(.ex_tc, out_file(opt$outdir, "total_counts.csv"),
                  row.names = FALSE)
    }

    run_explore(reads, fpr, opt, opt$outdir, transforms = tr_only,
                group_of = ungroup_anchors(.ex_group, smap),
                donor_of = donors_of(smap), total_counts = .ex_tc,
                file_paths = fcs)
    # No manifest write here: the on.exit handler above already owns that file,
    # writes it to the right path, and flips it to "completed" off .finished_ok.
    # An explicit call duplicated it and passed the DIRECTORY where the function
    # wants the file path, which failed with "cannot open file: Is a directory".
    log_step("DONE - outputs in ", normalizePath(opt$outdir))
    .finished_ok <- TRUE
    return(invisible(TRUE))
  }

  # ---- gate -----------------------------------------------------------------
  log_step("STEP 2 - deriving transform and gates")
  cofactors <- list(); gates <- list(); verdicts <- list(); recon <- list()
  transforms <- list()
  for (p in fpr$panels) {
    sids <- p$samples
    # The transform is estimated from the biological samples alone; declared
    # controls are gated on it but do not set it. See transform_samples().
    tsids <- transform_samples(sids, smap)
    if (length(tsids) < length(sids))
      log_msg(p$name, ": transform estimated from ", length(tsids),
              " sample(s); ", length(sids) - length(tsids),
              " declared control(s) left out of the estimate")
    # Cofactor sources, in priority order: an explicit --cofactor, a value
    # recorded in the config, then derivation from the data. Derivation now pools
    # across samples by default (derive_cofactor_pooled) instead of trusting
    # whichever file sorted first -- see that function for why, and pass
    # --cofactor-from-first-sample to restore the previous behaviour exactly.
    # opt[["cofactor", exact = TRUE]], never opt$cofactor -- see the dest comment
    # on --cofactor-from-first-sample for what partial matching did here.
    .cf_opt <- opt[["cofactor", exact = TRUE]]
    .cells <- !isTRUE(opt$all_events_cofactor)
    cf <- .cf_opt %||% cfg$transform$cofactor$derived_from_batch[[p$name]] %||%
          (if (isTRUE(opt$first_sample_cofactor))
             derive_cofactor(reads[[tsids[1]]]$exprs, reads[[tsids[1]]]$marker_cols,
                             rows = if (.cells) cofactor_rows(reads[[tsids[1]]]))
           else derive_cofactor_pooled(reads, tsids, cells = .cells))
    # A cofactor of zero or less is not a setting, it is a bug upstream: the
    # transform is asinh(x / cofactor), so it yields Inf for every marker and
    # every downstream threshold. Fail here, naming the value, rather than let it
    # propagate into 25 identical "no separable CD45+ mode" verdicts.
    if (!is.finite(cf) || cf <= 0)
      stop("cofactor for panel '", p$name, "' resolved to ", format(cf),
           ", which cannot be used: the arcsinh transform divides by it. ",
           "Pass a positive --cofactor, or omit it to derive one from the data.")
    cofactors[[p$name]] <- cf
    if (is.null(.cf_opt) && !is.null(.cab <- cofactor_at_bound(cf)))
      log_msg("  WARNING ", p$name, ": ", .cab)

    # The transform every later step applies. Built once per panel and threaded
    # through, so gating, scoring, embedding and the figures all use the same
    # one and none of them has to know which it is. Logicle parameters are
    # pooled over the panel for the reason given in transform-methods.R: a
    # per-file fit puts every sample on its own ruler and makes the
    # cross-sample comparisons this package exists for meaningless.
    tmethod <- opt$transform %||% "arcsinh"
    transforms[[p$name]] <- if (identical(tmethod, "logicle")) {
      lp <- derive_logicle_pooled(reads, tsids, m = opt$logicle_m %||% 4.5,
                                  seed = opt$seed %||% 42L)
      if (is.null(lp))
        stop("panel '", p$name, "': no logicle parameters could be derived")
      log_msg(sprintf("%s: logicle transform, %d marker(s), pooled over %d sample(s)",
                      p$name, length(lp), attr(lp, "n_samples_pooled") %||% NA))
      make_transform("logicle", logicle = lp)
    } else {
      # Per-marker cofactors where asked for and derivable; a supplied
      # --cofactor is a decision to use one value, and is respected as one.
      .pm <- if (isTRUE(opt$per_marker_cofactor) && is.null(.cf_opt))
        attr(cf, "per_marker_negative") else NULL
      make_transform(tmethod, cofactor = cf, per_marker = .pm)
    }
    .pmu <- transforms[[p$name]]$params$per_marker
    if (length(.pmu))
      log_msg(p$name, ": per-marker cofactors for ", length(.pmu), " marker(s), ",
              round(min(.pmu)), " to ", round(max(.pmu)), " (median ",
              round(stats::median(.pmu)), "); the panel value below is used for ",
              "any marker without one")
    log_msg(p$name, ": cofactor ", round(cf, 1),
            if (!is.null(.cf_opt)) " (supplied)"
            else if (isTRUE(opt$first_sample_cofactor))
              paste0(" (derived from ", tsids[1], " only)")
            else paste0(" (median of ", attr(cf, "n_samples") %||% 1L,
                        " per-sample derivations). To rerun only some of these samples on the ",
                        "same scale, pass --cofactor ", format(as.numeric(cf), digits = 15)))
    for (s in sids) {
      log_msg("gating ", s)
      rd <- reads[[s]]
      .dead_side <- viability_dead_side(opt$viability_dead_side, opt$viability_marker)
      declared <- if (!is.null(smap) && "is_control" %in% names(smap))
        isTRUE(smap$is_control[smap$file == rd$file][1]) else NA
      # A declared FMO of the viability dye, as the reference for its cut.
      .vmk <- suppressWarnings(detect_viability_marker(names(rd$marker_cols), opt$viability_marker))
      .vfs <- if (!is.null(.vmk) && length(.vmk) == 1L)
        fmo_for_sample(.fmo_map, s, .vmk, .fmo_group) else NA_character_
      .vfmo <- if (!is.na(.vfs) && !is.null(reads[[.vfs]]$exprs) &&
                   .vmk %in% names(reads[[.vfs]]$marker_cols)) tryCatch({
        .fsb <- cell_and_singlet_gates(reads[[.vfs]], k = mad_k)$singlet$mask
        reads[[.vfs]]$exprs[.fsb, reads[[.vfs]]$marker_cols[[.vmk]]]
      }, error = function(e) NULL)
      if (!is.null(.vfmo))
        log_msg("  viability FMO ", .vfs, " (", length(.vfmo), " singlets) is the reference for ", .vmk)
      g <- apply_gate_hierarchy(rd, cf, cfg_thr, control_ref = NULL,
                                viability_fmo = .vfmo,
                                singlet_k = mad_k,
                                viability_name = opt$viability_marker,
                                transform = transforms[[p$name]],
                                overrides = cfg_ovr[[s]],
                                autofix = isTRUE(opt$auto_fix_gates),
                                adaptive = isTRUE(opt$adaptive_gates),
                                dead_side = .dead_side,
                                lineage_markers = setdiff(
                                  spec_marker_names(spec),
                                  detect_viability_marker(names(rd$marker_cols),
                                                          opt$viability_marker)))
      v <- staining_verdict(g, declared, min_cd45 * 1,
                            force_include = isTRUE(opt$include_qc_failed),
                            min_live_pct = min_live)
      log_msg("  ", v$verdict)
      gates[[s]] <- g; verdicts[[s]] <- v
    }
  }

  # The debris test behind each file's FSC-A cut, next to its scatter core, so
  # the boundary of that test (scatter_debris_test()) can be judged on more
  # files than the ones that set it.
  if (!is.null(.core) && nrow(.core)) {
    .dtc <- function(s, f) {
      v <- gates[[s]]$scatter_gate$debris_test[[f]]
      if (is.null(v) || !length(v)) NA else v[[1]]
    }
    .core$fsc_cut_source <- vapply(.core$sample_id, function(s)
      as.character(gates[[s]]$scatter_gate$fsc_source %||% NA_character_), character(1))
    .core$debris_test_signal <- vapply(.core$sample_id, function(s)
      as.character(.dtc(s, "signal")), character(1))
    .core$debris_test_share <- round(vapply(.core$sample_id, function(s)
      as.numeric(.dtc(s, "share")), numeric(1)), 4)
    .core$stained_below <- round(vapply(.core$sample_id, function(s)
      as.numeric(.dtc(s, "below")), numeric(1)), 4)
    .core$stained_above <- round(vapply(.core$sample_id, function(s)
      as.numeric(.dtc(s, "above")), numeric(1)), 4)
    try(write.csv(.core, out_file(opt$outdir, "scatter_core.csv"), row.names = FALSE),
        silent = TRUE)
  }

  # unstained controls become the reference for unimodal markers, then re-gate
  ctrl_by_panel <- list()
  n_failed <- sum(vapply(verdicts, function(v)
    identical(v$qc_status, "failed"), logical(1)))
  if (n_failed)
    log_msg(n_failed, " sample(s) failed staining QC and were EXCLUDED but not ",
            "used as reference (declared samples, not controls)")
  if (isTRUE(opt$include_qc_failed)) {
    n_forced <- sum(vapply(verdicts, function(v)
      grepl("included anyway", v$verdict %||% "", fixed = TRUE), logical(1)))
    if (n_forced)
      log_msg("NOTE --include-qc-failed forced ", n_forced, " sample(s) that would ",
              "otherwise have failed staining QC into gating/UMAP/frequencies, see ",
              "staining_qc.csv for which, and treat their numbers as unreliable")
  }
  # WHY A DISCOVERED CONTROL IS NOT BELIEVED WHEN NONE WAS DECLARED.
  #
  # staining_verdict() reads an ABSENT is_control column as "might be a
  # control", because only `is_control = FALSE` is a positive assertion that a
  # file is a biological sample. On a sheet with no such column, any sample
  # whose CD45 gate found no density minimum was therefore promoted to the
  # unstained reference for its whole panel.
  #
  # The consequence is severe and silent. Every threshold in that panel then
  # comes from the 99.5th percentile of that one sample. If it is in fact a
  # stained biological sample rather than an unstained tube, every cut lands at
  # the top of a real distribution, and every population collapses to a
  # fraction of a percent. Observed on a real cohort: T cells at 0.034% of
  # CD45+ where the correct answer was over a hundred times that. No error, no
  # warning, just a table of near-zero frequencies that looks like a finding.
  #
  # So a control is believed only when the sheet says so. Absence of evidence
  # is not evidence of an unstained tube, and a cohort that contains no
  # controls is the ordinary case rather than the exception. --discover-controls
  # restores the old behaviour for anyone who really does ship unstained tubes
  # without labelling them.
  declared_control <- !is.null(smap) && "is_control" %in% names(smap) &&
    any(vapply(smap$is_control, isTRUE, logical(1)))
  discovered <- names(verdicts)[vapply(verdicts, function(v)
    isTRUE(v$is_reference), logical(1))]
  trust_discovered <- declared_control || isTRUE(opt$discover_controls)

  if (length(discovered) && !trust_discovered) {
    log_msg("NOTE ", length(discovered), " sample(s) failed staining QC and would ",
            "have been used as the unstained reference for every threshold: ",
            paste(discovered, collapse = ", "))
    log_msg("  the sheet declares no control, so they are treated as FAILED ",
            "samples instead and each threshold is derived from its own sample.")
    log_msg("  if one of them IS an unstained tube, declare it with ",
            "is_control=TRUE in the sheet, or pass --discover-controls.")
    for (s in discovered) {
      verdicts[[s]]$is_reference <- FALSE
      verdicts[[s]]$is_control   <- FALSE
      verdicts[[s]]$qc_status    <- if (isTRUE(opt$include_qc_failed)) "pass" else "failed"
      verdicts[[s]]$include      <- isTRUE(opt$include_qc_failed)
      verdicts[[s]]$verdict      <- paste0(
        verdicts[[s]]$verdict,
        " [no control declared in the sheet, so NOT used as a reference]")
    }
    discovered <- character(0)
  }

  # A DECLARED CONTROL IS THE REFERENCE ONLY IF IT IS UNSTAINED. An FMO or a
  # full-stain tube is declared a control to keep it out of the statistics, and
  # is stained; as the panel's reference it would set every unimodal marker's
  # cut at the top of a stained distribution. See reference_controls().
  if (length(discovered)) {
    .rc <- reference_controls(discovered, gates,
                              fmo_tubes = if (!is.null(.fmo_map))
                                unique(.fmo_map$sample_id) else character(0),
                              min_cd45_pct = min_cd45 * 1)
    for (s in names(.rc$refused)) {
      verdicts[[s]]$is_reference <- FALSE
      verdicts[[s]]$verdict <- paste0(verdicts[[s]]$verdict,
                                      " [not the unstained reference: ",
                                      .rc$refused[[s]], "]")
      log_msg("NOTE declared control ", s, " is not used as the unstained ",
              "reference: ", .rc$refused[[s]])
    }
    discovered <- .rc$keep
  }

  # An anchor is one donor measured again in every batch. It is gated, scored and
  # embedded like a sample and belongs in no statistic, where it would count as
  # one subject per batch.
  .anchors <- anchor_samples(smap)
  if (!is.null(.anchors)) {
    for (s in intersect(.anchors$sample_id, names(verdicts)))
      if (identical(verdicts[[s]]$qc_status %||% "pass", "pass")) {
        verdicts[[s]]$qc_status <- "anchor"
        verdicts[[s]]$verdict <- paste0(verdicts[[s]]$verdict, " [anchor, kept out of statistics]")
      }
    log_msg(nrow(.anchors), " anchor sample(s), kept out of every statistic: ",
            paste(sprintf("set %s (%s) x%d", names(table(.anchors$set)),
                          .anchors$role[match(names(table(.anchors$set)), .anchors$set)],
                          as.integer(table(.anchors$set))), collapse = ", "))
  }

  discovered <- setdiff(discovered, .bead_controls)
  for (s in discovered) {
    pn <- fpr$assignment[[s]]
    if (is.null(ctrl_by_panel[[pn]])) ctrl_by_panel[[pn]] <- s
  }
  if (length(ctrl_by_panel)) {
    log_msg("control reference per panel: ",
            paste(names(ctrl_by_panel), unlist(ctrl_by_panel), sep = "=", collapse = ", "))
    log_msg("  every threshold in these panel(s) is the 99.5th percentile of that ",
            "sample. Check thresholds_used.csv: a 'source' of control_q995 on ",
            "most markers, with frequencies far below what the panel should ",
            "yield, means the reference is not an unstained tube.")
    log_msg("  an unstained tube carries no spreading from the panel's other ",
            "fluorochromes, so a control_q995 cut is PERMISSIVE on any channel ",
            "that receives spreading, as an fmm_q995 cut is. An FMO is the ",
            "reference for those channels (see spreading_receivers.csv).")
  }

  # ---- what --auto-fix-gates changed ----------------------------------------
  # Written whenever any gate was adjusted, so the change is stated in a file
  # rather than left to be inferred from a count that moved. A run without the
  # flag collects nothing here and writes no file.
  .gadj <- do.call(rbind, lapply(names(gates), function(s) gates[[s]]$gate_adjustments))
  if (!is.null(.gadj) && nrow(.gadj)) {
    write.csv(.gadj, out_file(opt$outdir, "gate_adjustments.csv"), row.names = FALSE)
    .bygate <- table(.gadj$gate)
    log_msg("wrote gate_adjustments.csv (", nrow(.gadj), " gate(s) skipped across ",
            length(unique(.gadj$sample_id)), " sample(s): ",
            paste(sprintf("%s x%d", names(.bygate), as.integer(.bygate)),
                  collapse = ", "), ")")
    log_msg("  --auto-fix-gates is ON: every count below differs from a run ",
            "without it. The gates listed rested on a quantile fallback, which ",
            "fixes retention by construction rather than measuring it.")
  } else if (isTRUE(opt$auto_fix_gates)) {
    log_msg("--auto-fix-gates: every hierarchy gate rested on a density minimum; ",
            "nothing to adjust")
  }

  # ---- QC figure FIRST ------------------------------------------------------
  log_step("STEP 3 - initial QC diagnostics")
  # The scale every intensity figure is drawn on; under logicle the values are
  # not arcsinh values, and the axes have to say so.
  .scale_lab <- local({
    l <- unique(vapply(transforms, function(t) t$label %||% "transformed intensity", ""))
    if (length(l) == 1L) l else "transformed intensity"
  })
  for (s in names(gates)) {
    g <- gates[[s]]; rd <- reads[[s]]
    lin <- intersect(c("CD3", "CD4", "CD8", "CD14", "CD19", "CD56", "HLA-DR"),
                     names(rd$marker_cols))
    .tr <- transforms[[fpr$assignment[[s]]]] %||%
             make_transform("arcsinh", cofactor = g$cofactor)
    dens <- lapply(lin, function(m)
      .tr$fn(rd$exprs[g$masks$cd45_pos, rd$marker_cols[[m]]], m))
    names(dens) <- lin
    recon[[s]] <- list(sample_id = s, panel = fpr$assignment[[s]],
                       verdict = verdicts[[s]]$verdict,
                       is_control = isTRUE(verdicts[[s]]$is_control),
                       qc_status = verdicts[[s]]$qc_status %||% "pass",
                       cd45_source = g$cd45_source %||% NA_character_,
                       fsc_log10 = g$scatter_gate$fsc_log10,
                       ssc_log10 = g$scatter_gate$ssc_log10,
                       cd45 = g$cd45_x,
                       axis_labels = g$scatter_gate$axis_labels,
                       gate = g$scatter_gate[c("fsc_lo","fsc_hi","ssc_lo","ssc_hi")],
                       cd45_threshold = g$cd45_threshold,
                       marker_densities = dens)
  }
  fig_recon_diagnostics(recon, out_file(opt$outdir, "recon_diagnostics.png"),
                        scale_label = .scale_lab)

  # ---- what the mass cytometry cleanup did -----------------------------------
  if (is_mass_run(opt)) {
    .me <- mass_event_tables(reads, gates)
    write.csv(.me$samples, out_file(opt$outdir, "mass_events.csv"), row.names = FALSE)
    if (!is.null(.me$cuts))
      write.csv(.me$cuts, out_file(opt$outdir, "mass_cuts.csv"), row.names = FALSE)
    log_msg("wrote mass_events.csv and mass_cuts.csv (median of samples: ",
            stats::median(.me$samples$pct_bead), "% bead events, ",
            stats::median(.me$samples$pct_cells), "% cells, ",
            stats::median(.me$samples$pct_singlets_of_cells), "% of them singlets)")
    .nn <- .me$samples$sample_id[!startsWith(.me$samples$normalised, "yes")]
    if (length(.nn))
      log_msg("  WARNING ", length(.nn), " file(s) do not say they were bead-normalised: ",
              paste(utils::head(.nn, 5), collapse = ", "),
              ". Intensities are not comparable between files that were not")
    .bd <- .me$samples[which(.me$samples$bead_drift > 1.3), , drop = FALSE]
    if (nrow(.bd))
      log_msg("  WARNING the beads' signal changed by more than 1.3-fold within ", nrow(.bd),
              " acquisition(s) (bead_drift): ", paste(.bd$sample_id, collapse = ", "),
              ". Normalise these files again")
  }

  # ---- populations ----------------------------------------------------------
  log_step("STEP 4 - scoring populations")
  pops <- list(); thr_rows <- list(); qc_recon <- list(); .scoped_rows <- list()
  .margin_comp <- list()
  .pair_rows <- list(); .contour_rows <- list()
  .pairs <- attr(spec, "pairs") %||% list()
  .lowest_mk <- lowest_valley_markers(spec)
  if (length(.lowest_mk))
    log_msg("  cuts on all cells of markers that define a population as positive (",
            paste(.lowest_mk, collapse = ", "), ") choose between the valley next to the ",
            "negative mode and the deepest one by the cells the configuration excludes")
  .pair_scopes <- lapply(stats::setNames(names(.pairs), names(.pairs)), pair_scope, spec = spec)
  .contours <- attr(spec, "contours") %||% list()
  .contour_scopes <- lapply(stats::setNames(names(.contours), names(.contours)),
                            contour_scope, spec = spec)
  # The cuts each population places within its parent, and the rows that record
  # them, for one sample at its current population cuts. Called once per sample
  # below, and again for a sample whose population cuts --peer-cuts replaced:
  # a parent is gated by those cuts, so the cells its within-parent cuts, pairs
  # and contours are found on change with them. `floors` is each channel's zero
  # on its own scale (-Inf for scatter and derived channels), kept per sample so
  # the second call does not need the sample's raw events.
  # `bg`: cuts an unstimulated well sets, by parent and marker (see
  # R/background.R). They replace the sample's own cut, which is kept beside
  # them as the derived one.
  .bmap <- background_map(smap, names(gates))
  .scope_sample <- function(s, pn, tmat, thr, tdet, cd45, hi, floors, pair_pp, contour_fit,
                            bg = NULL, peer = NULL) {
    scoped <- derive_scoped_cuts(
      tmat, thr, cd45, spec, hi_thr = hi,
      resolve = function(k, x, P) {
        rr <- resolve_threshold(
          k, x, adaptive = isTRUE(opt$adaptive_gates), tail = cfg_tail(cfg_thr[[k]]),
          floor = if (k %in% names(floors)) floors[[k]] else -Inf)
        if (k %in% names(bg[[P]])) {
          rr$derived_threshold <- rr$threshold; rr$derived_source <- rr$source
          rr$threshold <- bg[[P]][[k]]; rr$source <- "background_q999"
          rr$needs_review <- FALSE
        } else if (k %in% names(peer[[P]])) {
          # the median of the minima the other samples found within the same
          # parent; see peer_scoped_replacements()
          rr$derived_threshold <- rr$threshold; rr$derived_source <- rr$source
          rr$threshold <- peer[[P]][[k]]; rr$source <- "peer_median"
          rr$needs_review <- TRUE
        } else if (no_minimum(rr$source) && k %in% names(thr) && is.finite(thr[[k]]) &&
                   startsWith(as.character(tdet[[k]]$source %||% ""), "valley")) {
          # A WITHIN-PARENT CUT WITH NO MINIMUM DOES NOT REPLACE A CD45+ ONE
          # THAT HAS ONE. A parent of a few hundred cells often shows no
          # significant dip where the CD45+ cells do, and the tail gate then
          # goes above the parent's dominant mode, which inside T cells is the
          # CD4+ one: CD4 T cells came out at 0% in all six files of one
          # public CyTOF data set, whose CD45+ cells had a CD4 valley in
          # every file. The CD45+ minimum separates the same two populations.
          # Flagged where that minimum leaves (almost) the whole parent on one
          # side: in lung T cells the CD45+ CD4 minimum lay below a small group
          # of autofluorescent events bright in eleven channels, above every T
          # cell, and CD4 T cells came out at 0%.
          .fa <- mean(x > thr[[k]], na.rm = TRUE)
          rr$derived_threshold <- rr$threshold; rr$derived_source <- rr$source
          rr$threshold <- thr[[k]]; rr$source <- "cd45_valley_fallback"
          rr$needs_review <- !(.fa >= 0.01 && .fa <= 0.99)
        } else if (no_minimum(rr$source) && k %in% names(thr) && is.finite(thr[[k]]) &&
                   is.finite(rr$threshold) &&
                   !((.fr <- mean(x > rr$threshold, na.rm = TRUE)) >= 0.01 && .fr <= 0.99)) {
          # A TAIL GATE THAT LEAVES 99% OF THE PARENT ON ONE SIDE IS NOT A GATE.
          # Inside CD4 T cells CD127 has one mode and no minimum; the tail gate
          # went to 3.92, above 99.2% of the parent, so `CD127: below` removed
          # nothing and regulatory T cells came out at 31% of CD4 T cells. In
          # the same way CD4 within lung T cells was cut above the CD4+ mode and
          # CD4 T cells were 0%. The marker's CD45+ cut is used instead. The 1%
          # lies outside both cases (99.2% and 100% on one side). Cytokines in
          # ICS are often under 1% of their parent and take this path too; on
          # an open ICS set the cut on all cells then agreed with the manual
          # IFNg and TNFa gates within CD4 T cells at F1 0.97 and 1.00 in the
          # responding well (598 and 288 manual events), 0.75-1.00 in the two
          # wells with 4-28. Real splits rarely fall under 1%: over the final
          # runs of the open data, 234 of 235 within-parent cuts placed at a
          # density minimum left at least 1% of the parent on the smaller
          # side; the one below was IFNg+ CD8 T cells in a responding ICS well
          # (0.76%), a minimum, which this rule does not touch.
          .fa <- mean(x > thr[[k]], na.rm = TRUE)
          rr$derived_threshold <- rr$threshold; rr$derived_source <- rr$source
          rr$threshold <- thr[[k]]; rr$source <- "cd45_cut_fallback"
          # still flagged when the CD45+ cut splits the parent no better
          rr$needs_review <- !(.fa >= 0.01 && .fa <= 0.99)
        }
        rr
      },
      # A parent too small to derive a cut in takes the marker's CD45+ cut
      # where that one is a density minimum; see the fallback above.
      small_parent = function(k, P, n) {
        if (!k %in% names(thr) || !is.finite(thr[[k]]) ||
            !startsWith(as.character(tdet[[k]]$source %||% ""), "valley")) return(NULL)
        list(threshold = thr[[k]], source = "cd45_valley_fallback", needs_review = FALSE,
             derived_threshold = NA_real_,
             derived_source = sprintf("none: %s holds %d event(s)", P, as.integer(n)))
      })
    for (.k in names(attr(scoped, "pair_columns"))) {
      pair_pp[[.k]] <- attr(scoped, "pair_columns")[[.k]]
      tmat[, .k] <- pair_pp[[.k]]$values
    }
    pair_rows <- list()
    for (.k in names(pair_pp)) {
      .w <- .pair_scopes[[.k]]
      .tv <- if (is.na(.w)) thr else scoped[[.w]]$thr
      .t <- if (.k %in% names(.tv)) .tv[[.k]] else NA_real_
      .d <- if (is.na(.w)) tdet[[.k]] else scoped[[.w]]$details[[.k]]
      .ln <- if (is.finite(.t)) pair_line(pair_pp[[.k]], .t) else
        c(a = NA_real_, b = NA_real_, c = NA_real_, slope = NA_real_, intercept = NA_real_)
      pair_rows[[length(pair_rows) + 1L]] <- data.frame(
        sample_id = s, panel = pn, pair = .k,
        marker_x = .pairs[[.k]]$markers[1], marker_y = .pairs[[.k]]$markers[2],
        within = if (is.na(.w)) "CD45+" else .w,
        angle_deg = pair_pp[[.k]]$angle_deg,
        angle_at_limit = isTRUE(pair_pp[[.k]]$at_limit),
        valley_rel_depth = pair_pp[[.k]]$rel_depth,
        angles_with_valley = pair_pp[[.k]]$n_angles_with_valley,
        threshold = .t, source = .d$source %||% NA_character_,
        needs_review = isTRUE(.d$needs_review),
        line_slope = unname(.ln["slope"]), line_intercept = unname(.ln["intercept"]),
        stringsAsFactors = FALSE)
      pair_pp[[.k]]$values <- NULL
    }
    for (.k in names(attr(scoped, "contour_columns"))) {
      contour_fit[[.k]] <- attr(scoped, "contour_columns")[[.k]]
      tmat[, .k] <- contour_fit[[.k]]$values
    }
    contour_rows <- list()
    for (.k in names(.contours)) {
      .w <- .contour_scopes[[.k]]; .st <- .contours[[.k]]
      .src <- if (is.na(.w)) tdet[[.k]]$source else scoped[[.w]]$details[[.k]]$source
      # a contour not fitted at all in this sample (parent too small, marker
      # missing) still gets its row, with the reason
      .cf <- contour_fit[[.k]] %||% list(ok = FALSE, level = .st$level,
                                         reason = sub("^none: ", "", .src %||% "marker(s) not in panel"))
      contour_rows[[length(contour_rows) + 1L]] <- data.frame(
        sample_id = s, panel = pn, contour = .k,
        marker_x = .st$markers[1], marker_y = .st$markers[2],
        within = if (is.na(.w)) "CD45+" else .w,
        source = .src %||% NA_character_, k_tried = paste(range(.st$k), collapse = "-"),
        contour_fit_summary(.cf),
        # within a parent this is filled in once the parent is scored
        pct_of_scope_inside = if (isTRUE(.cf$ok) && is.na(.w))
          100 * mean(tmat[cd45, .k] < .st$level) else NA_real_,
        stringsAsFactors = FALSE)
      if (!is.null(contour_fit[[.k]])) contour_fit[[.k]]$values <- NULL
    }
    scoped_rows <- list()
    for (.P in names(scoped)) for (.k in names(scoped[[.P]]$thr)) {
      .d <- scoped[[.P]]$details[[.k]]
      scoped_rows[[length(scoped_rows) + 1L]] <- data.frame(
        sample_id = s, panel = pn, marker = .k, within = .P,
        n_parent_events = scoped[[.P]]$n_parent,
        threshold = scoped[[.P]]$thr[[.k]],
        upper_bound = scoped[[.P]]$hi[[.k]] %||% NA_real_,
        source = .d$source %||% NA_character_,
        needs_review = isTRUE(.d$needs_review),
        cd45_threshold = if (.k %in% names(thr)) thr[[.k]] else NA_real_,
        main_peak = unname((.d$main_peak %||% NA_real_)[1]),
        main_peak_sd = unname((.d$main_peak %||% c(NA_real_, NA_real_))[2]),
        stringsAsFactors = FALSE)
      # what the parent's own data gave, where a background well or the other
      # samples set the cut
      .rep_by <- isTRUE(.d$source %in% c("background_q999", "peer_median"))
      scoped_rows[[length(scoped_rows)]]$derived_threshold <-
        if (.rep_by) .d$derived_threshold %||% NA_real_ else NA_real_
      scoped_rows[[length(scoped_rows)]]$derived_source <-
        if (.rep_by) .d$derived_source %||% NA_character_ else NA_character_
    }
    list(scoped = scoped, tmat = tmat, pair_pp = pair_pp, contour_fit = contour_fit,
         pair_rows = pair_rows, contour_rows = contour_rows, scoped_rows = scoped_rows)
  }
  # the share of a within-parent contour's parent inside it, once scored
  .contour_inside <- function(rows, masks, tmat) lapply(rows, function(r) {
    if (r$within != "CD45+" && isTRUE(r$fitted)) {
      m <- masks[[r$within]]
      if (!is.null(m) && sum(m)) r$pct_of_scope_inside <- 100 * mean(tmat[m, r$contour] < r$level)
    }
    r
  })
  for (s in names(gates)) {
    g <- gates[[s]]; rd <- reads[[s]]; cf <- g$cofactor
    pn <- fpr$assignment[[s]]
    ctrl_s <- ctrl_by_panel[[pn]]
    # Channels a population may reference: fluorescence markers, plus any
    # SCATTER channel the spec names.
    #
    # WHY scatter must be gateable: granulocytes are conventionally defined by
    # high side scatter (dense cytoplasmic granules), not by a lineage marker --
    # there is no antibody in the panel that identifies them. A DSL that can only
    # threshold fluorescence cannot express that population at all. Scatter is
    # log10-transformed rather than asinh-transformed because it is strictly
    # positive and spans decades, so the asinh cofactor derived for fluorescence
    # is meaningless for it; the threshold machinery only needs a scale on which
    # the modes separate.
    needed <- spec_marker_names(spec)
    # Functional-block markers must be transformed too, even when NO gate
    # references them.
    #
    # WHY: tmat is the only transformed matrix downstream, and both MFI tables read
    # from it. A marker that is in the panel but appears in no population gate
    # (CD11c here -- a dendritic/myeloid marker reported per population but never
    # used to define one) is therefore absent from tmat, and its functional-block
    # rows vanish. The failure is silent: the table is written, it simply has no
    # rows for that marker, and the "absent from all panels" note blames the panel
    # for a marker the panel actually contains.
    needed <- unique(c(needed, unlist(lapply(blocks, `[[`, "markers"))))
    avail   <- intersect(needed, names(rd$marker_cols))
    sc_need <- intersect(needed, names(rd$scatter_cols))
    tr <- transforms[[pn]] %||% make_transform("arcsinh", cofactor = cf)
    tmat <- vapply(avail, function(m) tr$fn(rd$exprs[, rd$marker_cols[[m]]], m),
                   numeric(nrow(rd$exprs)))
    colnames(tmat) <- avail
    if (length(sc_need)) {
      smat <- vapply(sc_need, function(k)
        log10(pmax(rd$exprs[, rd$scatter_cols[[k]]], 1)), numeric(nrow(rd$exprs)))
      colnames(smat) <- sc_need
      tmat <- cbind(tmat, smat)
      avail <- c(avail, sc_need)
      log_msg("  scatter channel(s) used as gates: ", paste(sc_need, collapse = ", "),
              " (log10 scale)")
    }
    # Pair channels (R/pair-gates.R): the projection across a two-marker line.
    # One cut on the CD45+ cells gets its direction here and is then cut like
    # a marker; one cut within a parent is filled in by derive_scoped_cuts().
    .pair_pp <- list()
    for (.k in names(.pairs)) {
      .ab <- .pairs[[.k]]$markers
      if (!all(.ab %in% colnames(tmat))) next
      if (is.na(.pair_scopes[[.k]])) {
        .pp <- pair_projection(tmat[, .ab[1]], tmat[, .ab[2]], g$masks$cd45_pos,
                               .pairs[[.k]]$sign)
        tmat <- cbind(tmat, .pp$values); avail <- c(avail, .k); .pair_pp[[.k]] <- .pp
      } else tmat <- cbind(tmat, NA_real_)
      colnames(tmat)[ncol(tmat)] <- .k
    }
    # Contour channels (R/contour-gates.R): each cell's contour level under the
    # declared cluster of a two-marker mixture. One fitted on the CD45+ cells
    # is fitted here; one within a parent by derive_scoped_cuts().
    .contour_fit <- list()
    for (.k in names(.contours)) {
      .ab <- .contours[[.k]]$markers
      if (!all(.ab %in% colnames(tmat))) next
      if (is.na(.contour_scopes[[.k]])) {
        .cf <- contour_fit(tmat[, .ab[1]], tmat[, .ab[2]], g$masks$cd45_pos, .contours[[.k]])
        tmat <- cbind(tmat, contour_levels(.cf, tmat[, .ab[1]], tmat[, .ab[2]]))
        avail <- c(avail, .k); .contour_fit[[.k]] <- .cf
      } else tmat <- cbind(tmat, NA_real_)
      colnames(tmat)[ncol(tmat)] <- .k
    }
    thr <- setNames(rep(NA_real_, length(avail)), avail)
    tdet <- list(); qdens <- list(); .valley_alt <- list(); .lowpeak_alt <- list()
    for (m in avail) {
      # A contour's cut is its declared level, not a density valley; like a
      # pair channel it is kept out of thresholds_used.csv (contour_cuts.csv
      # records the fit).
      if (is_contour_key(m)) {
        .cf <- .contour_fit[[m]]
        thr[[m]] <- if (isTRUE(.cf$ok)) .cf$level else NA_real_
        tdet[[m]] <- if (isTRUE(.cf$ok))
          list(threshold = .cf$level, needs_review = FALSE, source = "mixture_contour")
        else list(threshold = NA_real_, needs_review = TRUE, source = paste("none:", .cf$reason))
        next
      }
      # The control is gated to the same level as the sample it is a control
      # for. Taken one level looser it carries events -- dead cells, CD45
      # negatives -- that the sample's own distribution no longer contains, and
      # the reference is then not the comparison it claims to be.
      cx <- if (!is.null(ctrl_s) && ctrl_s != s && m %in% names(reads[[ctrl_s]]$marker_cols))
        tr$fn(reads[[ctrl_s]]$exprs[gates[[ctrl_s]]$masks$cd45_pos,
                                    reads[[ctrl_s]]$marker_cols[[m]]], m) else NULL
      .ov <- sample_override(cfg_ovr, s, m)
      if (!is.null(.ov)) .ovr_applied <- c(.ovr_applied, paste0(s, "\r", m))
      # An FMO, where one is declared for this marker and applies to this
      # sample, is the better reference: it is the same panel with one reagent
      # left out, so its distribution in this channel IS the negative population
      # under the spreading the real samples experience. An unstained tube
      # cannot show that, and a cut anchored to it sits too low. The arithmetic
      # is the same either way; only the reference and the recorded source
      # differ. See fmo.R.
      .kind <- "control_q995"
      .fs <- fmo_for_sample(.fmo_map, s, m, .fmo_group)
      if (!is.na(.fs) && !is.null(reads[[.fs]]) &&
          m %in% names(reads[[.fs]]$marker_cols)) {
        cx <- tr$fn(reads[[.fs]]$exprs[gates[[.fs]]$masks$cd45_pos,
                                       reads[[.fs]]$marker_cols[[m]]], m)
        # A minus-multiple tube is recorded under its own source string, because
        # its negative is narrower than a true FMO's and the resulting cut is
        # therefore permissive. The reader sees which control produced each
        # threshold in thresholds_used.csv rather than having to infer it.
        .ck <- .fmo_map$control_kind[.fmo_map$sample_id == .fs &
                                     .fmo_map$marker == m]
        .kind <- if (length(.ck) && identical(.ck[1], "minus_multiple"))
          "fmm_q995" else "fmo_q995"
      }
      # PLACE THE CUT ON THE CONTROL, AND CHECK THAT IT CAN BE ONE. A far
      # quantile of a control carrying a bright tail lands in the tail rather
      # than at the negative edge, and a tube that is brighter than the sample
      # in a channel it is supposed to lack is not a minus control at all. Both
      # were present in the minus-multiple data this was written against, and
      # both raise cuts and delete populations. See control_cut().
      .cc <- NULL
      if (!is.null(cx)) {
        .cc <- control_cut(cx, tmat[g$masks$cd45_pos, m])
        if (!is.na(.fs)) .fmo_used[[length(.fmo_used) + 1L]] <- data.frame(
          sample_id = s, marker = m,
          fmo_threshold = .cc$threshold,
          fmo_quantile_cut = .cc$quantile_cut,
          fmo_robust_cut = .cc$robust_cut,
          fmo_verdict = .cc$verdict,
          fmo_sample = .fs, stringsAsFactors = FALSE)
        if (!is.finite(.cc$threshold))
          .ctrl_refused[[length(.ctrl_refused) + 1L]] <- data.frame(
            sample_id = s, marker = m,
            control = if (!is.na(.fs)) .fs else (ctrl_s %||% NA_character_),
            reason = .cc$verdict, stringsAsFactors = FALSE)
      }
      .cc_ok <- !is.null(.cc) && is.finite(.cc$threshold)
      .rargs <- list(m, tmat[g$masks$cd45_pos, m], cfg_threshold(cfg_thr[[m]]),
                     if (.cc_ok) cx else NULL, override = .ov,
                     control_kind = .kind,
                     control_threshold = if (.cc_ok) .cc$threshold else NULL,
                     adaptive = isTRUE(opt$adaptive_gates),
                     fmo_sets_cut = isTRUE(opt$fmo_sets_cut),
                     tail = cfg_tail(cfg_thr[[m]]),
                     # zero signal on this marker's scale; scatter is
                     # log10 and strictly positive, so it has no floor
                     floor = if (m %in% names(rd$marker_cols)) tr$fn(0, m) else -Inf,
                     tail_gate = TRUE)
      # A lineage-defining cut tries the valley next to the negative mode; when
      # the deepest valley is another one, the choice is made after this loop,
      # once the cuts of the excluding markers exist: see valley_by_reference().
      rr <- do.call(resolve_threshold,
                    c(.rargs, list(prefer = if (m %in% .lowest_mk) "lowest" else "deepest")))
      if (m %in% .lowest_mk && identical(rr$source, "valley_low_peak")) {
        .rl <- do.call(resolve_threshold,
                       c(.rargs, list(prefer = "lowest", low_peak = FALSE)))
        if (is.finite(.rl$threshold) && .rl$threshold < rr$threshold)
          .lowpeak_alt[[m]] <- .rl
      }
      if (m %in% .lowest_mk && identical(rr$source, "valley")) {
        .rd <- do.call(resolve_threshold, c(.rargs, list(prefer = "deepest")))
        if (identical(.rd$source, "valley") && is.finite(.rd$threshold) &&
            abs(.rd$threshold - rr$threshold) > 1e-6)
          .valley_alt[[m]] <- .rd
      }
      # A pair channel: no valley gives the corner of its two markers' cuts,
      # resolved earlier in this loop (pair channels come last in avail). Its
      # values are standardised per sample, so it is not compared across
      # samples (peer cuts, drift, scale outliers): pair_cuts.csv records it.
      if (is_pair_key(m)) {
        .ab <- .pairs[[m]]$markers
        .tv <- function(z) if (z %in% names(thr)) thr[[z]] else NA_real_
        rr <- pair_fallback(rr, .pair_pp[[m]], .tv(.ab[1]), .tv(.ab[2]))
        thr[[m]] <- rr$threshold; tdet[[m]] <- rr
        next
      }
      thr[[m]] <- rr$threshold; tdet[[m]] <- rr
      qdens[[m]] <- tmat[g$masks$cd45_pos, m]
      thr_rows[[length(thr_rows) + 1L]] <- data.frame(
        sample_id = s, panel = pn, marker = m, threshold = rr$threshold,
        source = rr$source, needs_review = rr$needs_review,
        # The arcsinh cofactor this cut sits under; NA under logicle or no
        # transform, where the panel's derived cofactor was not applied, and
        # for a scatter channel, which is on log10.
        cofactor = if (!is.null(tr$cofactor_of) && m %in% names(rd$marker_cols))
          tr$cofactor_of(m) else NA_real_,
        # The cut the sample's own density implied, kept even where a control
        # replaced it, so the two remain comparable downstream.
        derived_threshold = rr$derived_threshold %||% NA_real_,
        derived_source = rr$derived_source %||% NA_character_,
        main_peak = unname((rr$main_peak %||% NA_real_)[1]),
        main_peak_sd = unname((rr$main_peak %||% c(NA_real_, NA_real_))[2]),
        # Carried on every row, but dropped again before the table is written
        # unless the run actually declares an override. Two all-NA columns are
        # still a change to a published file, and a run with no overrides must
        # produce the table it always produced.
        override_reason = rr$override_reason %||% NA_character_,
        override_by = rr$override_by %||% NA_character_,
        stringsAsFactors = FALSE)
    }
    # Two density minima on a lineage-defining marker: cells the configuration
    # excludes from every population positive for it decide which one
    # separates the negatives (see valley_by_reference()).
    for (m in names(.valley_alt)) {
      .ch <- valley_by_reference(m, tmat[g$masks$cd45_pos, , drop = FALSE], thr, spec,
                                 low = thr[[m]], deep = .valley_alt[[m]]$threshold)
      .pc <- function(z) if (is.finite(z)) paste0(round(100 * z, 1), "%") else "NA"
      if (identical(.ch$choice, "lowest")) {
        log_msg("  ", s, " / ", m, ": two density minima (", round(thr[[m]], 2), " and ",
                round(.ch$threshold, 2), " is lower); the lower one is kept: ",
                .pc(.ch$ref_above_low), " of ", .ch$n_reference, " cells positive for ",
                paste(.ch$from, collapse = " or "), " lie above it, against ",
                .pc(.ch$other_above_low), " of the other cells")
        next
      }
      .why <- if (is.finite(.ch$ref_above_low))
        paste0(.pc(.ch$ref_above_low), " of ", .ch$n_reference, " cells positive for ",
               paste(.ch$from, collapse = " or "), ", which the configuration excludes from ",
               "every population positive for ", m, ", lie above the lower one, against ",
               .pc(.ch$other_above_low), " of the other cells")
      else "no reference of cells known to be negative, so the deepest minimum is kept"
      log_msg("  ", s, " / ", m, ": two density minima, ", round(thr[[m]], 2), " and ",
              round(.ch$threshold, 2), "; the upper (deepest) one is taken: ", .why)
      .old <- thr[[m]]
      tdet[[m]] <- .valley_alt[[m]]
      tdet[[m]]$lower_valley <- .old
      thr[[m]] <- .ch$threshold
      .k <- which(vapply(thr_rows, function(r) identical(as.character(r$sample_id), s) &&
                           identical(as.character(r$marker), m), logical(1)))
      if (length(.k)) {
        .k <- max(.k)
        thr_rows[[.k]]$threshold <- .ch$threshold
        thr_rows[[.k]]$needs_review <- tdet[[m]]$needs_review %||% FALSE
      }
    }
    # A minimum below a weak bright population is kept only where that
    # population is the marker's own positives, not cells the configuration
    # excludes (see reference_share_above()).
    for (m in names(.lowpeak_alt)) {
      .alt <- .lowpeak_alt[[m]]
      .sh <- reference_share_above(m, tmat[g$masks$cd45_pos, , drop = FALSE], thr, spec,
                                   c(thr[[m]], .alt$threshold))
      if (is.null(.sh) || !all(is.finite(.sh)) || .sh[1] < .sh[2]) next
      log_msg("  ", s, " / ", m, ": the minimum below a weak bright population (",
              round(thr[[m]], 2), ") is not used: ", round(100 * .sh[1]), "% of the events ",
              "above it are cells the configuration excludes from every population ",
              "positive for ", m, ", against ", round(100 * .sh[2]), "% above ",
              round(.alt$threshold, 2), " (", .alt$source, "), which is taken")
      tdet[[m]] <- .alt
      thr[[m]] <- .alt$threshold
      .k <- which(vapply(thr_rows, function(r) identical(as.character(r$sample_id), s) &&
                           identical(as.character(r$marker), m), logical(1)))
      if (length(.k)) {
        .k <- max(.k)
        thr_rows[[.k]]$threshold <- .alt$threshold
        thr_rows[[.k]]$source <- .alt$source
        thr_rows[[.k]]$needs_review <- .alt$needs_review %||% FALSE
      }
    }
    # ION COUNTS: a cut with no density minimum is raised to the negative
    # limit that cells the configuration excludes from the positive
    # population show; see negative_reference_cut().
    if (identical(rd$platform, "mass")) {
      .xc <- tmat[g$masks$cd45_pos, , drop = FALSE]
      for (m in intersect(names(thr), colnames(.xc))) {
        .src <- as.character(tdet[[m]]$source %||% "")
        # Not a count_background cut: that rule found most of the parent above
        # the background limit, i.e. most cells carry the tag, and conjugates at
        # the top of a reference then decide the quantile (on an open marrow
        # file CD3 went from 10 counts to 6.51 and the T cells from 48% to 0.7%).
        if (is_derived_key(m) || !no_minimum(.src) || .src == "count_background") next
        .nr <- negative_reference_cut(m, .xc, thr, spec, current = thr[[m]])
        if (is.null(.nr) || !is.finite(.nr$threshold) || .nr$threshold <= thr[[m]]) next
        .pc <- function(z) paste0(round(100 * z), "%")
        if (!isTRUE(.nr$accepted)) {
          if (!(is.finite(.nr$ref_share_raised) && is.finite(.nr$ref_share_current) &&
                .nr$ref_share_raised < .nr$ref_share_current)) {
            log_msg("  ", s, " / ", m, ": no density minimum; cut kept at ", round(thr[[m]], 2),
                    " (", .src, "), not raised to ", round(.nr$threshold, 2), ", the 99.5th ",
                    "percentile of ", .nr$n, " cells positive for ",
                    paste(.nr$from, collapse = " or "), ": ", .pc(.nr$ref_share_raised),
                    " of the events above that would be such cells, against ",
                    .pc(.nr$ref_share_current), " above the current cut, so the top of ",
                    "the reference is cell conjugates carrying ", m, ", not negative cells")
          } else {
            log_msg("  ", s, " / ", m, ": no density minimum; cut kept at ", round(thr[[m]], 2),
                    " (", .src, "), not raised to ", round(.nr$threshold, 2), ", the 99.5th ",
                    "percentile of ", .nr$n, " cells positive for ",
                    paste(.nr$from, collapse = " or "), ": the events between the two cuts ",
                    "are ", .pc(.nr$ref_share_band), " such cells, against ",
                    .pc(.nr$ref_share_below), " below the current cut and ",
                    .pc(.nr$ref_share_raised), " above the raised one, so an estimated ",
                    .pc(if (is.finite(.nr$negative_frac_band)) .nr$negative_frac_band else 0), " of them are negatives and the ",
                    "raise would remove more positive cells than negative ones")
          }
          next
        }
        log_msg("  ", s, " / ", m, ": no density minimum; cut raised from ",
                round(thr[[m]], 2), " (", .src, ") to ", round(.nr$threshold, 2),
                ", the 99.5th percentile of ", .nr$n, " cells positive for ",
                paste(.nr$from, collapse = " or "), ", which the configuration excludes ",
                "from every population positive for ", m, " (", .pc(.nr$ref_share_raised),
                " of the events above it are such cells, against ",
                .pc(.nr$ref_share_current), " above the old cut; an estimated ",
                .pc(.nr$negative_frac_band), " of the events between the cuts are negatives)")
        .k <- which(vapply(thr_rows, function(r) identical(as.character(r$sample_id), s) &&
                             identical(as.character(r$marker), m), logical(1)))
        if (!length(.k)) next
        .k <- max(.k)
        thr_rows[[.k]]$derived_threshold <- thr[[m]]
        thr_rows[[.k]]$derived_source <- .src
        thr_rows[[.k]]$threshold <- .nr$threshold
        thr_rows[[.k]]$source <- "negative_reference"
        thr_rows[[.k]]$needs_review <- FALSE
        tdet[[m]]$derived_threshold <- thr[[m]]; tdet[[m]]$derived_source <- .src
        tdet[[m]]$threshold <- .nr$threshold; tdet[[m]]$source <- "negative_reference"
        tdet[[m]]$needs_review <- FALSE
        thr[[m]] <- .nr$threshold
      }
    }
    # Which cells the events removed at the margins were (see margin_events()).
    if (!is.null(rd$margin_removed) && nrow(rd$margin_removed) >= 20L) {
      for (m in intersect(.lowest_mk, intersect(names(thr), names(rd$marker_cols)))) {
        if (!is.finite(thr[[m]])) next
        .xr <- tr$fn(rd$margin_removed[, rd$marker_cols[[m]]], m)
        .pr <- mean(.xr > thr[[m]], na.rm = TRUE)
        .pk <- mean(tmat[, m] > thr[[m]], na.rm = TRUE)
        .margin_comp[[length(.margin_comp) + 1L]] <- data.frame(
          sample_id = s, marker = m, n_removed = rd$margin$n %||% nrow(rd$margin_removed),
          n_removed_examined = nrow(rd$margin_removed),
          pct_removed_positive = round(100 * .pr, 2), pct_kept_positive = round(100 * .pk, 2),
          enrichment = if (.pk > 0) round(.pr / .pk, 2) else NA_real_,
          stringsAsFactors = FALSE)
      }
    }
    hi <- derive_intermediate_bounds(tmat, thr, g$masks$cd45_pos, spec)
    # Cuts a population places within its parent, derived on the parent's
    # events by the same rule as the CD45+ ones. Controls are not used here:
    # they are gated to CD45+, which is not the parent these cuts describe.
    .floors <- vapply(stats::setNames(colnames(tmat), colnames(tmat)), function(k)
      if (k %in% names(rd$marker_cols)) tr$fn(0, k) else -Inf, numeric(1))
    .sc <- .scope_sample(s, pn, tmat, thr, tdet, g$masks$cd45_pos, hi, .floors,
                         .pair_pp, .contour_fit)
    tmat <- .sc$tmat
    sp <- score_populations(tmat, thr, g$masks$cd45_pos, spec, hi_thr = hi,
                            scoped = .sc$scoped)
    .pair_rows <- c(.pair_rows, .sc$pair_rows)
    .contour_rows <- c(.contour_rows, .contour_inside(.sc$contour_rows, sp$masks, tmat))
    .scoped_rows <- c(.scoped_rows, .sc$scoped_rows)
    pops[[s]] <- list(scored = sp, thresholds = thr, hi_thresholds = hi,
                      details = tdet, tmat = tmat, scoped = .sc$scoped, pairs = .sc$pair_pp,
                      contours = .sc$contour_fit, floors = .floors)
    qc_recon[[s]] <- list(sample_id = s, thresholds = tdet, marker_densities = qdens)

    # ---- release the raw expression matrix -----------------------------------
    #
    # THE PEAK THIS FLATTENS. Until here, every sample held TWO full matrices at
    # once: the raw `exprs` read from the file, and the transformed `tmat` just
    # derived from it. Both are events x channels doubles, so at 300,000 events
    # the pair costs roughly 60-70 MB per sample, and the loop accumulates them
    # for all 25 -- which is precisely where an uncapped run gets OOM-killed
    # (exit 137 at STEP 4, no message, because the kernel does not send one).
    #
    # `tmat` is genuinely needed downstream: it is what the embedding, the MFI
    # tables and the marker-state tests read. `exprs` is not -- after this line
    # nothing reads it, which save_session()'s existing keep_exprs = FALSE
    # default already asserted. Dropping it here rather than at the end of the
    # loop is the whole point: releasing it at the end would be after the peak,
    # not before it.
    #
    # THREE EXCEPTIONS, all required for correctness rather than tidiness:
    #   - an unstained control is still read by LATER samples in this panel, as
    #     the reference for unimodal markers (see resolve_threshold above), so
    #     its matrix must outlive its own iteration;
    #   - so is every FMO named in `fmo_for`: freeing it here left later samples
    #     an empty control, and every FMO after the first sample of the loop
    #     was refused as "too few control events", so the cut depended on the
    #     order of the files;
    #   - --keep-exprs asks for these matrices in session_state.RData.
    reads[[s]]$margin_removed <- NULL
    if (!isTRUE(opt$keep_exprs) && !identical(s, ctrl_s) &&
        !(s %in% (.fmo_map$sample_id %||% character(0)))) {
      reads[[s]]$exprs <- NULL
      rd <- NULL
    }
  }
  if (length(.margin_comp)) {
    .mc <- do.call(rbind, .margin_comp)
    write.csv(.mc, out_file(opt$outdir, "margin_composition.csv"), row.names = FALSE)
    log_msg("wrote margin_composition.csv (the events removed at the margins, by marker)")
    # Warned at more than twice the kept share and at least 5% of the removed
    # events. On an open bone-marrow set, before events saturated only in
    # scatter were kept, 26% of the removed events were CD41+ against 3.9% of
    # the kept (6.7-fold, megakaryocytes in a study of them); on an open ICS
    # set the removed events hold fewer CD3+ events than the kept (0.2-0.3).
    # Fewer than 20 removed events (the detection limit used for counts) are
    # not examined.
    .mb <- .mc[is.finite(.mc$enrichment) & .mc$enrichment > 2 &
                 .mc$pct_removed_positive >= 5, , drop = FALSE]
    if (nrow(.mb)) {
      log_msg("WARNING the events removed as saturated are not a random subset: ",
              "markers positive more than twice as often among them as among the kept ",
              "events. Populations positive for these markers are under-counted:")
      for (i in seq_len(min(nrow(.mb), 12L)))
        log_msg("    ", .mb$sample_id[i], " / ", .mb$marker[i], ": ",
                .mb$pct_removed_positive[i], "% of ", .mb$n_removed[i], " removed against ",
                .mb$pct_kept_positive[i], "% of kept",
                {.pu <- populations_using_cut(spec, .mb$marker[i])
                 if (length(.pu)) paste0(" (", paste(utils::head(.pu, 4), collapse = ", "), ")")
                 else ""})
      if (nrow(.mb) > 12L) log_msg("    ... and ", nrow(.mb) - 12L, " more")
    }
  }
  # Most often the files name their dyes and not their markers. Nothing after
  # this step has anything to work on.
  if (length(spec) && length(pops) &&
      !any(vapply(pops, function(p) length(p$scored$masks) > 0L, logical(1))))
    stop("no population could be scored: each one needs a marker these files do not ",
         "have. They call their channels: ",
         paste(unique(unlist(lapply(fpr$panels, `[[`, "markers"))), collapse = ", "),
         ". Use these names in the configuration, or export the files with marker ",
         "names. --explore-only clusters the cells without a configuration",
         call. = FALSE)
  # Score a sample again after its cuts changed: the cuts, pairs and contours
  # found within parents are derived again (with `peer`, the within-parent cuts
  # set from the other samples), and its rows in thresholds_within_parents.csv,
  # pair_cuts.csv and contour_cuts.csv replace the old ones where they stood.
  .rescore_sample <- function(s, peer = NULL) {
    P <- pops[[s]]; cd45 <- gates[[s]]$masks$cd45_pos
    pn <- fpr$assignment[[s]]
    # what was found within the old parents goes, so a parent now too small
    # leaves no fit behind
    .within <- c(names(.pair_scopes)[!is.na(unlist(.pair_scopes))],
                 names(.contour_scopes)[!is.na(unlist(.contour_scopes))])
    .within <- intersect(.within, colnames(P$tmat))
    P$tmat[, .within] <- NA_real_
    P$pairs <- P$pairs[setdiff(names(P$pairs), .within)]
    P$contours <- P$contours[setdiff(names(P$contours), .within)]
    hi <- derive_intermediate_bounds(P$tmat, P$thresholds, cd45, spec)
    .sc <- .scope_sample(s, pn, P$tmat, P$thresholds, P$details, cd45, hi, P$floors,
                         P$pairs, P$contours, peer = peer)
    sp <- score_populations(.sc$tmat, P$thresholds, cd45, spec,
                            hi_thr = hi, scoped = .sc$scoped)
    # the sample's rows are replaced where they stood
    .swap <- function(rows, new) {
      is_s <- vapply(rows, function(r) identical(r$sample_id, s), logical(1))
      if (!any(is_s)) return(c(rows, new))
      i <- seq_along(rows); first <- which(is_s)[1]
      c(rows[i < first], new, rows[i > first & !is_s])
    }
    .pair_rows <<- .swap(.pair_rows, .sc$pair_rows)
    .contour_rows <<- .swap(.contour_rows,
                           .contour_inside(.sc$contour_rows, sp$masks, .sc$tmat))
    .scoped_rows <<- .swap(.scoped_rows, .sc$scoped_rows)
    pops[[s]]$scored <<- sp
    pops[[s]]$hi_thresholds <<- hi
    pops[[s]]$tmat <<- .sc$tmat
    pops[[s]]$scoped <<- .sc$scoped
    pops[[s]]$pairs <<- .sc$pair_pp
    pops[[s]]$contours <<- .sc$contour_fit
    pops[[s]]$peer <<- peer
    invisible(NULL)
  }
  # ---- --peer-cuts: population cuts the sample could not measure -------------
  # A cut the sample's own density could not support is replaced by what the
  # other samples' cuts say, and the sample is scored again. See
  # peer_cut_replacements() in gate-autofix.R. --auto-fix-gates implies it.
  if ((isTRUE(opt$peer_cuts) || isTRUE(opt$auto_fix_gates)) && length(thr_rows)) {
    .thr_df <- do.call(rbind, thr_rows)
    # Peers are the cohort's samples. A control tube's cuts describe a
    # different experiment, and as a peer they would move the median that a
    # sample's unsupported cut is replaced by.
    .thr_df <- .thr_df[!.thr_df$sample_id %in% declared_controls(smap), , drop = FALSE]
    # Peers are the samples of the same tissue, across groups and conditions:
    # autofluorescence and the negative populations differ between tissues,
    # while samples that are compared with each other need the same cut.
    # See peer_cut_replacements().
    .tcol <- opt[["tissue_column", exact = TRUE]] %||% "tissue"
    .peer_grp <- sample_tissues(smap, .tcol)
    if (!is.null(.peer_grp)) {
      log_msg("--peer-cuts: peers are taken within each tissue ('", .tcol, "': ",
              paste(sort(unique(.peer_grp)), collapse = ", "), ")")
    } else if (!is.null(opt[["tissue_column", exact = TRUE]])) {
      log_msg("NOTE --peer-cuts: --tissue-column '", .tcol, "' is not in the sample ",
              "sheet, so all samples are peers")
    }
    .thr_df$group <- if (!is.null(.peer_grp)) unname(.peer_grp[as.character(.thr_df$sample_id)])
                     else NA_character_
    .rep <- if (nrow(.thr_df)) peer_cut_replacements(.thr_df) else NULL
    if (!is.null(.rep)) {
      # Keyed on thr_rows itself, not on .thr_df: the controls were taken out of
      # .thr_df, so its positions are not thr_rows' wherever a control row came
      # first, and the replacement was written onto another sample's row.
      .row_of <- thr_row_index(thr_rows)
      for (r in seq_len(nrow(.rep))) {
        s <- .rep$sample_id[r]; m <- .rep$marker[r]; k <- .row_of[[paste(s, m, sep = "\r")]]
        thr_rows[[k]]$derived_threshold <- thr_rows[[k]]$threshold
        thr_rows[[k]]$derived_source <- thr_rows[[k]]$source
        thr_rows[[k]]$threshold <- .rep$threshold[r]
        thr_rows[[k]]$source <- "peer_median"
        pops[[s]]$thresholds[[m]] <- .rep$threshold[r]
        pops[[s]]$details[[m]]$threshold <- .rep$threshold[r]
        pops[[s]]$details[[m]]$source <- "peer_median"
        qc_recon[[s]]$thresholds[[m]] <- pops[[s]]$details[[m]]
      }
      # The parents these cuts gate have changed, so the cuts, pairs and
      # contours found within them are derived again on the new parents, and
      # the sample's rows in thresholds_within_parents.csv, pair_cuts.csv and
      # contour_cuts.csv are replaced.
      for (s in unique(.rep$sample_id)) .rescore_sample(s)
      .padj <- do.call(rbind, lapply(seq_len(nrow(.rep)), function(r)
        gate_adjustment_row(.rep$sample_id[r], "population cut", .rep$marker[r],
                            .rep$old_source[r], .rep$old_threshold[r],
                            sprintf("replaced by %.3f", .rep$threshold[r]),
                            .rep$reason[r], NA_real_, NA_real_)))
      .gadj <- if (!is.null(.gadj) && nrow(.gadj)) rbind(.gadj, .padj) else .padj
      write.csv(.gadj, out_file(opt$outdir, "gate_adjustments.csv"), row.names = FALSE)
      log_msg("--peer-cuts: ", nrow(.rep), " population cut(s) in ",
              length(unique(.rep$sample_id)), " sample(s) replaced from the other ",
              "samples' cuts (gate_adjustments.csv):")
      for (r in seq_len(nrow(.rep)))
        log_msg("    ", .rep$sample_id[r], " / ", .rep$marker[r], ": ",
                round(.rep$old_threshold[r], 3), " (", .rep$old_source[r], ") -> ",
                round(.rep$threshold[r], 3))
    }
    # Cuts within parents, once the parents themselves are final: a sample
    # with no minimum where most of its panel found one takes the median of
    # those minima. See peer_scoped_replacements().
    .sr_df <- if (length(.scoped_rows)) do.call(rbind, lapply(.scoped_rows, function(r)
      r[, c("sample_id", "panel", "marker", "within", "threshold", "source", "needs_review")]))
    if (!is.null(.sr_df)) {
      .sr_df <- .sr_df[!.sr_df$sample_id %in% declared_controls(smap), , drop = FALSE]
      .sr_df$group <- if (!is.null(.peer_grp) && nrow(.sr_df))
        unname(.peer_grp[as.character(.sr_df$sample_id)]) else rep(NA_character_, nrow(.sr_df))
    }
    .srep <- if (!is.null(.sr_df) && nrow(.sr_df)) peer_scoped_replacements(.sr_df) else NULL
    if (!is.null(.srep)) {
      for (s in unique(.srep$sample_id)) {
        .ps <- .srep[.srep$sample_id == s, , drop = FALSE]
        .peer <- list()
        for (r in seq_len(nrow(.ps))) .peer[[.ps$within[r]]][[.ps$marker[r]]] <- .ps$threshold[r]
        .rescore_sample(s, peer = .peer)
      }
      .padj <- do.call(rbind, lapply(seq_len(nrow(.srep)), function(r)
        gate_adjustment_row(.srep$sample_id[r], paste("cut within", .srep$within[r]),
                            .srep$marker[r], .srep$old_source[r], .srep$old_threshold[r],
                            sprintf("replaced by %.3f", .srep$threshold[r]),
                            .srep$reason[r], NA_real_, NA_real_)))
      .gadj <- if (!is.null(.gadj) && nrow(.gadj)) rbind(.gadj, .padj) else .padj
      write.csv(.gadj, out_file(opt$outdir, "gate_adjustments.csv"), row.names = FALSE)
      log_msg("--peer-cuts: ", nrow(.srep), " cut(s) within parents in ",
              length(unique(.srep$sample_id)), " sample(s) replaced by the median of the ",
              "minima the other samples found within the same parent (gate_adjustments.csv):")
      for (r in seq_len(nrow(.srep)))
        log_msg("    ", .srep$sample_id[r], " / ", .srep$marker[r], " within ",
                .srep$within[r], ": ", round(.srep$old_threshold[r], 3), " (",
                .srep$old_source[r], ") -> ", round(.srep$threshold[r], 3))
    }
  }

  # ---- unstimulated background wells (R/background.R) -----------------------
  # Each functional-block marker cut within a parent is set, in the wells that
  # name a background and in the background well itself, at the 99.9th
  # percentile of the same parent in the background well. The background well
  # is scored first, as it stands; then every well of its set is scored again
  # with those cuts.
  if (length(.bmap)) {
    .fmk <- unique(unlist(lapply(blocks, `[[`, "markers")))
    .bg_cuts <- list()
    for (b in unique(.bmap)) {
      if (is.null(pops[[b]])) next
      .bg_cuts[[b]] <- background_cuts(pops[[b]]$tmat, pops[[b]]$scored$masks, spec, .fmk)
      .nb <- sum(lengths(.bg_cuts[[b]]))
      log_msg("background well ", b, ": ", .nb, " functional cut(s) within ",
              length(.bg_cuts[[b]]), " parent(s) set at its 99.9th percentile, for ",
              sum(.bmap == b), " well(s): ", paste(names(.bmap)[.bmap == b], collapse = ", "))
      if (!.nb)
        log_msg("  WARNING no cut could be set: no functional-block marker is cut within a ",
                "parent of at least 1,000 events in ", b)
    }
    for (s in names(.bmap)) {
      .bc <- .bg_cuts[[.bmap[[s]]]]
      if (!length(.bc) || is.null(pops[[s]])) next
      P <- pops[[s]]; cd45 <- gates[[s]]$masks$cd45_pos; pn <- fpr$assignment[[s]]
      hi <- derive_intermediate_bounds(P$tmat, P$thresholds, cd45, spec)
      .sc <- .scope_sample(s, pn, P$tmat, P$thresholds, P$details, cd45, hi, P$floors,
                           P$pairs, P$contours, bg = .bc, peer = P$peer)
      sp <- score_populations(.sc$tmat, P$thresholds, cd45, spec, hi_thr = hi,
                              scoped = .sc$scoped)
      .is_s <- vapply(.scoped_rows, function(r) identical(r$sample_id, s), logical(1))
      .first <- which(.is_s)[1]
      if (is.na(.first)) .scoped_rows <- c(.scoped_rows, .sc$scoped_rows) else {
        .i <- seq_along(.scoped_rows)
        .scoped_rows <- c(.scoped_rows[.i < .first], .sc$scoped_rows,
                          .scoped_rows[.i > .first & !.is_s])
      }
      pops[[s]]$scored <- sp; pops[[s]]$hi_thresholds <- hi
      pops[[s]]$tmat <- .sc$tmat; pops[[s]]$scoped <- .sc$scoped
    }
  }

  # ---- did each lineage marker stain? ----------------------------------------
  # A marker with no positive cells in a sample, whose cut had to come from
  # outside that sample's own density, is flagged and its cut marked for
  # review. Nothing is removed: a failed stain and a sample with almost none of
  # those cells look the same, so the user decides. See lineage_staining_check().
  .lst <- tryCatch(lineage_staining_check(pops, gates, spec, controls = declared_controls(smap),
                                                panel = unlist(fpr$assignment)),
                   error = function(e) NULL)
  if (!is.null(.lst)) {
    write.csv(.lst, out_file(opt$outdir, "lineage_staining.csv"), row.names = FALSE)
    .bad <- .lst[.lst$suspect_failed_stain, , drop = FALSE]
    if (nrow(.bad)) {
      log_msg("WARNING ", nrow(.bad), " sample x marker stain(s) show almost no cells above ",
              "the panel's reference cut, and their own cut had no density minimum or one ",
              "far below the panel's (lineage_staining.csv). Their populations are reported ",
              "as measured; check the gating pages and leave the sample out if the stain failed:")
      for (r in seq_len(nrow(.bad)))
        log_msg("    ", .bad$sample_id[r], " / ", .bad$marker[r], ": ",
                signif(.bad$pct_above_reference[r], 3), "% above the panel's reference cut ",
                .bad$reference_cut[r], ", cohort median ", signif(.bad$cohort_median_pct[r], 3),
                "% (own cut: ", .bad$cut_source[r], ")")
      for (r in seq_len(nrow(.bad))) {
        kk <- thr_row_index(thr_rows)[[paste(.bad$sample_id[r], .bad$marker[r], sep = "\r")]]
        if (!is.null(kk)) thr_rows[[kk]]$needs_review <- TRUE
      }
    }
    .cs_all <- attr(spec, "cut_scope") %||% list()
    .none <- markers_positive_nowhere(.lst, controls = declared_controls(smap),
      n_cd45 = vapply(gates, function(g) sum(g$masks$cd45_pos %||% FALSE), numeric(1)),
      lod_events = opt$lod_events %||% 20L,
      markers = unique(unlist(lapply(names(spec), function(P) {
        d <- spec[[P]]
        names(d)[vapply(names(d), function(k) identical(d[[k]], "above") &&
                          is.na(.cs_all[[P]][[k]] %||% NA_character_), logical(1))]
      }))))
    for (r in seq_len(nrow(.none)))
      log_msg("WARNING ", .none$marker[r], " is above its cut in fewer than ",
              opt$lod_events %||% 20L, " events (at most ", .none$max_pct[r],
              "% of CD45+) in every sample (", .none$n_samples[r], "), and every population that needs it ",
              "above its cut is nearly empty. Either no cell in this run carries it, or its ",
              "cut lies above the stained cells (cuts: ", .none$sources[r], "). Check its ",
              "gating page; a thresholds: entry or a control sets the cut")
  }

  # ---- events positive for lineages the configuration keeps apart -----------
  # Conjugates, missed doublets or unresolved autofluorescent cells; they enter
  # several definitions at once. Counted, not removed. See lineage_conflicts().
  # Warned above 2% of CD45+: on the open data sets, pairs of measured cuts
  # gave at most 0.62% where nothing was wrong, and 2.7-4.7% where conjugates
  # or a donor's CD66 background were found.
  .lcf <- tryCatch(lineage_conflicts(pops, gates, spec,
                                     saturated = lapply(reads, function(r) {
                                       z <- r$scatter_saturated
                                       if (is.null(z)) NULL else z$fsc | z$ssc
                                     })),
                   error = function(e) { log_msg("NOTE lineage_conflicts.csv not written: ",
                                                 conditionMessage(e)); NULL })
  if (!is.null(.lcf) && nrow(.lcf)) {
    write.csv(.lcf, out_file(opt$outdir, "lineage_conflicts.csv"), row.names = FALSE)
    .lcs <- .lcf[!.lcf$sample_id %in% declared_controls(smap), , drop = FALSE]
    .lw <- .lcs[is.finite(.lcs$pct_two_plus_measured) & .lcs$pct_two_plus_measured > 2, ,
                drop = FALSE]
    .ln <- .lcs[.lcs$pct_two_plus > 2 & !.lcs$sample_id %in% .lw$sample_id &
                  nzchar(.lcs$cuts_not_measured), , drop = FALSE]
    if (nrow(.ln))
      log_msg("NOTE ", nrow(.ln), " sample(s) have more than 2% of CD45+ events above the ",
              "cuts of two markers that the configuration keeps apart, but over pairs with ",
              "a cut placed without a density minimum (", paste(unique(unlist(strsplit(
                .ln$cuts_not_measured, ", "))), collapse = ", "), "): such a cut can lie in ",
              "the negatives' tail, and those events are then in no population ",
              "(lineage_conflicts.csv)")
    if (nrow(.lw)) {
      log_msg("WARNING ", nrow(.lw), " sample(s) have more than 2% of CD45+ events above ",
              "the cuts, at density minima, of two markers that the configuration keeps apart ",
              "(lineage_conflicts.csv), so no population holds them. They are cell ",
              "conjugates, doublets the singlet gate missed, large autofluorescent cells, ",
              "or a cell type the configuration does not define (CD3+ NK1.1+ NKT cells, ",
              "for instance):")
      for (r in seq_len(nrow(.lw)))
        log_msg("    ", .lw$sample_id[r], ": ", .lw$pct_two_plus_measured[r], "% (all pairs: ",
                .lw$pct_two_plus[r], "%; three or more: ",
                .lw$pct_three_plus[r], "%; most often ", .lw$top_pair[r], ", ",
                .lw$pct_top_pair[r], "%",
                if (is.finite(.lw$pct_scatter_saturated[r]))
                  paste0("; ", .lw$pct_scatter_saturated[r], "% saturated in scatter") else "",
                ")")
    }
  }

  # ---- does a population hold cells another lineage claims? ------------------
  # Descriptive: the lineage markers of competing definitions read inside each
  # population, with a density-minimum test. See population_purity().
  .pur <- tryCatch(population_purity(pops, spec, controls = declared_controls(smap)),
                   error = function(e) { log_msg("NOTE population_purity.csv not written: ",
                                                 conditionMessage(e)); NULL })
  if (!is.null(.pur) && nrow(.pur)) {
    write.csv(.pur, out_file(opt$outdir, "population_purity.csv"), row.names = FALSE)
    .ps <- .pur[!.pur$is_control & !is.na(.pur$valley_inside), , drop = FALSE]
    .pv <- if (nrow(.ps)) stats::aggregate(valley_inside ~ population + marker, .ps, mean) else .ps
    .pv <- .pv[.pv$valley_inside >= 0.5, , drop = FALSE]
    log_msg("wrote population_purity.csv (", length(unique(paste(.pur$population, .pur$marker))),
            " population x marker pairs read; ", nrow(.pv), " with a density minimum inside ",
            "the population in at least half the samples",
            if (nrow(.pv)) paste0(": ", paste0(.pv$population, " / ", .pv$marker, collapse = "; "))
            else "", ")")
  }

  # ---- the cells no definition describes -------------------------------------
  .unl <- tryCatch(unlabelled_cells_table(pops, gates), error = function(e) NULL)
  if (!is.null(.unl) && nrow(.unl)) {
    write.csv(.unl, out_file(opt$outdir, "unlabelled_cells.csv"), row.names = FALSE)
    .us <- .unl[!.unl$sample_id %in% declared_controls(smap), , drop = FALSE]
    .mp <- stats::median(.us$pct_unlabelled, na.rm = TRUE)
    .mr <- stats::median(.us$ssc_ratio, na.rm = TRUE)
    if (is.finite(.mp) && .mp >= 20 && is.finite(.mr) && .mr >= 2)
      log_msg("WARNING a median ", signif(.mp, 3), "% of CD45+ cells match no definition, ",
              "and their side scatter is ", signif(.mr, 2), "x the labelled cells' ",
              "(unlabelled_cells.csv): granulocytes, most likely. They stay in the CD45+ ",
              "denominator; consider a granulocyte definition (SSC-A above, CD16 where present)")
  }

  # ---- definitions that overlap without being nested --------------------------
  # See assign_single_labels(): a pair with a declared common ancestor is two
  # subsets of one lineage cutting across each other (cross_cut); a pair
  # without one is two lineages claiming the same cells (competing), labelled
  # by --overlap-label.
  .ovl <- do.call(rbind, lapply(names(pops), function(s) {
    o <- pops[[s]]$scored$overlaps
    if (is.null(o) || !nrow(o)) return(NULL)
    cbind(sample_id = s, o, stringsAsFactors = FALSE)
  }))
  if (!is.null(.ovl) && nrow(.ovl)) {
    write.csv(.ovl, out_file(opt$outdir, "definition_overlaps.csv"), row.names = FALSE)
    .ovs <- .ovl[!.ovl$sample_id %in% declared_controls(smap), , drop = FALSE]
    .agg <- if (nrow(.ovs)) stats::aggregate(pct_of_parent ~ definition_a + definition_b + kind,
                                             data = .ovs, FUN = stats::median) else .ovs
    .agg <- .agg[.agg$pct_of_parent >= 1, , drop = FALSE]
    .cmp <- .agg[.agg$kind == "competing", , drop = FALSE]
    .cut <- .agg[.agg$kind == "cross_cut", , drop = FALSE]
    if (nrow(.cmp)) {
      log_msg("WARNING ", nrow(.cmp), " pair(s) of definitions with no declared population ",
              "contained in both match the same cells (median share of CD45+ >= 1%; ",
              "definition_overlaps.csv): two lineages claim those cells. ",
              if (isTRUE(opt$ambiguous_label)) "They are labelled 'Several definitions' (--ambiguous-label)."
              else if (identical(opt$overlap_label, "conditions"))
                "Each takes the definition with more conditions (--overlap-label conditions)."
              else "They are labelled 'Several definitions' (overlap_resolution.csv).",
              " A definition probably lacks a condition; if the two are subsets of one ",
              "lineage, declare that lineage, or name one in the other's cuts_across:, ",
              "and they are treated as cross-cutting subsets:")
      for (r in seq_len(nrow(.cmp)))
        log_msg("    ", .cmp$definition_a[r], " & ", .cmp$definition_b[r], ": median ",
                signif(.cmp$pct_of_parent[r], 3), "% of CD45+")
    }
    if (nrow(.cut))
      log_msg("NOTE ", nrow(.cut), " pair(s) of subsets of one lineage cut across each other ",
              "(median share of CD45+ >= 1%; definition_overlaps.csv, kind cross_cut). ",
              if (isTRUE(opt$ambiguous_label)) "Their shared cells are labelled 'Several definitions' (--ambiguous-label). "
              else "Their shared cells take the definition with more conditions. ",
              "Give a subset `label: false` to keep it out of the single label: ",
              paste0(.cut$definition_a, " & ", .cut$definition_b, " (",
                     signif(.cut$pct_of_parent, 3), "%)", collapse = "; "))
  }
  .ovr <- do.call(rbind, lapply(names(pops), function(s) {
    o <- pops[[s]]$scored$overlap_resolution
    if (is.null(o) || !nrow(o)) return(NULL)
    cbind(sample_id = s, o, stringsAsFactors = FALSE)
  }))
  if (!is.null(.ovr) && nrow(.ovr))
    write.csv(.ovr, out_file(opt$outdir, "overlap_resolution.csv"), row.names = FALSE)

  if (isTRUE(opt$export_cell_labels))
    tryCatch({
      .n <- write_cell_labels(pops, gates, reads, out_file(opt$outdir, "cell_labels.csv.gz"))
      log_msg("wrote cell_labels.csv.gz (", .n, " CD45+ events: file_event, exclusive ",
              "label and one 0/1 column per population)")
    }, error = function(e) log_msg("  WARNING cell labels not written: ", conditionMessage(e)))

  # The controls held back above are released now that every sample that could
  # reference them has been scored.
  if (!isTRUE(opt$keep_exprs))
    for (.cs in c(unlist(ctrl_by_panel), unique(.fmo_map$sample_id)))
      if (!is.null(.cs) && !is.null(reads[[.cs]])) reads[[.cs]]$exprs <- NULL
  .tr_lab <- unique(vapply(transforms, function(t) t$label %||% "transformed intensity", ""))
  fig_gating_qc(qc_recon, out_file(opt$outdir, "gating_qc.png"),
                x_label = if (length(.tr_lab) == 1L) .tr_lab else "transformed intensity")

  if (!is.null(opt$write_config)) {
    # Every sample's cut summarised per marker, not the first sample's cut: a
    # value under thresholds: would fix that cut for every sample next run.
    .d <- do.call(rbind, lapply(names(pops), function(s)
      do.call(rbind, lapply(names(pops[[s]]$details), function(m) {
        d <- pops[[s]]$details[[m]]
        data.frame(marker = m, threshold = d$threshold, source = d$source,
                   needs_review = isTRUE(d$needs_review), stringsAsFactors = FALSE)
      }))))
    derived <- if (is.null(.d)) list() else lapply(split(.d, .d$marker), function(x) {
      t <- x$threshold[is.finite(x$threshold)]
      list(median = if (length(t)) round(stats::median(t), 4) else NA_real_,
           range = if (length(t)) round(range(t), 4) else NA_real_,
           n_samples = nrow(x),
           sources = as.list(table(x$source)),
           n_needs_review = sum(x$needs_review))
    })
    write_config(opt$write_config, derived, cofactors, spec, blocks,
                 colors = fcs_colors(), transform_method = opt$transform %||% "arcsinh")
    # Writing the config is where this run ends by design; without this the
    # on.exit manifest writer records a successful run as "failed".
    .finished_ok <- TRUE
    return(invisible(NULL))
  }

  # ---- gate placement uncertainty -------------------------------------------
  # Placed here because it needs the transformed matrices and the parent masks,
  # which are at their most available immediately after scoring.
  #
  # IT READS AND WRITES NOTHING BACK. `pops`, `thr_rows` and every threshold
  # already derived are untouched, so a run with this enabled and a run without
  # produce identical frequencies, MFIs and p-values. What it adds is a second
  # number beside each of them.
  #
  # ITS RNG IS BORROWED, NOT SPENT. run_gate_uncertainty() saves .Random.seed and
  # puts it back, for the reason spelled out at run_unsupervised_clusters(): this
  # function seeds once at the top and STEP 6's cell selection draws from that one
  # stream, so a step that consumed draws here would change which cells are
  # embedded and quietly redraw every UMAP in the run.
  # ---- what excluding the flagged intervals would cost ----------------------
  # The quantity that turns a QC flag into a decision. Computed only when the
  # events are still present: with --drop-unstable-events they are already gone
  # and the difference is zero by construction, and after --peacoqc the flags no
  # longer line up with the remaining events.
  if (!is.null(.aqc) && !is.null(.aqc$flagged) &&
      !isTRUE(opt$drop_unstable_events) && !isTRUE(opt$peacoqc)) {
    .imp <- list()
    for (s in names(.aqc$flagged)) {
      fl <- .aqc$flagged[[s]]
      P <- pops[[s]]; g <- gates[[s]]
      if (is.null(P$tmat) || is.null(g) || is.null(fl)) next
      if (length(fl) != nrow(P$tmat) || !any(fl)) next
      d <- tryCatch(frequency_delta_if_cleaned(P$tmat, P$thresholds,
                                               g$masks$cd45_pos, spec, !fl,
                                               scoped = P$scoped),
                    error = function(e) NULL)
      if (is.null(d)) next
      d$sample_id <- s
      .imp[[length(.imp) + 1L]] <- d
    }
    if (length(.imp)) {
      .imp <- do.call(rbind, .imp)
      write.csv(.imp, out_file(opt$outdir, "acquisition_qc_impact.csv"),
                row.names = FALSE)
      .worst <- max(abs(.imp$pct_delta_if_cleaned), na.rm = TRUE)
      log_msg("wrote acquisition_qc_impact.csv (largest movement if the flagged ",
              "intervals were excluded: ", round(.worst, 3), " percentage ",
              "points). Compare against that population's u_pct_points before ",
              "deciding the file needs re-acquiring")
    }
  }

  # ---- counts written before the forked steps (todo O33, part 3) ----------
  # From STEP 4b on, the pipeline forks workers, and a forked R worker copies
  # the parent's heap once its garbage collector runs (see memory_safe_cores()).
  # A container memory limit then kills the whole run, which no tryCatch can
  # catch: on an open spectral data set of 17 files every step before 4b had
  # finished and nothing was on disk. The counts and percentages are final
  # here, so they are written now under a .partial name, and replaced by the
  # full tables at STEP 7, which also deletes the partial files. A partial file
  # left in an output folder means the run stopped after STEP 4; the manifest
  # says how. The table is built by .core_freq() in both places.
  .core_freq <- function() do.call(rbind, lapply(names(pops), function(s) {
    m <- pops[[s]]$scored$masks; par <- sum(gates[[s]]$masks$cd45_pos)
    if (!length(m)) return(NULL)
    out <- data.frame(sample_id = s, panel = fpr$assignment[[s]], population = names(m),
               count = vapply(m, sum, integer(1)),
               pct_of_cd45_pos = 100 * vapply(m, sum, integer(1)) / max(1L, par),
               is_control = isTRUE(verdicts[[s]]$is_control),
               qc_status = verdicts[[s]]$qc_status %||% "pass",
               row.names = NULL, stringsAsFactors = FALSE)

    # "Other CD45+" AS A ROW, under --other.
    #
    # It is the CD45+ cells no definition in the specification matched, and it
    # is the direct measure of how much of the data the spec does not describe.
    # Left out, the frequency table and every figure built on it -- the
    # population marker heatmap, the cohort composition heatmap -- show only the
    # declared populations, and a specification covering a fifth of the parent
    # looks indistinguishable from one covering all of it.
    #
    # The flag previously promised never to touch tables, and that promise is
    # why the leftover was invisible in exactly the figures a reader uses to
    # judge coverage. Under --other it is now a row like any other; without the
    # flag nothing changes.
    #
    # The union, not the sum: population masks overlap by design, because a cell
    # labelled "CD4 T cells" is also inside "T cells". Summing the counts would
    # double-count it and make the leftover look smaller than it is.
    if (isTRUE(opt$include_other)) {
      covered <- Reduce(`|`, m)
      oth <- gates[[s]]$masks$cd45_pos & !covered
      out <- rbind(out, data.frame(
        sample_id = s, panel = fpr$assignment[[s]], population = "Other CD45+",
        count = sum(oth),
        pct_of_cd45_pos = 100 * sum(oth) / max(1L, par),
        is_control = isTRUE(verdicts[[s]]$is_control),
        qc_status = verdicts[[s]]$qc_status %||% "pass",
        row.names = NULL, stringsAsFactors = FALSE))
    }
    out
  }))

  if (!.check_only) try({
    utils::write.csv(do.call(rbind, lapply(gates, `[[`, "counts")),
                     out_file(opt$outdir, "gate_counts.partial.csv"), row.names = FALSE)
    utils::write.csv(.core_freq(), out_file(opt$outdir, "population_frequencies.partial.csv"),
                     row.names = FALSE)
    log_msg("wrote gate_counts.partial.csv and population_frequencies.partial.csv ",
            "(counts and percentages; replaced at STEP 7 by the full tables)")
  }, silent = TRUE)

  unc <- NULL
  if (!isTRUE(opt$no_uncertainty)) {
    log_step("STEP 4b - gate placement uncertainty")
    .u_t0 <- Sys.time()
    unc <- tryCatch(
      run_gate_uncertainty(pops, gates, verdicts, fpr$assignment, spec,
                           B = opt$uncertainty_boot %||% 100L,
                           seed = opt$seed %||% 42L,
                           max_events = opt$uncertainty_max_events %||% 20000L,
                           lod_events = opt$lod_events %||% 20L,
                           cores = {
                             .t <- suppressWarnings(as.integer(opt$threads %||% 0L))
                             if (is.na(.t) || .t < 1L)
                               max(1L, (parallel::detectCores() %||% 2L) - 1L) else .t
                           },
                           loq_events = opt$loq_events %||% 50L),
      error = function(e) {
        log_msg("  WARNING uncertainty analysis failed: ", conditionMessage(e),
                ", every other output is unaffected")
        NULL
      })
    if (!is.null(unc) && !is.null(unc$thresholds)) {
      write.csv(unc$thresholds,
                out_file(opt$outdir, "threshold_uncertainty.csv"),
                row.names = FALSE)
      ut <- unc$thresholds
      log_msg("wrote threshold_uncertainty.csv (", nrow(ut), " threshold(s), ",
              round(as.numeric(difftime(Sys.time(), .u_t0, units = "secs"))),
              "s)")
      # A threshold whose bootstrap rarely finds the valley at all is not
      # imprecise, it is unresolved, and that is worth a line in the log rather
      # than a wide interval nobody reads. The 80% marks off the tail: over the
      # final runs of the open data, of 2,145 cuts at a density minimum 1,894
      # were found in every resample and 2,051 (96%) in at least 80%; the other
      # 94 spread evenly from 0 to 80% (6-14 cuts per tenth below 60%), with no
      # second group to set a limit at. population_unstable_cuts() and the
      # population NOTE use the same rate.
      shaky <- ut[is.finite(ut$bootstrap_valley_rate) &
                    ut$bootstrap_valley_rate < 0.8, , drop = FALSE]
      if (nrow(shaky))
        log_msg("  NOTE ", nrow(shaky), " threshold(s) were found in fewer than ",
                "80% of resamples, so the cut is barely determined by the data. ",
                "Worst: ",
                paste(utils::head(paste0(shaky$sample_id[order(shaky$bootstrap_valley_rate)],
                                         "/",
                                         shaky$marker[order(shaky$bootstrap_valley_rate)]),
                                  4L), collapse = ", "))
    }
    if (!is.null(unc) && !is.null(unc$budget)) {
      write.csv(unc$budget, out_file(opt$outdir, "uncertainty_budget.csv"),
                row.names = FALSE)
      bb <- stats::aggregate(u_pct_points ~ term, unc$budget, median)
      bb <- bb[order(-bb$u_pct_points), , drop = FALSE]
      log_msg("wrote uncertainty_budget.csv (largest median contribution: ",
              bb$term[1], ", ", round(bb$u_pct_points[1], 3),
              " percentage points)")
    }
    # Counting is not a gate term and is deliberately absent from the budget
    # above, which answers "which threshold". It is reported here and on the
    # frequency table instead, because a population can sit behind a perfectly
    # placed cut and still rest on too few events to mean anything.
    if (!is.null(unc) && !is.null(unc$frequencies) &&
        "detection" %in% names(unc$frequencies)) {
      .df <- qc_pass_rows(unc$frequencies)
      if (!is.null(.df) && nrow(.df)) {
        .nq <- sum(.df$detection %in% c("below LOD", "detected, below LOQ"))
        if (.nq)
          log_msg("NOTE ", .nq, " of ", nrow(.df), " population-sample values ",
                  "rest on fewer than ", opt$loq_events %||% 50L, " events and ",
                  "are not quantifiable at this acquisition depth (",
                  sum(.df$detection == "below LOD"), " below the limit of ",
                  "detection). See the detection column of ",
                  "population_frequencies.csv; raising --max-events-per-file ",
                  "lowers the limit, changing the gating does not")
      }
    }
  }

  # ---- metadata -------------------------------------------------------------
  patients <- NULL
  if (!is.null(.sheet)) {
    patients <- .sheet$patients
    if (!is.null(patients)) {
      log_step("STEP 5 - patient metadata")
      write.csv(patients, out_file(opt$outdir, "patient_metadata_english.csv"),
                row.names = FALSE, na = "")
      log_msg("wrote patient_metadata_english.csv (from the sample sheet)")
    }
  } else if (!is.null(opt$patient_table)) {
    log_step("STEP 5 - patient metadata")
    cm <- cfg$metadata$column_map %||% default_column_map()
    vm <- cfg$metadata$value_translations %||% default_value_map()
    refd <- if (!is.null(opt$reference_date)) {
      rr <- as.Date(opt$reference_date, format = "%Y-%m-%d")
      if (is.na(rr)) stop("--reference-date must be YYYY-MM-DD, got: ",
                          opt$reference_date)
      rr
    } else Sys.Date()
    log_msg("  reference date for age derivation: ", format(refd),
            if (is.null(opt$reference_date))
              " (today - pass --reference-date for reproducible ages)" else "")
    patients <- load_patient_table(opt$patient_table, cm, vm,
                                   reference_date = refd)
    write.csv(patients, out_file(opt$outdir, "patient_metadata_english.csv"),
              row.names = FALSE, na = "")
    log_msg("wrote patient_metadata_english.csv")
  }

  # ---- embed per panel ------------------------------------------------------
  log_step("STEP 6 - embedding")
  embeddings <- list(); all_cells <- list(); .split_panels <- list(); .anchor_qc <- list()
  for (p in fpr$panels) {
    inc <- p$samples[vapply(p$samples, function(s) isTRUE(verdicts[[s]]$include), TRUE)]
    if (!length(inc)) {
      log_msg(p$name, ": no sample passed staining QC, embedding skipped")
      next
    }
    log_msg(p$name, ": embedding ", length(inc), " sample(s)")
    # Built-in default is a panel-agnostic lineage-marker list, not this
    # study's panel specifically -- select_umap_features() already falls back
    # to every eligible marker when fewer than 2 of these are present. On a
    # foreign panel that happens to share 2+ names with this list (common
    # ones like CD3/CD4) but is otherwise unrelated, that fallback never
    # fires and the embedding would silently run on just those markers.
    # --umap-markers overrides the list outright; --umap-markers-all skips
    # lineage preference entirely and uses every eligible marker.
    # opt[["umap_markers", exact = TRUE]], not opt$umap_markers: "umap_markers"
    # is an exact prefix of the sibling flag's dest "umap_markers_all", and $
    # partial-matches onto it (returning that flag's logical value) whenever
    # --umap-markers is absent, since optparse drops NULL-default options
    # from the list instead of keying them to NULL.
    um_opt <- opt[["umap_markers", exact = TRUE]]
    umap_prefer <- if (!is.null(um_opt)) trimws(strsplit(um_opt, ",")[[1]])
    else c("CD3","CD4","CD8","CD14","CD19","CD56","CD16","HLA-DR",
          "TCR-Vd1","TCR-Vd2","CD25","CD127","CD57")
    feats <- select_umap_features(
      setNames(seq_along(p$markers), p$markers),
      prefer = intersect(umap_prefer, p$markers),
      exclude = na.omit(c(gates[[inc[1]]]$viability_marker)),
      lineage_only = !isTRUE(opt$umap_markers_all))
    navail <- vapply(inc, function(s) sum(gates[[s]]$masks$cd45_pos), integer(1))
    planned <- plan_subsample(setNames(navail, inc), cap = opt$cells_per_sample,
                              equalise = !isTRUE(opt$no_equalise),
                              total_cap = opt$max_cells)
    if (any(planned < navail[names(planned)]))
      log_msg("  embedding draws ", sum(planned), " of ", sum(navail), " gated cells: ",
              "at most ", max(planned), " per sample",
              if (!isTRUE(opt$no_equalise)) " (pass --no-equalise to embed every cell)" else "")
    .rare <- identical(opt$subsample %||% "uniform", "rare")
    rows <- list()
    for (s in inc) {
      # A sample with no gated cells is absent from the plan; skip it rather
      # than fail on looking it up.
      if (is.na(planned[s])) next
      idx <- which(gates[[s]]$masks$cd45_pos)
      tm <- pops[[s]]$tmat
      keep <- intersect(feats, colnames(tm))
      if (.rare) {
        # Inverse-density draw. Changes WHICH cells are embedded and therefore
        # every embedding figure, which is why it is opt-in. sampling_weight
        # carries the reciprocal inclusion probability so anything computed from
        # the embedded cells can be weighted back to the true composition.
        dr <- draw_subsample_rare(idx, tm[idx, keep, drop = FALSE],
                                  min(length(idx), planned[[s]]),
                                  seed = opt$seed %||% 42L)
        take <- dr$idx; wts <- dr$weight
      } else {
        take <- sort(sample(idx, min(length(idx), planned[[s]])))
        wts <- NULL
      }
      d <- as.data.frame(tm[take, keep, drop = FALSE])
      d$sample_id <- s
      d$population_label <- pops[[s]]$scored$labels[take]
      d$panel <- p$name
      d$event_index <- take
      # event_index is the row in this run's event matrix (after
      # --max-events-per-file, margin removal and any cleaning); file_event is
      # the event's number in the FCS file, which is what another tool's label
      # table refers to.
      .fe <- reads[[s]]$file_event
      d$file_event <- if (length(.fe) == nrow(tm)) .fe[take] else NA_integer_
      if (!is.null(wts)) d$sampling_weight <- round(wts, 5)
      rows[[s]] <- d
    }
    cells <- data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
    fcols <- intersect(feats, colnames(cells))
    # An embedding needs two features; a smaller panel used to stop the whole
    # run here, after every table it had already computed, instead of skipping
    # the one step it cannot do.
    if (length(fcols) < 2L) {
      log_msg(p$name, ": fewer than 2 embedding features (",
              paste(fcols, collapse = ", "), "), embedding skipped")
      next
    }
    .fmat <- as.matrix(cells[, fcols, with = FALSE])

    # ---- optional batch correction ------------------------------------------
    # Applied to the assembled marker matrix, after gating and scoring and
    # before the embedding. That position is deliberate: the gate hierarchy and
    # every threshold are derived PER SAMPLE and are already batch-local, so
    # correcting before them would only fight the per-sample derivation, while
    # correcting after the embedding would fix the picture and leave the
    # statistics untouched.
    #
    # correct_batch() refuses when batch and group are confounded. That refusal
    # is the feature, not an obstacle to it -- see batch-correct.R.
    batch_info <- NULL
    if (isTRUE(opt$correct_batch)) {
      bcol <- opt$batch_column
      if (is.null(bcol)) {
        log_msg("  --correct-batch needs --batch-column; skipping correction")
      } else {
        # The group is looked up where the statistics look for it, patient table
        # first. Read from the sample map alone it was missing for every sheet
        # given with --samples, and the confounding check passed unseen.
        .col <- function(nm) if (!is.null(smap) && !is.null(nm) && nm %in% names(smap))
          smap[[nm]][match(cells$sample_id, smap$sample_id)] else NULL
        bvec <- .col(bcol)
        .gs <- ungroup_anchors(sample_groups(patients, smap, opt$group_column), smap)
        gvec <- if (is.null(.gs)) NULL else unname(.gs[as.character(cells$sample_id)])
        if (is.null(bvec) || all(is.na(bvec))) {
          log_msg("  batch column '", bcol, "' not found in the sample map; ",
                  "skipping correction")
        } else {
          .bm <- tolower(trimws(opt$batch_method %||% "quantile"))
          if (!.bm %in% c("quantile", "cluster", "cytonorm", "anchor")) {
            log_msg("  --batch-method '", .bm, "' not recognised; using ",
                    "'quantile'. Valid: quantile, cluster, anchor, cytonorm")
            .bm <- "quantile"
          }
          bres <- if (identical(.bm, "anchor")) {
            .ai <- intersect(.anchors$sample_id, inc)
            correct_batch_anchor(.fmat, bvec, gvec, anchors = .anchors,
              values = lapply(stats::setNames(nm = .ai), function(s)
                pops[[s]]$tmat[gates[[s]]$masks$cd45_pos, fcols, drop = FALSE]),
              batch_of = stats::setNames(as.character(smap[[bcol]]), smap$sample_id))
          } else correct_batch(.fmat, bvec, gvec,
                                max_cramers_v = opt$batch_max_cramers_v,
                                force = isTRUE(opt$force_batch_correction),
                                method = .bm,
                                cluster_k = opt$batch_cluster_k %||% 10L,
                                seed = opt$seed %||% 42L,
                                goal = if (isTRUE(opt$batch_pooled_goal)) "pooled" else "group")
          .fmat <- bres$tmat
          for (cc in colnames(.fmat)) data.table::set(cells, j = cc, value = .fmat[, cc])
          batch_info <- bres
          # The decision was previously held in memory and never written, so a
          # reader could not tell from the outputs whether a correction had run,
          # which method fitted it, or why it was refused. One row, always
          # written once --correct-batch is set, including on a refusal.
          write.csv(data.frame(
            method        = bres$method,
            fitted_as     = bres$how %||% NA_character_,
            corrected     = bres$corrected,
            cramers_v     = bres$cramers_v,
            max_cramers_v = bres$max_cramers_v %||% NA_real_,
            forced        = isTRUE(opt$force_batch_correction),
            n_markers     = length(bres$markers),
            markers       = paste(bres$markers, collapse = ";"),
            reason        = bres$reason,
            stringsAsFactors = FALSE),
            out_file(opt$outdir, "batch_correction.csv"), row.names = FALSE)
          log_msg("wrote batch_correction.csv")
          if (!is.null(bres$qc)) {
            .anchor_qc[[p$name]] <- cbind(panel = p$name, bres$qc)
            write.csv(do.call(rbind, unname(.anchor_qc)),
                      out_file(opt$outdir, "anchor_qc.csv"), row.names = FALSE)
            log_msg("wrote anchor_qc.csv")
          }
        }
      }
    }

    # ---- project into a saved embedding, or train a new one -----------------
    # Projection keeps coordinates comparable between runs, which is the whole
    # point of --umap-model: cluster 4 stays where cluster 4 was. It falls back
    # to training rather than failing, because every reason a projection is
    # refused (missing model, missing marker, incompatible uwot) is a reason to
    # produce a correct fresh embedding, not no embedding.
    emb <- NULL
    if (!is.null(opt$umap_model) && TRUE) {
      .saved <- load_umap_model(paste0(opt$umap_model,
                                       if (length(fpr$panels) > 1L)
                                         paste0(".", p$name) else ""))
      .pc <- if (!is.null(.saved))
        project_umap(.saved, .fmat,
                     n_threads = if (opt$threads > 0) opt$threads else 1L,
                     transform = transforms[[p$name]]) else NULL
      if (!is.null(.pc)) {
        log_msg("  projected ", nrow(.pc), " cells into the saved embedding ",
                "(coordinates are comparable with the run that trained it)")
        emb <- list(coords = .pc, model = NULL, scale_params = .saved$scale_params,
                    params = c(.saved$meta, list(projected = TRUE,
                                                 n_cells = nrow(.pc))))
      }
    }
    if (is.null(emb))
      emb <- run_umap(.fmat, scale_method = umap_scale_method(opt),
                      n_neighbors = opt$n_neighbors, min_dist = opt$min_dist,
                      n_threads = if (opt$threads > 0) opt$threads else NULL,
                      seed = opt$seed,
                      ret_model = !is.null(opt$save_umap_model),
                      fast = isTRUE(opt$umap_fast))
    if (!is.null(opt$save_umap_model) && !is.null(emb$model) &&
        TRUE) {
      # One model per panel when there is more than one: populations scored under
      # different marker sets do not share an embedding, so a single file would
      # be silently wrong for all but the first.
      .mp <- paste0(opt$save_umap_model,
                    if (length(fpr$panels) > 1L) paste0(".", p$name) else "")
      tryCatch(save_umap_model(emb$model, .mp, emb$scale_params, fcols,
                               meta = emb$params, transform = transforms[[p$name]]),
               error = function(e)
                 log_msg("  WARNING --save-umap-model: the model was not saved to ",
                         .mp, ": ", conditionMessage(e)))
    }
    # names must match the figure layer's aesthetics and the documented
    # cells_umap.csv schema; run_umap() returns them as umap_1/umap_2
    cells$umap_1 <- emb$coords[, 1]; cells$umap_2 <- emb$coords[, 2]
    # attach patient covariates
    # The join needs patient_id on BOTH sides. Check the patient table too, not
    # just the sample map: if the table's identifier header matched no entry in the
    # column map, `patients` arrives with every other column intact and no
    # patient_id, and the join below then fails deep inside setNames() with
    # "attempt to set an attribute on NULL" -- an error that says nothing about the
    # actual cause. Name the cause and list what the table does carry.
    if (!is.null(patients) && !"patient_id" %in% names(patients)) {
      stop("the patient table has no usable patient identifier column.\n",
           "  Columns recognised: ",
           paste(names(patients), collapse = ", "), "\n",
           "  Add the header spelling to column_map$patient_id in your config, ",
           "or rename the column to 'patient_id'.")
    }
    if (!is.null(patients) && !is.null(smap) && "patient_id" %in% names(smap)) {
      key <- smap[, intersect(c("sample_id","well","patient_id","timepoint"), names(smap)),
                  drop = FALSE]
      key$sample_id <- key$sample_id %||% key$well
      cells <- merge(cells, key, by = "sample_id", all.x = TRUE, sort = FALSE)

      # Match patient_id case- and whitespace-insensitively, then adopt the
      # PATIENT TABLE's spelling before merging.
      #
      # WHY: the sample map is typed by hand at the bench, the patient table is
      # exported from a clinical system, and "PT_004" vs "pt_004" is the normal
      # result. A plain merge() on the raw strings is case-sensitive, so such a
      # pair silently produces all-NA covariates -- every patient panel in the
      # overview figure comes out blank with no error anywhere. Normalising the
      # JOIN KEY while keeping the clinical table's canonical spelling in the
      # output means the figures label patients the way the clinical record does.
      pmap <- setNames(patients$patient_id, norm_id(patients$patient_id))
      canon <- unname(pmap[norm_id(cells$patient_id)])
      # Report before overwriting: a mismatch the user should know about.
      raw_ok  <- !is.na(cells$patient_id) & cells$patient_id %in% patients$patient_id
      fuzzy   <- !is.na(canon) & !raw_ok
      unmatched <- unique(cells$patient_id[!is.na(cells$patient_id) & is.na(canon)])
      if (any(fuzzy))
        log_msg("  patient_id matched ignoring case/whitespace for ",
                length(unique(cells$patient_id[fuzzy])),
                " sample-map value(s); using the patient table's spelling")
      if (length(unmatched))
        log_msg("  WARNING: no patient-table row for patient_id: ",
                paste(utils::head(unmatched, 5), collapse = ", "),
                if (length(unmatched) > 5) sprintf(" (+%d more)", length(unmatched) - 5) else "",
                ", covariates will be NA for these samples")
      cells$patient_id[!is.na(canon)] <- canon[!is.na(canon)]
      cells <- merge(cells, patients, by = "patient_id", all.x = TRUE, sort = FALSE)
    }

    # The group column, from the sample map, when the patient table did not
    # supply it. Everything downstream that splits cells by study group reads it
    # off THIS table: umap_density_by_group.png, umap_overview_by_group.png and
    # the per-group FlowJo files. Without this a run whose grouping lives in the
    # sample map -- which is the whole design when there is no clinical metadata
    # -- produced neither figure and no per-group export, and said only that a
    # 'cohort' column was missing, naming a table the user may never have had.
    .gcol <- opt$group_column %||% "cohort"
    if (!.gcol %in% names(cells) && !is.null(smap) &&
        .gcol %in% names(smap) && "sample_id" %in% names(smap)) {
      cells[[.gcol]] <- as.character(smap[[.gcol]])[
        match(cells$sample_id, smap$sample_id)]
    }

    embeddings[[p$name]] <- list(cells = as.data.frame(cells), features = fcols,
                                 params = emb$params, samples = inc)
    all_cells[[p$name]] <- as.data.frame(cells)

    sfx <- if (length(fpr$panels) > 1L) paste0("_", p$name) else ""
    # Drop the "Other CD45+" leftover from the FIGURE data only (see --other).
    # all_cells keeps every cell, and cells_umap.csv, the FlowJo export, the
    # unsupervised clustering with its gate agreement, and the external-label
    # gates read all_cells; embeddings[[...]]$cells is the figure copy.
    if (!isTRUE(opt$include_other)) {
      .ec <- embeddings[[p$name]]$cells
      .keep <- !grepl("^Other|unclassified", .ec$population_label, ignore.case = TRUE)
      if (any(.keep) && !all(.keep)) {
        log_msg("  hiding '", paste(unique(.ec$population_label[!.keep]), collapse = "', '"),
                "' from the UMAP figures (", sum(!.keep), " of ", nrow(.ec),
                " cells), pass --other to draw it; tables are unaffected")
        embeddings[[p$name]]$cells <- .ec[.keep, , drop = FALSE]
      }
    }
    # Captured for --split-by-timepoint, which re-emits the figure set per visit
    # AFTER this loop has ended. fcols is defined inside the loop and holds only
    # the last panel's markers by then, so the split pass cannot reach back for
    # it; the cell table likewise. Stored per panel so a multi-panel run splits
    # each panel against its own markers rather than the last panel's.
    .split_panels[[p$name]] <- list(cells = embeddings[[p$name]]$cells,
                                    markers = fcols)
    fig_umap_overview(embeddings[[p$name]]$cells,
                      out_file(opt$outdir, paste0("umap_overview", sfx, ".png")),
                      panel_label = p$name, feature_cols = fcols)
    fig_umap_populations(embeddings[[p$name]]$cells,
                         out_file(opt$outdir, paste0("umap_populations", sfx, ".png")),
                         panel_label = p$name)
    # COMPOSITION, FROM EVERY EMBEDDED CELL. all_cells rather than the figure
    # cells: the catch-all is part of the composition, so the shares sum to 100
    # only with it, and it is drawn in grey beneath the populations rather than
    # left out. The colours are population_colours() over the same labels, so
    # each population keeps the colour it has in umap_populations.png.
    #
    # BY MARKER TOO. Beside the cell-type legend, the percent of each cell type
    # above its own sample's threshold for every marker the panel thresholds --
    # read from the scored populations, so the markers the UMAP was not built
    # on are covered as well. And ONE FIGURE PER TIMEPOINT, on the pooled
    # map's axes and in its row order, so a visit is compared with another by
    # looking across, not by re-reading a reordered legend.
    tryCatch({
      .ac <- all_cells[[p$name]]
      .lv <- sort(unique(stats::na.omit(as.character(.ac$population_label))))
      .cols <- population_colours(.lv)
      .s1 <- intersect(unique(.ac$sample_id), names(pops))
      .mk <- unique(unlist(lapply(.s1, function(s)
        setdiff(colnames(pops[[s]]$tmat), names(reads[[s]]$scatter_cols %||% list())))))
      .mk <- .mk[!is_derived_key(.mk)]
      .pos <- if (length(.mk)) cell_marker_positivity(.ac, pops, .mk) else NULL
      .w <- if ("sampling_weight" %in% names(.ac)) .ac$sampling_weight else NULL
      .lab <- as.character(.ac$population_label)
      .comp <- composition_table(.ac, "population_label",
                                 phenotype = population_phenotype(spec),
                                 group_col = if (.gcol %in% names(.ac)) .gcol else NULL,
                                 colours = .cols,
                                 marker_pct = composition_marker_pct(.lab, .pos, .w))
      if (!is.null(.comp) && nrow(.comp)) {
        write.csv(.comp, out_file(opt$outdir,
                                   paste0("population_composition", sfx, ".csv")),
                  row.names = FALSE)
        .plab <- if (length(fpr$panels) > 1L) paste0(", ", p$name) else ""
        fig_umap_composition(.ac, .comp,
          out_file(opt$outdir, paste0("umap_composition", sfx, ".png")),
          title = paste0("Composition of the shared CD45+ UMAP", .plab),
          subtitle = paste0(format(nrow(.ac), big.mark = ","),
                              " CD45+ cells, each counted once. All numbers are percent ",
                              "of these cells. Group columns: share of the population ",
                              "from each group. Tiles on the right: cells of the ",
                              "population above the cut of their own sample"))
        if ("timepoint" %in% names(.ac)) {
          .tps <- sort(unique(stats::na.omit(as.character(.ac$timepoint))))
          .tps <- .tps[nzchar(.tps)]
          if (length(.tps) > 1L) {
            .xl <- range(.ac$umap_1, na.rm = TRUE); .yl <- range(.ac$umap_2, na.rm = TRUE)
            .by_tp <- list()
            for (.tp in .tps) {
              .i <- which(!is.na(.ac$timepoint) & as.character(.ac$timepoint) == .tp)
              if (!length(.i)) next
              .sub <- .ac[.i, , drop = FALSE]
              .ct <- composition_table(.sub, "population_label",
                phenotype = population_phenotype(spec),
                group_col = if (.gcol %in% names(.sub)) .gcol else NULL,
                colours = .cols, levels = .comp$population_label,
                marker_pct = composition_marker_pct(
                  .lab[.i], if (!is.null(.pos)) .pos[.i, , drop = FALSE] else NULL,
                  if (!is.null(.w)) .w[.i] else NULL))
              if (is.null(.ct) || !nrow(.ct)) next
              .by_tp[[.tp]] <- cbind(timepoint = .tp, .ct, stringsAsFactors = FALSE)
              fig_umap_composition(.sub, .ct,
                out_file(opt$outdir, paste0("umap_composition", sfx, "_",
                                             gsub("[^A-Za-z0-9]+", "_", .tp), ".png")),
                title = paste0("Composition of the shared CD45+ UMAP at ", .tp, .plab),
                subtitle = paste0(format(nrow(.sub), big.mark = ","),
                                  " cells of this timepoint, at the same positions and ",
                                  "in the same order as in the figure for all samples"),
                xlim = .xl, ylim = .yl)
            }
            # Filled, not rbind(): a visit with one study group has no
            # per-group columns, and the bind must not fail on it.
            if (length(.by_tp))
              write.csv(as.data.frame(data.table::rbindlist(.by_tp, fill = TRUE)),
                        out_file(opt$outdir, paste0("population_composition",
                                                     sfx, "_by_timepoint.csv")),
                        row.names = FALSE)
          }
        }
      }
    }, error = function(e)
      log_msg("  WARNING umap_composition failed: ", conditionMessage(e),
              ", every other output is unaffected"))
    fig_marker_grid(embeddings[[p$name]]$cells, fcols,
                    out_file(opt$outdir, paste0("umap_markers", sfx, ".png")),
                    panel_label = p$name, scale_label = .scale_lab)
    # ONE GRID PER TIMEPOINT, beside the pooled one.
    #
    # The pooled grid answers "where is this marker at all"; it cannot answer
    # "did it move over the admission", because every visit is drawn into the
    # same panel and a shift shared by all patients is invisible. A separate
    # file per day rather than a facet inside each marker panel: the grid is
    # already markers x rows, and adding a third dimension inside every cell
    # makes each one too small to read.
    .ec <- embeddings[[p$name]]$cells
    if ("timepoint" %in% names(.ec)) {
      .tps <- sort(unique(stats::na.omit(.ec$timepoint)))
      .tps <- .tps[nzchar(as.character(.tps))]
      if (length(.tps) > 1L) for (.tp in .tps) {
        .sub <- .ec[!is.na(.ec$timepoint) & .ec$timepoint == .tp, , drop = FALSE]
        if (!nrow(.sub)) next
        # tryCatch rather than .ext_ok(): that helper is defined with the other
        # extension analyses several hundred lines below and is not in scope
        # here. Same contract -- a failed figure warns, the run continues.
        tryCatch(fig_marker_grid(
          .sub, fcols,
          out_file(opt$outdir, paste0("umap_markers", sfx, "_",
                                       gsub("[^A-Za-z0-9]+", "_", .tp), ".png")),
          panel_label = paste0(p$name, " - ", .tp), scale_label = .scale_lab),
          error = function(e)
            log_msg("  WARNING umap_markers ", .tp, " failed: ",
                    conditionMessage(e), ", every other output is unaffected"))
      }
    }
    fig_density_by_sample(embeddings[[p$name]]$cells,
                          out_file(opt$outdir, paste0("umap_density", sfx, ".png")),
                          panel_label = p$name)

    gcol <- opt$group_column %||% "cohort"
    .has_group <- gcol %in% names(embeddings[[p$name]]$cells) &&
      length(unique(stats::na.omit(embeddings[[p$name]]$cells[[gcol]]))) > 1L

    # One UMAP per marker, at full size, in its own folder. Written on EVERY
    # run, not only grouped ones. Where a group column resolves to 2+ groups
    # each marker is faceted by it; where it does not, the same folder holds one
    # unfaceted panel per marker.
    #
    # WHY IT IS NOT COVERED BY THE FIGURES ABOVE. umap_markers.png colours by
    # intensity but pools the groups and shrinks every marker into a grid cell.
    # umap_overview_by_group.png splits by group but colours by population or
    # covariate, never by intensity. The question "is this marker brighter, or
    # somewhere else, in one group" needs both at once, and on an ungrouped run
    # the same file is still the only full-size view of one marker.
    #
    # On by default, following the rule for anything that only ADDS an output:
    # an analysis you have to know to ask for is one nobody runs.
    # --no-marker-group-umaps turns it off, for a panel wide enough that one PNG
    # per marker is a folder you do not want.
    #
    # try(): this runs before .ext_ok() is defined, and a figure failure here
    # would otherwise take down a run whose tables are already written.
    if (!isTRUE(opt$no_marker_group_umaps)) {
      .mg <- try(fig_marker_umaps_by_group(
        embeddings[[p$name]]$cells, fcols,
        out_dir(opt$outdir, paste0("marker_umaps_by_group", sfx), format = "png"),
        group_col = if (.has_group) gcol else NULL,
        panel_label = p$name, scale_label = .scale_lab), silent = TRUE)
      if (inherits(.mg, "try-error"))
        log_msg("  NOTE marker UMAPs failed, continuing: ",
                conditionMessage(attr(.mg, "condition")))
    }

    # Same comparison, one panel per GROUP instead of per sample -- the combined
    # embedding (umap_overview.png) already shows every group overlaid; this is
    # the side-by-side view of the same shared axes, so a group-specific shift
    # or dropout is visible without hunting through overlaid colours.
    if (gcol %in% names(embeddings[[p$name]]$cells)) {
      n_grp <- length(unique(stats::na.omit(embeddings[[p$name]]$cells[[gcol]])))
      if (n_grp > 1L) {
        fig_density_by_sample(
          embeddings[[p$name]]$cells,
          out_file(opt$outdir, paste0("umap_density_by_group", sfx, ".png")),
          panel_label = p$name, facet_by = gcol)
        # Combined + one column per group, for every colouring umap_overview.png
        # draws (population, sample, covariates) -- not a replacement for either
        # figure above, an additional side-by-side view across them.
        fig_umap_overview_by_group(
          embeddings[[p$name]]$cells,
          out_file(opt$outdir, paste0("umap_overview_by_group", sfx, ".png")),
          group_col = gcol, panel_label = p$name, feature_cols = fcols)
        # FlowJo-style multigraph overlay. The two figures above answer "where is
        # this population and how big is it"; this one answers "what does it
        # express", per cluster per subcluster per marker, one curve per group.
        #
        # Subclusters are fitted on the REFERENCE group only (see
        # subcluster_by_reference) so each one is a compartment of normal
        # biology that the patient studies are then projected onto -- the
        # comparison the study exists to make. With no --reference-group there
        # is nothing to be normal relative to, so the clusters stay whole and
        # the figure is exactly what it was before.
        ec  <- embeddings[[p$name]]$cells
        # --auto-subcluster-k replaces the fixed k with a per-population choice
        # by mean silhouette on the reference cells. Opt-in, because it CHANGES
        # the subcluster lettering -- "4b" under auto-k is not "4b" under fixed k
        # -- and every published overlay and shift table is indexed by that
        # lettering. The full score curve is written so the choice is auditable
        # rather than implicit.
        .k_sub <- 3L
        if (isTRUE(opt$auto_subcluster_k) && !is.null(opt$reference_group) &&
            TRUE) {
          .ck <- choose_subcluster_k(ec, markers = fcols, group_col = gcol,
                                     reference = opt$reference_group,
                                     seed = opt$seed)
          if (!is.null(.ck)) {
            .k_sub <- .ck$k
            write.csv(.ck$curve, out_file(opt$outdir,
                      paste0("subcluster_k_selection", sfx, ".csv")), row.names = FALSE)
            log_msg("  auto-k by silhouette: ",
                    paste(sprintf("%s=%d", names(.ck$k), .ck$k), collapse = ", "))
          } else {
            log_msg("  NOTE --auto-subcluster-k: no population had enough reference ",
                    "cells to score; falling back to k = 3")
          }
        }
        sub <- if (!is.null(opt$reference_group))
          subcluster_by_reference(ec, markers = fcols, group_col = gcol,
                                  reference = opt$reference_group, k = .k_sub,
                                  seed = opt$seed)
        else NULL
        if (!is.null(sub))
          log_msg("  subclustered on reference '", opt$reference_group, "': ",
                  length(unique(paste(ec$population_label, sub))),
                  " cluster-subcluster compartment(s)")
        fig_multigraph_overlay(
          ec, out_file(opt$outdir, paste0("umap_multigraph_overlay", sfx, ".png")),
          markers = fcols, group_col = gcol, panel_label = p$name, subcluster = sub,
          reference = opt$reference_group, scale_label = .scale_lab)
        if (!is.null(sub)) {
          sh <- stats_subcluster_shifts(ec, markers = fcols, subcluster = sub,
                                        group_col = gcol, reference = opt$reference_group)
          if (!is.null(sh)) {
            write.csv(sh, out_file(opt$outdir,
                      paste0("subcluster_marker_shifts", sfx, ".csv")), row.names = FALSE)
            log_msg("wrote subcluster_marker_shifts", sfx, ".csv (", nrow(sh),
                    " cluster x subcluster x marker x study comparison(s), ",
                    "sorted by |Cliff's delta|)")
          }
        }
      }
    }
  }

  # ---- tables ---------------------------------------------------------------
  log_step("STEP 7 - writing tables")
  gate_counts <- do.call(rbind, lapply(gates, `[[`, "counts"))
  write.csv(gate_counts, out_file(opt$outdir, "gate_counts.csv"), row.names = FALSE)
  unlink(out_file(opt$outdir, "gate_counts.partial.csv"))

  qc <- do.call(rbind, lapply(names(verdicts), function(s) data.frame(
    sample_id = s, panel = fpr$assignment[[s]], file = reads[[s]]$file,
    n_events = reads[[s]]$n_events,
    pct_cd45_of_live = round(verdicts[[s]]$pct_cd45_of_live, 3),
    pct_live_of_singlets = round(verdicts[[s]]$pct_live_of_singlets %||% NA_real_, 3),
    pct_live_if_dominant_dead = round(verdicts[[s]]$pct_live_if_dominant_dead %||%
                                        NA_real_, 3),
    verdict = verdicts[[s]]$verdict, qc_status = verdicts[[s]]$qc_status %||% NA,
    included = verdicts[[s]]$include,
    # Saturated events removed at reading, as a share of the events read. Above
    # 1% the scatter gate is drawn without the file's largest or brightest
    # events, so it is flagged here and not only in the log.
    pct_margin_removed = {
      .mg <- reads[[s]]$margin$n %||% 0L
      round(100 * .mg / max(1L, (reads[[s]]$n_events %||% 0L) + .mg), 3)
    },
    margin_flag = {
      .mg <- reads[[s]]$margin$n %||% 0L
      100 * .mg / max(1L, (reads[[s]]$n_events %||% 0L) + .mg) > 1
    },
    stringsAsFactors = FALSE)))
  # compared within a panel and a tissue: digests differ in viability
  .qt <- sample_tissues(smap, opt[["tissue_column", exact = TRUE]] %||% "tissue")
  .qt <- if (!is.null(.qt)) unname(.qt[as.character(qc$sample_id)])
  qc$live_share_outlier <- live_share_outliers(qc$pct_live_of_singlets, qc$panel, .qt)
  for (i in which(qc$live_share_outlier %in% TRUE)) {
    .same <- qc$panel == qc$panel[i] &
      (if (is.null(.qt)) TRUE else (.qt %in% .qt[i]))
    log_msg("WARNING ", qc$sample_id[i], ": ", round(qc$pct_live_of_singlets[i], 1),
            "% of singlets live, more than 15 points from the median of its panel",
            if (!is.null(.qt) && !is.na(.qt[i])) paste0(" and tissue (", .qt[i], ")") else "",
            " (", round(stats::median(qc$pct_live_of_singlets[.same], na.rm = TRUE), 1),
            "%). Check the viability dye's plot: a dim mode of damaged cells on the live ",
            "side of the cut, or a real difference in viability")
  }
  write.csv(qc, out_file(opt$outdir, "staining_qc.csv"), row.names = FALSE)

  # ---- cross-sample threshold consistency -----------------------------------
  # WHY THIS CHECK EXISTS: needs_review is a per-sample flag about how ONE
  # threshold was derived (TRUE for cuts without a density minimum: a tail
  # gate, the background limit in ion counts, the quantile fallback). It cannot
  # see the failure mode that actually corrupts a cohort comparison: a threshold
  # that was found by a legitimate valley, looks entirely plausible on its own
  # sample, and yet sits nowhere near the same marker's threshold in every other
  # sample of the same panel.
  #
  # That situation is not a subtle bias. When a marker's threshold collapses
  # toward (or below) zero in one tube while its peers sit in the normal range,
  # essentially every event in that tube is called positive, so a population is
  # reported near 0% in some samples and high in others -- an all-or-nothing
  # pattern across the cohort that reads as a dramatic biological effect and is
  # purely an artefact of gate placement. Per-sample gating is correct and
  # necessary (gain and staining drift between acquisitions), but the resulting
  # thresholds are only comparable if they are actually comparable, and nothing
  # was checking that.
  #
  # Compare each threshold against the MEDIAN OF THE OTHER SAMPLES for the same
  # marker within the same panel (leave-one-out, so one bad tube cannot drag the
  # reference it is being judged against), scaled by the MAD of those others so
  # the tolerance adapts to how variable that marker legitimately is.
  thr_all <- do.call(rbind, thr_rows)
  # is_control and qc_status, as the frequency and MFI tables carry them, so
  # qc_pass_rows() can keep controls and staining-QC failures out of the
  # threshold drift tests and the baseline comparison; without them it passed
  # every row through.
  if (!is.null(thr_all) && nrow(thr_all)) {
    thr_all$is_control <- vapply(thr_all$sample_id, function(s)
      isTRUE(verdicts[[s]]$is_control), logical(1))
    thr_all$qc_status <- vapply(thr_all$sample_id, function(s)
      verdicts[[s]]$qc_status %||% "pass", character(1))
  }
  # The override columns exist on every row but only earn their place in the
  # written table when the run declares at least one. A run with none must write
  # the file it has always written.
  if (!is.null(thr_all) && !length(cfg_ovr))
    thr_all <- thr_all[, setdiff(names(thr_all), c("override_reason", "override_by")),
                       drop = FALSE]
  # Same rule for the derived pair: they are carried on every row, and written
  # only by a run where a control actually replaced a cut.
  if (!is.null(thr_all) && !any(is.finite(thr_all$derived_threshold)))
    thr_all <- thr_all[, setdiff(names(thr_all),
                                 c("derived_threshold", "derived_source")),
                       drop = FALSE]
  if (length(cfg_ovr)) {
    report_unused_overrides(cfg_ovr, .ovr_applied)
    if (length(.ovr_applied))
      log_msg("applied ", length(.ovr_applied), " manual threshold override(s); ",
              "they are recorded with their reason in thresholds_used.csv and ",
              "listed in the run manifest")
  }
  thr_all$scale_outlier <- FALSE
  thr_all$peer_median   <- NA_real_
  thr_all$robust_z      <- NA_real_
  if (!is.null(thr_all) && nrow(thr_all)) {
    if (!"panel" %in% names(thr_all))
      thr_all$panel <- unlist(fpr$assignment[thr_all$sample_id], use.names = FALSE)
    .ctl_ids <- declared_controls(smap)
    .split_rows <- list()
    for (key in unique(paste(thr_all$panel, thr_all$marker, sep = "\r"))) {
      idx <- which(paste(thr_all$panel, thr_all$marker, sep = "\r") == key)
      v <- thr_all$threshold[idx]
      # Peers are the cohort's samples that passed staining QC; a control or a
      # failed sample is compared against them but is not one of them, as in
      # every other cohort-wide estimate. See declared_controls().
      peer <- !thr_all$sample_id[idx] %in% .ctl_ids &
        (thr_all$qc_status[idx] %||% "pass") %in% "pass"
      # Need enough peers for "the others" to mean anything: see
      # cut_scale_outliers().
      so <- cut_scale_outliers(v, peer)
      thr_all$peer_median[idx] <- so$peer_median
      thr_all$robust_z[idx] <- so$robust_z
      thr_all$scale_outlier[idx] <- so$scale_outlier
      tg <- cut_two_groups(stats::setNames(v[peer], thr_all$sample_id[idx][peer]))
      if (!is.null(tg))
        .split_rows[[length(.split_rows) + 1L]] <- list(
          panel = thr_all$panel[idx[1]], marker = thr_all$marker[idx[1]], within = NA_character_,
          tg = tg, v = stats::setNames(v, thr_all$sample_id[idx]))
    }
    # The cuts populations defined within a parent actually use: the same check.
    if (length(.scoped_rows)) {
      .sr0 <- do.call(rbind, .scoped_rows)
      if (!"panel" %in% names(.sr0))
        .sr0$panel <- unlist(fpr$assignment[.sr0$sample_id], use.names = FALSE)
      .sr0 <- .sr0[!is_derived_key(.sr0$marker), , drop = FALSE]
      .sk <- paste(.sr0$panel, .sr0$marker, .sr0$within, sep = "\r")
      .sc_out <- list()
      for (key in unique(.sk)) {
        idx <- which(.sk == key)
        v <- .sr0$threshold[idx]
        peer <- !.sr0$sample_id[idx] %in% .ctl_ids &
          vapply(.sr0$sample_id[idx], function(s)
            identical(verdicts[[s]]$qc_status %||% "pass", "pass"), logical(1))
        so <- cut_scale_outliers(v, peer)
        if (any(so$scale_outlier))
          .sc_out[[length(.sc_out) + 1L]] <- cbind(.sr0[idx[so$scale_outlier],
            c("sample_id", "marker", "within", "threshold"), drop = FALSE],
            so[so$scale_outlier, c("peer_median", "robust_z", "n_peers")])
        tg <- cut_two_groups(stats::setNames(v[peer], .sr0$sample_id[idx][peer]))
        if (!is.null(tg))
          .split_rows[[length(.split_rows) + 1L]] <- list(
            panel = .sr0$panel[idx[1]], marker = .sr0$marker[idx[1]], within = .sr0$within[idx[1]],
            tg = tg, v = stats::setNames(v, .sr0$sample_id[idx]))
      }
      if (length(.sc_out)) {
        .so <- do.call(rbind, .sc_out)
        log_msg("WARNING ", nrow(.so), " cut(s) derived within a parent are inconsistent ",
                "with the same cut in the other samples of the panel:")
        for (i in seq_len(min(nrow(.so), 12L))) {
          .pu <- populations_using_cut(spec, .so$marker[i], .so$within[i])
          log_msg("    ", .so$sample_id[i], " / ", .so$marker[i], " within ", .so$within[i],
                  ": ", round(.so$threshold[i], 2), " vs median ", .so$peer_median[i],
                  " of ", .so$n_peers[i], " other sample(s) (robust z ", .so$robust_z[i], ")",
                  if (length(.pu)) paste0("; used by ", paste(.pu, collapse = ", ")))
        }
        if (nrow(.so) > 12L) log_msg("    ... and ", nrow(.so) - 12L, " more")
      }
    }
    # A cut no population uses (an all-cell cut of a marker every definition
    # cuts within a parent) is recorded but not warned about: its spread
    # changes no reported number.
    .unused <- character(0)
    for (r in .split_rows) {
      .pu <- populations_using_cut(spec, r$marker, r$within)
      if (!length(.pu)) { .unused <- c(.unused, r$marker); next }
      .fmt <- function(ids) paste0(ids, " (", round(r$v[ids], 2), ")", collapse = ", ")
      log_msg("WARNING the ", r$marker, " cuts", if (!is.na(r$within)) paste0(" within ", r$within)
              else " on all cells", " fall into two groups ", round(r$tg$gap, 2),
              " apart: ", .fmt(r$tg$low), " against ", .fmt(r$tg$high),
              ". The density minimum chosen differs between files, so no single sample is ",
              "the outlier; check which minimum is right",
              if (length(.pu)) paste0(". Used by ", paste(.pu, collapse = ", ")))
    }
    .used_all <- vapply(thr_all$marker, function(k)
      length(populations_using_cut(spec, k)) > 0L, logical(1))
    .unused <- unique(c(.unused, thr_all$marker[which(thr_all$scale_outlier & !.used_all)]))
    if (length(.unused))
      log_msg("NOTE the all-cell cuts of ", paste(.unused, collapse = ", "), " differ ",
              "between samples (two groups or a scale outlier, see thresholds_used.csv), ",
              "but no population definition uses them (functional_markers.csv shows them only in ",
              "pct_positive_cd45_cut; its pct_positive uses cuts within each population)")
    n_out <- sum(thr_all$scale_outlier & .used_all, na.rm = TRUE)
    if (n_out) {
      bad <- thr_all[which(thr_all$scale_outlier & .used_all), ]
      log_msg("WARNING ", n_out, " all-cell threshold(s) inconsistent with the same marker ",
              "in other samples of the same panel; per-sample frequencies of the ",
              "populations that use them are NOT comparable. See scale_outlier in ",
              "thresholds_used.csv:")
      for (i in seq_len(min(nrow(bad), 12L))) {
        .pu <- populations_using_cut(spec, bad$marker[i])
        log_msg("    ", bad$sample_id[i], " / ", bad$marker[i], ": ",
                round(bad$threshold[i], 2), " vs peer median ",
                bad$peer_median[i], " (robust z ", bad$robust_z[i], ")",
                if (length(.pu)) paste0("; used by ", paste(.pu, collapse = ", ")))
      }
      if (nrow(bad) > 12L) log_msg("    ... and ", nrow(bad) - 12L, " more")
      # Per-marker summary: which markers are unstable, and over what range.
      sm <- do.call(rbind, lapply(split(thr_all, paste(thr_all$panel, thr_all$marker)),
        function(d) data.frame(panel = d$panel[1], marker = d$marker[1],
          n = nrow(d), median = round(median(d$threshold, na.rm = TRUE), 3),
          min = round(min(d$threshold, na.rm = TRUE), 3),
          max = round(max(d$threshold, na.rm = TRUE), 3),
          n_outlier = sum(d$scale_outlier, na.rm = TRUE),
          n_fallback = sum(no_minimum(d$source)),
          stringsAsFactors = FALSE)))
      write.csv(sm[order(-sm$n_outlier), ],
                out_file(opt$outdir, "threshold_scale_qc.csv"), row.names = FALSE)
    }
  }
  write.csv(thr_all, out_file(opt$outdir, "thresholds_used.csv"),
            row.names = FALSE)
  # Cuts a population places within its parent. A separate table, because
  # thresholds_used.csv holds one cut per sample and marker and every consumer
  # of it relies on that.
  if (length(.scoped_rows)) {
    .sr <- do.call(rbind, .scoped_rows)
    write.csv(.sr, out_file(opt$outdir, "thresholds_within_parents.csv"),
              row.names = FALSE)
    log_msg("wrote thresholds_within_parents.csv (", nrow(.sr), " cut(s) derived ",
            "within ", length(unique(.sr$within)), " parent population(s); ",
            sum(!is.finite(.sr$threshold)), " not derivable)")
  }

  # Two-marker (pair:) cuts: the direction and line chosen per sample.
  if (length(.pair_rows)) {
    .pr <- do.call(rbind, .pair_rows)
    write.csv(.pr, out_file(opt$outdir, "pair_cuts.csv"), row.names = FALSE)
    .src <- ifelse(is.na(.pr$source), "none", .pr$source)
    log_msg("wrote pair_cuts.csv (", nrow(.pr), " two-marker cut(s): ",
            sum(startsWith(.src, "valley")), " at a valley, ",
            sum(.src == "pair_corner"), " without one, through the corner of the two ",
            "markers' cuts and flagged, ", sum(startsWith(.src, "none")),
            " not placed (parent too small or marker missing))")
    if (any(.pr$angle_at_limit))
      log_msg("NOTE ", sum(.pr$angle_at_limit), " pair cut(s) found their deepest ",
              "valley at the edge of the directions tried (angle_at_limit): there the ",
              "two populations separate along one marker more than along the ",
              "diagonal, and a single-marker cut may serve as well")
    tryCatch(fig_pair_gates(pops, gates, .pr, opt$outdir),
             error = function(e) log_msg("NOTE pair_gates figure not drawn: ", conditionMessage(e)))
  }
  # Two-marker mixture contours: the cluster and contour fitted per sample.
  if (length(.contour_rows)) {
    .cr <- do.call(rbind, .contour_rows)
    write.csv(.cr, out_file(opt$outdir, "contour_cuts.csv"), row.names = FALSE)
    log_msg("wrote contour_cuts.csv (", nrow(.cr), " mixture contour(s): ", sum(.cr$fitted),
            " fitted, ", sum(!.cr$fitted), " not (parent too small, marker missing or ",
            "no fit); K at the top of the range tried in ", sum(.cr$k_at_max), ")")
    if (any(.cr$k_at_max))
      log_msg("NOTE ", sum(.cr$k_at_max), " contour fit(s) chose the largest number of ",
              "clusters tried (k_at_max): more were not tried, and the cluster kept ",
              "can change with the range; a wider k: range shows whether it does")
    tryCatch(fig_contour_gates(pops, gates, .cr, opt$outdir),
             error = function(e) log_msg("NOTE contour_gates figure not drawn: ", conditionMessage(e)))
  }

  # ---- the published spillover spreading matrix, from single stains ---------
  # Only where the controls are supplied. Named by detector, and by the marker
  # the samples carry on that detector where the first sample says.
  if (!is.null(opt[["single_stains", exact = TRUE]])) {
    .ssm <- tryCatch({
      .sf <- list.files(opt$single_stains, pattern = "[.]fcs$", full.names = TRUE,
                        ignore.case = TRUE)
      .st <- lapply(.sf, function(f) {
        r <- read_fcs_resolved(f, max_events = opt$max_events_per_file %||% 0L,
                               ignore_channels = ignore_ch)
        r$exprs <- maybe_compensate(r$exprs, r$keywords, external = .ext_spill)
        r
      })
      names(.st) <- basename(.sf)
      # An unstained tube among the controls is the reference for
      # AutoSpectral's secondary spill, and is not itself a row.
      .un <- names(.st)[grepl("unstain|autofluor", names(.st), ignore.case = TRUE)]
      if (length(.un) > 1L)
        log_msg("  --single-stains: ", length(.un), " files look unstained; the first, ",
                .un[1], ", is the unstained reference")
      .core_ref <- if (!is.null(.core))
        stats::median(.core$log10_core_area[!.core$is_control], na.rm = TRUE) else NA_real_
      spillover_spreading_matrix(.st, unstained = if (length(.un)) .un[1] else NULL,
                                 core_reference = .core_ref)
    }, error = function(e) {
      log_msg("WARNING --single-stains: ", conditionMessage(e)); NULL })
    .ctl <- if (!is.null(.ssm)) attr(.ssm, "controls") else NULL
    if (!is.null(.ctl)) {
      write.csv(.ctl, out_file(opt$outdir, "single_stain_controls.csv"), row.names = FALSE)
      log_msg("wrote single_stain_controls.csv (", sum(.ctl$status == "used"), " used, ",
              sum(.ctl$status == "refused"), " refused)")
      for (.i in which(.ctl$status == "refused"))
        log_msg("  NOTE control ", .ctl$control[.i], " refused: ", .ctl$reason[.i])
      for (.i in which(nzchar(.ctl$warnings)))
        log_msg("  NOTE control ", .ctl$control[.i], ": ", .ctl$warnings[.i])
      if (any(.ctl$particle %in% "bead-like") && any(.ctl$particle %in% "cell-like"))
        log_msg("  NOTE the controls mix beads and cells; bead and cell spectra differ, so ",
                "their rows are not interchangeable (particle in single_stain_controls.csv)")
    }
    if (!is.null(.ssm) && nrow(.ssm)) {
      .r1 <- reads[[1]]
      .mk_of <- stats::setNames(names(.r1$marker_cols),
                                .r1$channel_names[unname(.r1$marker_cols)])
      .ssm$source_marker <- unname(.mk_of[.ssm$source_detector])
      .ssm$receiver_marker <- unname(.mk_of[.ssm$receiver_detector])
      write.csv(.ssm, out_file(opt$outdir, "spillover_spreading_matrix.csv"),
                row.names = FALSE)
      log_msg("wrote spillover_spreading_matrix.csv (",
              length(unique(.ssm$control)), " single-stain control(s), ",
              nrow(.ssm), " coefficient(s))")
      # cells above a cut by less than the spreading they receive
      .spc <- tryCatch(do.call(rbind, lapply(names(pops), function(s) {
        P <- pops[[s]]
        if (is.null(P$tmat)) return(NULL)
        # Read again: the linear values were released after scoring, and every
        # stained marker is needed here, not only those a population names.
        .r <- suppressMessages(.read_one(reads[[s]]$path))
        .lin <- .r$exprs[match(reads[[s]]$file_event, .r$file_event), unname(.r$marker_cols),
                         drop = FALSE]
        colnames(.lin) <- names(.r$marker_cols)
        .tr <- transforms[[fpr$assignment[[s]]]]
        r <- spread_positive_check(.lin, vapply(names(P$thresholds), function(m)
          as.numeric(.tr$inv(P$thresholds[[m]], m)), numeric(1)), .ssm,
          gates[[s]]$masks$cd45_pos, P$scored$masks, spec)
        if (!is.null(r)) cbind(sample_id = s, r, stringsAsFactors = FALSE)
      })), error = function(e) {
        log_msg("  WARNING spread-aware check failed: ", conditionMessage(e)); NA })
      if (is.data.frame(.spc)) {
        write.csv(.spc, out_file(opt$outdir, "spread_positive_check.csv"), row.names = FALSE)
        .w <- .spc[.spc$population == "CD45+", , drop = FALSE]
        .w <- sort(tapply(.w$pct_within_spread, .w$marker, stats::median), decreasing = TRUE)
        log_msg("wrote spread_positive_check.csv. Positive cells within the spreading they ",
                "receive, median of samples: ",
                paste(sprintf("%s %.0f%%", names(.w), .w)[seq_len(min(5L, length(.w)))],
                      collapse = ", "))
      } else if (is.null(.spc)) log_msg("  NOTE the controls' detectors are not the samples' markers; ",
                     "spread_positive_check.csv not written")
    } else log_msg("NOTE --single-stains: no control gave a usable positive and ",
                   "negative population; no spreading matrix written")
  }

  # ---- mass cytometry: positive cells that metal spillover could explain -----
  if (is_mass_run(opt)) {
    .ms <- tryCatch(lapply(stats::setNames(nm = names(pops)), function(s) {
      P <- pops[[s]]
      if (is.null(P$tmat)) return(NULL)
      # Every metal channel as measured, read again: spillover comes from
      # channels without a marker too.
      .r <- suppressMessages(.read_one(reads[[s]]$path, external = NULL))
      .i <- match(reads[[s]]$file_event, .r$file_event)
      .iso <- mass_isotope(.r$channel_names)
      .k <- which(!is.na(.iso) & !duplicated(.iso))
      .x <- .r$exprs[.i, .k, drop = FALSE]
      .co <- if (startsWith(reads[[s]]$compensation %||% "", "compensated"))
        compensate_mass(.r$exprs, .ext_spill)$exprs[.i, .k, drop = FALSE]
      colnames(.x) <- .iso[.k]
      if (!is.null(.co)) colnames(.co) <- .iso[.k]
      .mk <- stats::setNames(names(.r$marker_cols), .iso[unname(.r$marker_cols)])
      .mk <- .mk[!is.na(names(.mk))]
      .tr <- transforms[[fpr$assignment[[s]]]]
      .ct <- vapply(.mk[.mk %in% names(P$thresholds)], function(m)
        as.numeric(.tr$inv(P$thresholds[[m]], m)), numeric(1))
      mass_spillover_check(.x, .ct, .mk, gates[[s]]$masks$cd45_pos, P$scored$masks, spec, .co)
    }), error = function(e) {
      log_msg("  WARNING mass spillover screen failed: ", conditionMessage(e),
              ", every other output is unaffected"); NULL })
    .mt <- mass_spillover_tables(.ms)
    if (!is.null(.mt$positive)) {
      write.csv(.mt$pairs, out_file(opt$outdir, "mass_spillover_pairs.csv"), row.names = FALSE)
      write.csv(.mt$positive, out_file(opt$outdir, "mass_spillover_positive.csv"), row.names = FALSE)
      .w <- .mt$positive[.mt$positive$population == "CD45+", , drop = FALSE]
      .w <- sort(tapply(.w$pct_explained, .w$marker, stats::median), decreasing = TRUE)
      log_msg("wrote mass_spillover_pairs.csv and mass_spillover_positive.csv. Positive cells ",
              if (is.null(.ext_spill)) "that metal spillover could explain at most" else
                "that the supplied matrix put below the cut",
              ", median of samples: ",
              paste(sprintf("%s %.0f%%", names(.w), .w)[seq_len(min(5L, length(.w)))],
                    collapse = ", "))
    } else log_msg("  NOTE no metal pair could be screened; mass_spillover_positive.csv not written")
  }

  # ---- expected spreading from the panel's reference spectra ----------------
  # What the fluorochromes predict, before any cell is looked at; joined to the
  # observed spreading below. Library spectra are read, never shipped. See
  # panel-spectral.R.
  .psc <- list()
  if (!isTRUE(opt$no_spreading) && length(reads)) {
    tryCatch({
      .ref_cache <- list()
      for (.pn in unique(unlist(fpr$assignment))) {
        .s1 <- names(fpr$assignment)[vapply(fpr$assignment, identical, logical(1), .pn)]
        .s1 <- .s1[.s1 %in% names(reads)][1]
        if (is.na(.s1)) next
        .rd <- reads[[.s1]]
        .cyt <- .rd$keywords[["$CYT"]] %||% NA_character_
        .key <- paste(opt$reference_spectra %||% "", .cyt)
        .ref <- .ref_cache[[.key]] %||% read_reference_spectra(opt$reference_spectra, .cyt)
        .ref_cache[[.key]] <- .ref
        .mc <- .rd$marker_cols
        .r <- panel_spectral_complexity(.rd$channel_names[unname(.mc)], names(.mc),
                                        .rd$descs[unname(.mc)], .ref)
        if (!is.null(.r$reason)) {
          log_msg("  ", .pn, ": expected spreading not computed: ", .r$reason)
          next
        }
        .r$pairs$panel <- .pn; .r$unmatched$panel <- rep(.pn, nrow(.r$unmatched))
        .psc[[.pn]] <- .r
        log_msg(.pn, ": expected spreading from the ", .r$instrument, " library spectra of ",
                .r$n_matched, " fluorochrome(s); complexity index ", .r$condition_number,
                if (nrow(.r$unmatched)) paste0("; no library spectrum for ",
                  paste(.r$unmatched$candidate, collapse = ", ")) else "")
      }
      if (length(.psc)) {
        .pp <- do.call(rbind, lapply(.psc, function(x) {
          x$pairs$complexity_index <- x$condition_number
          x$pairs$instrument <- x$instrument
          x$pairs }))
        .pp$basis <- "expected, from library spectra"
        write.csv(.pp, out_file(opt$outdir, "panel_spectral_complexity.csv"), row.names = FALSE)
        .um <- do.call(rbind, lapply(.psc, `[[`, "unmatched"))
        if (!is.null(.um) && nrow(.um))
          write.csv(.um, out_file(opt$outdir, "panel_unmatched_fluorochromes.csv"),
                    row.names = FALSE)
        log_msg("wrote panel_spectral_complexity.csv (", nrow(.pp), " fluorochrome pair(s))")
      }
    }, error = function(e)
      log_msg("  WARNING expected spreading failed: ", conditionMessage(e),
              ", every other output is unaffected"))
  }

  # ---- spillover spreading ---------------------------------------------------
  # Diagnostic only, and the explanation for a class of quantile_fallback this
  # package could otherwise only report without a cause.
  if (!isTRUE(opt$no_spreading)) {
    .sp <- tryCatch(run_spreading_report(pops, gates, thr_all, fpr$assignment,
                                         max_samples = opt$spreading_max_samples %||% 8L,
                                         exclude = c(declared_controls(smap),
                                           names(verdicts)[vapply(verdicts, function(v)
                                             !identical(v$qc_status %||% "pass", "pass"),
                                             logical(1))])),
                    error = function(e) {
                      log_msg("  WARNING spreading report failed: ", conditionMessage(e),
                              ", every other output is unaffected")
                      NULL
                    })
    if (!is.null(.sp) && length(.psc)) {
      # The library's prediction beside what the cells showed, per pair.
      .hot <- do.call(rbind, lapply(.psc, function(x) rbind(
        data.frame(panel = x$pairs$panel, a = x$pairs$marker_a, b = x$pairs$marker_b,
                   h = x$pairs$hotspot),
        data.frame(panel = x$pairs$panel, a = x$pairs$marker_b, b = x$pairs$marker_a,
                   h = x$pairs$hotspot))))
      .sp$pairs$expected_hotspot <- .hot$h[match(
        paste(.sp$pairs$panel, .sp$pairs$source, .sp$pairs$receiver, sep = "\r"),
        paste(.hot$panel, .hot$a, .hot$b, sep = "\r"))]
      .ok <- is.finite(.sp$pairs$expected_hotspot) & is.finite(.sp$pairs$median_spreading)
      if (sum(.ok) >= 10L) {
        .rho <- suppressWarnings(stats::cor.test(.sp$pairs$expected_hotspot[.ok],
                  .sp$pairs$median_spreading[.ok], method = "spearman", exact = FALSE))
        log_msg("  expected (library hotspot) against observed spreading: Spearman rho ",
                round(unname(.rho$estimate), 2), " over ", sum(.ok), " ordered pair(s), p ",
                signif(.rho$p.value, 2))
      }
    }
    if (!is.null(.sp)) {
      write.csv(.sp$pairs, out_file(opt$outdir, "spreading_pairs.csv"),
                row.names = FALSE)
      write.csv(.sp$receivers, out_file(opt$outdir, "spreading_receivers.csv"),
                row.names = FALSE)
      .spread_receivers <- .sp$receivers
      .nb <- sum(grepl("^unresolved and heavily spread", .sp$receivers$verdict))
      log_msg("wrote spreading_pairs.csv and spreading_receivers.csv (",
              sum(.sp$pairs$substantial, na.rm = TRUE), " of ", nrow(.sp$pairs),
              " channel pair(s) widen the receiver's negative population by 25% ",
              "or more)")
      if (.nb)
        log_msg("  NOTE ", .nb, " marker(s) both fail to resolve a density ",
                "minimum in most samples AND receive substantial spreading. ",
                "For those the cut is unresolved because of the panel, and no ",
                "gating strategy recovers it. See spreading_receivers.csv")
    }
  }

  # ---- residual spillover: compensation and unmixing errors -----------------
  # CompensAID's Secondary Stain Index on this run's own cuts, and AutoSpectral's
  # residual slope on the linear scale; see residual-spillover.R. Diagnostic
  # only, under the same switch as the spreading report.
  if (!isTRUE(opt$no_spreading)) {
    .rs <- tryCatch(run_residual_spillover_report(pops, gates, transforms, fpr$assignment,
                      cores = {
                        .t <- suppressWarnings(as.integer(opt$threads %||% 0L))
                        if (is.na(.t) || .t < 1L)
                          max(1L, (parallel::detectCores() %||% 2L) - 1L) else .t
                      },
                      exclude = c(declared_controls(smap),
                        names(verdicts)[vapply(verdicts, function(v)
                          !identical(v$qc_status %||% "pass", "pass"), logical(1))])),
                    error = function(e) {
                      log_msg("  WARNING residual spillover screen failed: ",
                              conditionMessage(e), ", every other output is unaffected")
                      NULL
                    })
    if (!is.null(.rs)) {
      write.csv(.rs$pairs, out_file(opt$outdir, "residual_spillover_pairs.csv"),
                row.names = FALSE)
      # The same table read per sample: which sample carries residuals the
      # others do not. Every sample is screened, not a subset, because a sample
      # left out could not be named.
      .uq <- tryCatch(sample_unmixing_verdict(.rs$per_sample,
                        dates = stats::setNames(parse_fcs_date(acquisition_dates(reads)),
                                                names(reads))),
                      error = function(e) {
                        log_msg("  WARNING per-sample unmixing check failed: ", conditionMessage(e))
                        NULL
                      })
      write.csv(.uq$per_sample %||% .rs$per_sample,
                out_file(opt$outdir, "residual_spillover_samples.csv"), row.names = FALSE)
      if (!is.null(.uq)) {
        write.csv(.uq$samples, out_file(opt$outdir, "unmixing_qc.csv"), row.names = FALSE)
        .uq_bad <- .uq$samples[grepl("^check", .uq$samples$verdict), , drop = FALSE]
        log_msg("wrote unmixing_qc.csv (", nrow(.uq$samples), " sample(s) screened, ",
                nrow(.uq_bad), " to check)")
        for (.i in seq_len(nrow(.uq_bad)))
          log_msg("  WARNING ", .uq_bad$sample_id[.i], ": ", .uq_bad$verdict[.i], " (",
                  .uq_bad$n_over_sample_specific[.i], " with too much and ",
                  .uq_bad$n_under_sample_specific[.i], " with too little subtracted that the other ",
                  "samples do not share: ", paste(Filter(nzchar,
                    c(.uq_bad$worst_over[.i], .uq_bad$worst_under[.i])), collapse = "; "),
                  "). Compare its matrix or reference controls with the other samples'; ",
                  "the sample is kept")
        tryCatch(fig_unmixing_qc(.uq, out_file(opt$outdir, "unmixing_qc.png"), sep = .sepw),
                 error = function(e)
                   log_msg("  WARNING unmixing_qc.png not drawn: ", conditionMessage(e)))
        # One figure per sample named here, or whose matrix was flagged on
        # reading. A folder from an earlier run may hold samples no longer named.
        .uq_dir <- out_dir(opt$outdir, "unmixing_qc", format = "png")
        unlink(list.files(.uq_dir, "[.]png$", full.names = TRUE))
        .uq_why <- stats::setNames(.uq_bad$verdict, .uq_bad$sample_id)
        .cst_bad <- .cst[nzchar(.cst$flags), , drop = FALSE]
        for (s in setdiff(intersect(.cst_bad$sample_id, .uq$samples$sample_id), names(.uq_why)))
          .uq_why[[s]] <- paste("Spillover matrix to check:", .cst_bad$flags[.cst_bad$sample_id == s][1])
        if (length(.uq_why) > 30L) {
          log_msg("  NOTE ", length(.uq_why), " samples flagged; unmixing_qc/ holds a figure for ",
                  "the first 30")
          .uq_why <- utils::head(.uq_why, 30L)
        }
        if (length(.uq_why)) dir.create(.uq_dir, showWarnings = FALSE, recursive = TRUE)
        for (s in names(.uq_why)) tryCatch(
          fig_unmixing_sample(.uq, s, pops, gates, out_file(.uq_dir,
            paste0(gsub("[^A-Za-z0-9._-]+", "_", s), ".png")), reason = .uq_why[[s]], sep = .sepw),
          error = function(e)
            log_msg("  WARNING unmixing_qc/ figure for ", s, " not drawn: ", conditionMessage(e)))
      }
      .vt <- table(factor(.rs$pairs$verdict, levels = c("too much subtracted",
        "lower background without a trend: cell type, not an error",
        "too little subtracted, or co-expression", "not identifiable: co-expression",
        "higher background without a trend: cell type, not an error")))
      log_msg("wrote residual_spillover_pairs.csv (", nrow(.rs$pairs), " pair(s): ",
              .vt[[1]], " with too much subtracted (median SSI < -1 with a trend), ", .vt[[3]],
              " too little subtracted, or co-expression, ", .vt[[4]],
              " not identifiable, ", .vt[[2]] + .vt[[5]],
              " background offsets without a trend)")
      .oc <- .rs$pairs[.rs$pairs$verdict == "too much subtracted", , drop = FALSE]
      for (.i in seq_len(min(5L, nrow(.oc))))
        log_msg("  NOTE ", .oc$source[.i], " -> ", .oc$receiver[.i], ": median SSI ",
                .oc$median_ssi[.i], ", slope among source-positives ",
                .oc$median_slope_within_positives[.i],
                " (", .oc$n_samples_ssi_below_minus1[.i], " of ", .oc$n_samples[.i],
                " samples below -1). Check this pair's spillover value or reference control")
    }
  }

  # ---- what the unmixing left unexplained, where the raw files are given ------
  if (!is.null(opt[["raw_files", exact = TRUE]])) tryCatch({
    .ur <- run_unmixing_residual(
      vapply(reads, function(r) as.character(r$path %||% NA_character_), ""), opt$raw_files)
    .mk <- reads[[1]]
    .mk <- stats::setNames(names(.mk$marker_cols), .mk$channel_names[unname(.mk$marker_cols)])
    .mk_of <- function(ch) unname(.mk[make.names(ch)])
    write.csv(.ur$samples, out_file(opt$outdir, "unmixing_residual.csv"), row.names = FALSE)
    .ok <- .ur$samples$status == "computed"
    log_msg("wrote unmixing_residual.csv (", sum(.ok), " of ", nrow(.ur$samples),
            " sample(s) computed)")
    for (.w in unique(.ur$samples$status[!.ok]))
      log_msg("  NOTE ", sum(.ur$samples$status == .w), " sample(s): ", .w)
    if (length(unique(stats::na.omit(.ur$samples$matrix_id))) > 1L)
      log_msg("  NOTE the samples were unmixed with ",
              length(unique(stats::na.omit(.ur$samples$matrix_id))),
              " different sets of spectra (matrix_id)")
    if (!is.null(.ur$dyes)) {
      .ur$dyes <- cbind(.ur$dyes[, 1:2], marker = .mk_of(.ur$dyes$channel), .ur$dyes[, -(1:2)])
      write.csv(.ur$dyes, out_file(opt$outdir, "unmixing_residual_dyes.csv"), row.names = FALSE)
      .chs <- unique(.ur$dyes$channel)
      fig_unmixing_residual(.ur, out_file(opt$outdir, "unmixing_residual.png"),
                            labels = stats::setNames(.mk_of(.chs), .chs))
      .rd <- .ur$dyes[.ur$dyes$readable %in% TRUE, , drop = FALSE]
      .sh <- sort(tapply(.rd$residual_share, .rd$channel, stats::median), decreasing = TRUE)
      log_msg("wrote unmixing_residual_dyes.csv", if (length(.sh)) paste0(
        ". Largest misfit against the reference spectrum: ",
        paste(sprintf("%s %.1f%%", names(.sh), 100 * .sh)[seq_len(min(3L, length(.sh)))],
              collapse = ", ")))
    }
  }, error = function(e)
    log_msg("  WARNING unmixing residual failed: ", conditionMessage(e)))

  # ---- extracted autofluorescence --------------------------------------------
  # Files unmixed with autofluorescence extraction carry it as channels no gate
  # reads. See R/autofluorescence-qc.R for what they can and cannot show.
  if (any(vapply(reads, function(r) !is.null(r[["af"]]), logical(1)))) tryCatch({
    .afl <- autofluorescence_levels(reads, gates, pops,
      dates = stats::setNames(parse_fcs_date(acquisition_dates(reads)), names(reads)))
    if (!is.null(.afl)) {
      write.csv(.afl, out_file(opt$outdir, "autofluorescence_qc.csv"), row.names = FALSE)
      log_msg("wrote autofluorescence_qc.csv (", length(unique(.afl$sample_id)), " sample(s), ",
              length(unique(.afl$channel)), " channel(s))")
    }
    .afi <- autofluorescence_index(reads, gates, pops)
    if (!is.null(.afi)) {
      write.csv(.afi, out_file(opt$outdir, "autofluorescence_index.csv"), row.names = FALSE)
      log_msg("wrote autofluorescence_index.csv (cells per autofluorescence spectrum)")
    }
    .afs <- if (!isTRUE(opt$no_spreading)) autofluorescence_spill(
      reads, gates, pops, transforms, fpr$assignment, cofactors,
      exclude = c(declared_controls(smap), names(verdicts)[vapply(verdicts, function(v)
        !identical(v$qc_status %||% "pass", "pass"), logical(1))]),
      cores = {
        .t <- suppressWarnings(as.integer(opt$threads %||% 0L))
        if (is.na(.t) || .t < 1L) max(1L, (parallel::detectCores() %||% 2L) - 1L) else .t
      })
    if (!is.null(.afs)) {
      write.csv(.afs$pairs, out_file(opt$outdir, "autofluorescence_spill.csv"), row.names = FALSE)
      write.csv(.afs$per_sample, out_file(opt$outdir, "autofluorescence_spill_samples.csv"),
                row.names = FALSE)
      .fall <- .afs$pairs[grepl("^falls", .afs$pairs$verdict), , drop = FALSE]
      .rise <- .afs$pairs[grepl("^rises", .afs$pairs$verdict), , drop = FALSE]
      log_msg("wrote autofluorescence_spill.csv (", nrow(.afs$pairs), " channel and marker ",
              "pair(s): ", nrow(.fall), " falling and ", nrow(.rise), " rising with ",
              "autofluorescence)")
      for (.i in seq_len(min(5L, nrow(.fall))))
        log_msg("  NOTE ", .fall$marker[.i], " falls below its negatives as ",
                .fall$af_channel[.i], " rises (median SSI ", .fall$median_ssi[.i], ", ",
                .fall$n_samples_falling[.i], " of ", .fall$n_samples[.i], " samples): ",
                "autofluorescence was probably subtracted in excess. Check the unstained ",
                "reference used for unmixing")
    }
  }, error = function(e)
    log_msg("  WARNING autofluorescence checks failed: ", conditionMessage(e)))

  # ---- controls that could not serve as controls -----------------------------
  # A refused control is a finding about the experiment, not an internal detail.
  # Either the tube is brighter than the sample in a channel it is supposed to
  # lack, or it holds too few events to place a cut on. Both mean the threshold
  # came from the sample's own data after all, and a reader comparing this run
  # against one without controls needs to know which channels that applies to.
  if (length(.ctrl_refused)) {
    .cr <- do.call(rbind, .ctrl_refused)
    write.csv(.cr, out_file(opt$outdir, "controls_refused.csv"), row.names = FALSE)
    log_msg("wrote controls_refused.csv (", nrow(.cr), " channel(s) where the ",
            "declared control could not anchor a cut)")
    for (.r in unique(.cr$reason)) {
      .mk <- sort(unique(.cr$marker[.cr$reason == .r]))
      log_msg("  NOTE ", .r, ": ", paste(.mk, collapse = ", "),
              ". The threshold came from the sample's own data instead.")
    }
  }

  # ---- derived cut against its FMO-anchored equivalent -----------------------
  # The diagnostic the FMO feature exists for. Scaled by the threshold's own
  # uncertainty where that is available, because a gap of 0.3 units means nothing
  # until you know whether the cut moves by 0.05 or by 0.5 under resampling. Runs
  # after thr_all is complete and after STEP 4b, so `unc` is populated.
  if (length(.fmo_used)) {
    .fa <- tryCatch(fmo_agreement(thr_all, do.call(rbind, .fmo_used),
                                  unc = unc$thresholds),
                    error = function(e) {
                      log_msg("  WARNING FMO agreement failed: ", conditionMessage(e),
                              ", every other output is unaffected")
                      NULL
                    })
    if (!is.null(.fa) && nrow(.fa)) {
      write.csv(.fa, out_file(opt$outdir, "fmo_agreement.csv"), row.names = FALSE)
      .nd <- sum(grepl("^derived cut well", .fa$verdict))
      log_msg("wrote fmo_agreement.csv (", nrow(.fa), " comparison(s), ",
              .nd, " where the derived cut and the FMO disagree by more than ",
              "the cut's own uncertainty can explain)")
      if (.nd)
        log_msg("  NOTE a derived cut far ABOVE its FMO is discarding real ",
                "signal; far BELOW, it is calling spillover positive. See the ",
                "verdict column")
    }
  }

  # Two DIFFERENT exclusion reasons are recorded separately, because conflating
  # them produces a false statement in every figure caption:
  #   is_control = TRUE  -- an unstained control tube. Its CD45+ parent is a
  #     quantile-fallback slice, so every percentage is a fraction of an arbitrary
  #     top-N% cut.
  #   qc_status = "failed" -- a BIOLOGICAL sample whose staining or CD45 gate did
  #     not work. Also not comparable, but it is a patient, not a control, and a
  #     caption that reports it as a control misstates the cohort.
  # Rows are retained either way (useful for spotting reagent carry-over and for
  # auditing exclusions) but neither may be compared against stained samples,
  # which is why the figures plot only `qc_status == "pass"`.
  freq <- .core_freq()
  # ---- absolute concentrations, when an external blood count is supplied ------
  # `count` in this table is an EVENT count, not a cell number: it counts events
  # the instrument recorded, which depends on how long the tube was run and on
  # --max-events-per-file, so it is not comparable between samples and must never
  # be plotted as if it were a biological quantity.
  #
  # A frequency is comparable but compositional -- populations are constrained to
  # sum to 100%, so one lineage expanding forces every other to fall. Deciding
  # whether a cohort has FEWER NK cells or simply MORE of something else requires
  # an absolute scale, which a cytometer cannot supply because it does not measure
  # the volume it sampled. wbc_per_ul from a haemogram supplies it:
  #
  #     cells/uL(population) = pct_of_cd45_pos/100 * wbc_per_ul
  #
  # CD45+ is the denominator and CD45 marks leukocytes, so the total leukocyte
  # concentration is the correct scale factor for this hierarchy.
  # Built from `patients` + `smap`, NOT from the per-cell table: `cells` is scoped
  # to the embedding loop and holds only the LAST panel, so reading it here would
  # silently drop every sample in every other panel.
  freq$cells_per_ul <- NA_real_
  wbc_lookup <- NULL
  if (!is.null(patients) && "wbc_per_ul" %in% names(patients) &&
      !is.null(smap) && "patient_id" %in% names(smap)) {
    k <- smap[, intersect(c("sample_id", "well", "patient_id"), names(smap)),
              drop = FALSE]
    k$sample_id <- k$sample_id %||% k$well
    pw <- patients[, c("patient_id", "wbc_per_ul")]
    pw <- pw[!is.na(pw$wbc_per_ul), , drop = FALSE]
    if (nrow(pw)) {
      # Same case/whitespace-insensitive matching the covariate join uses, so a
      # bench-typed sample map and a clinically-exported table still line up.
      k$.j  <- norm_id(k$patient_id)
      pw$.j <- norm_id(pw$patient_id)
      m <- merge(k, pw[, c(".j", "wbc_per_ul")], by = ".j", all.x = TRUE)
      m <- m[!is.na(m$wbc_per_ul) & !is.na(m$sample_id), , drop = FALSE]
      if (nrow(m))
        wbc_lookup <- setNames(parse_sheet_number(m$wbc_per_ul), m$sample_id)
    }
  }
  # A haemogram reports WBC in 10^3/uL (G/L), 4 to 11 in health, and a sheet
  # exported with thousands separators can put 6.500 for 6,500. Either read as
  # cells/uL makes every concentration a thousandth of the truth. Blood
  # leukocytes run from a few hundred to some 100,000 per uL even in disease,
  # so values outside that are named rather than used silently.
  if (!is.null(wbc_lookup)) {
    .odd <- wbc_lookup[is.finite(wbc_lookup) & (wbc_lookup < 100 | wbc_lookup > 2e5)]
    if (length(.odd))
      log_msg("  WARNING wbc_per_ul outside 100-200,000 cells/uL for ",
              length(.odd), " sample(s) (", paste(utils::head(sprintf("%s = %g",
              names(.odd), .odd), 4), collapse = ", "), "). A value like 6.5 is ",
              "10^3/uL; enter cells/uL (6500), or every cells_per_ul is 1000x off")
  }
  # DUAL-PLATFORM COUNTING NEEDS WHOLE BLOOD. The percentage and the blood
  # count must describe the same specimen (Brando et al. 2000): a PBMC
  # preparation has lost its granulocytes, so its %CD45+ times the blood's WBC
  # is not a concentration of anything. A sample whose type says so gets none.
  if (!is.null(wbc_lookup)) {
    .st <- sample_types(smap, patients)
    if (is.null(.st)) {
      log_msg("NOTE cells_per_ul assumes whole blood (lysed, not density-",
              "separated): it multiplies each population's share of CD45+ ",
              "cells by the blood's WBC. Add a sample_type column to the sheet ",
              "and PBMC samples are left out of it")
    } else {
      .not_wb <- names(.st)[grepl(non_whole_blood_pattern(), .st, ignore.case = TRUE)]
      .not_wb <- intersect(.not_wb, names(wbc_lookup))
      if (length(.not_wb)) {
        wbc_lookup <- wbc_lookup[setdiff(names(wbc_lookup), .not_wb)]
        log_msg("NOTE ", length(.not_wb), " sample(s) are not whole blood by ",
                "their sample_type (", paste(utils::head(unique(.st[.not_wb]), 3),
                                             collapse = ", "), "), so no ",
                "cells_per_ul: a share of a PBMC preparation times a blood count ",
                "is not a concentration")
      }
      if (!length(wbc_lookup)) wbc_lookup <- NULL
    }
  }
  if (!is.null(wbc_lookup)) {
    hit <- freq$sample_id %in% names(wbc_lookup)
    # THE DENOMINATOR THE BLOOD COUNT DESCRIBES. A haemogram's WBC counts every
    # leukocyte, dead ones included, and dual-platform protocols take the share
    # of CD45+ events without a viability gate for that reason (Brando et al.
    # 2000). pct_of_cd45_pos is a share of LIVE CD45+ cells, so it is scaled by
    # the live fraction of the CD45+ singlets before it multiplies the WBC.
    .live_f <- vapply(unique(freq$sample_id[hit]), function(s)
      live_share_of_cd45(gates[[s]]), numeric(1))
    freq$cells_per_ul[hit] <- round(
      freq$pct_of_cd45_pos[hit] / 100 * .live_f[freq$sample_id[hit]] *
        wbc_lookup[freq$sample_id[hit]], 2)
    if (any(.live_f < 1, na.rm = TRUE))
      log_msg("  cells_per_ul scaled by the live share of CD45+ singlets (median ",
              signif(stats::median(.live_f, na.rm = TRUE), 3), "), since the WBC ",
              "counts dead leukocytes too")
    n_s <- length(unique(freq$sample_id[hit]))
    log_msg("absolute concentrations derived for ", n_s, "/",
            length(unique(freq$sample_id)), " sample(s) from wbc_per_ul")
    if (n_s < length(unique(freq$sample_id)))
      log_msg("  NOTE samples without wbc_per_ul have cells_per_ul = NA; ",
              "absolute-count comparisons are restricted to the ", n_s,
              " sample(s) that have it")
  } else {
    # Stated once, plainly, because the absence changes which conclusions the
    # output can support -- it is not a missing nicety.
    log_msg("NOTE no wbc_per_ul column in the patient table, so no absolute cell ",
            "counts. `count` is an EVENT count (acquisition-dependent, capped by ",
            "--max-events-per-file) and is NOT a cell number: report ",
            "pct_of_cd45_pos, not count. Add wbc_per_ul (cells/uL, from a ",
            "haemogram) to the patient table to obtain cells/uL.")
  }
  # Uncertainty columns are APPENDED, never inserted, and only when the analysis
  # ran. Every column this table has always had keeps its name, its meaning and
  # its position, so a script reading it by name or by position is unaffected and
  # the values themselves are bit-identical to a run with --no-uncertainty.
  if (!is.null(freq) && !is.null(unc) && !is.null(unc$frequencies)) {
    .uf <- unc$frequencies
    .k <- match(paste(freq$sample_id, freq$population, sep = "\r"),
                paste(.uf$sample_id, .uf$population, sep = "\r"))
    freq$u_pct_points     <- .uf$u_pct_points[.k]
    freq$pct_lo           <- round(pmax(0, freq$pct_of_cd45_pos -
                                          .uf$u_pct_points[.k]), 4)
    freq$pct_hi           <- round(freq$pct_of_cd45_pos +
                                     .uf$u_pct_points[.k], 4)
    freq$u_n_terms        <- .uf$n_terms[.k]
    freq$u_n_terms_missing <- .uf$n_terms_missing[.k]
    # Counting uncertainty and the detection limits follow the same rule: append
    # only. u_pct_points above still means gate placement alone and still holds
    # the value it always did, and pct_lo/pct_hi are still built from it.
    if ("u_total_pct_points" %in% names(.uf)) {
      freq$n_parent_events        <- .uf$n_parent_events[.k]
      freq$u_counting_pct_points  <- .uf$u_counting_pct_points[.k]
      freq$u_total_pct_points     <- .uf$u_total_pct_points[.k]
      freq$pct_lo_total <- round(pmax(0, freq$pct_of_cd45_pos -
                                        .uf$u_total_pct_points[.k]), 4)
      freq$pct_hi_total <- round(freq$pct_of_cd45_pos +
                                   .uf$u_total_pct_points[.k], 4)
      freq$lod_pct    <- .uf$lod_pct[.k]
      freq$loq_pct    <- .uf$loq_pct[.k]
      freq$detection  <- .uf$detection[.k]
    }
  }
  # ---- the uncertainty of cells_per_ul ---------------------------------------
  # A concentration is a share times a blood count, so its relative
  # uncertainty is the two relative uncertainties in quadrature: the share's
  # (gate placement and counting, u_total_pct_points) and the WBC's own. The
  # WBC's is not in the FCS data; a `wbc_cv` column in the patient table
  # (relative, 0.05 or 5 for 5%) supplies it, and without one the column says
  # the haemogram's error is not included.
  if (any(is.finite(freq$cells_per_ul)) && "u_total_pct_points" %in% names(freq)) {
    .cv <- sample_wbc_cv(patients, smap)
    .rel <- ifelse(freq$pct_of_cd45_pos > 0, freq$u_total_pct_points / freq$pct_of_cd45_pos, NA_real_)
    .cvs <- unname(.cv[freq$sample_id]); .has <- is.finite(.cvs)
    freq$cells_per_ul_u <- round(freq$cells_per_ul *
                                   sqrt(.rel^2 + ifelse(.has, .cvs, 0)^2), 2)
    freq$cells_per_ul_u_basis <- ifelse(!is.finite(freq$cells_per_ul), NA_character_,
      ifelse(.has, "share and WBC (wbc_cv)",
             "share only: the WBC's own error is not included (no wbc_cv)"))
  }
  # ---- external total cell counts -------------------------------------------
  # One measured yield per acquisition, joined on patient AND timepoint. Loaded
  # HERE, before the frequency table is written, because that table is where the
  # number is wanted: an earlier arrangement loaded it several hundred lines
  # further down and the flag produced total_counts.csv and nothing else, which
  # is worse than not accepting the flag at all.
  #
  # Kept separate from --absolute-counts below: that is a measured number per
  # population, never multiplied by anything this run computed, whereas this is
  # a scale factor that is. See R/total-counts.R for why both exist and what the
  # dual-platform derivation costs.
  .total_counts <- NULL
  if (!is.null(opt[["total_counts", exact = TRUE]])) {
    log_step("STEP 6b - external total cell counts")
    .total_counts <- tryCatch(
      load_total_counts(opt[["total_counts", exact = TRUE]], smap, opt$outdir),
      error = function(e) {
        log_msg("  WARNING --total-counts failed: ", conditionMessage(e),
                ". Every other output is unaffected.")
        NULL
      })
    if (!is.null(.total_counts)) {
      .total_counts <- .total_counts[.total_counts$sample_id %in% names(verdicts),
                                     , drop = FALSE]
      if (!nrow(.total_counts)) {
        log_msg("  NOTE --total-counts: no matched acquisition is part of this run")
        .total_counts <- NULL
      } else {
        write.csv(.total_counts, out_file(opt$outdir, "total_counts.csv"),
                  row.names = FALSE)
        log_msg("wrote total_counts.csv (", nrow(.total_counts), " acquisition(s))")
      }
    }
    # The share this multiplies is pct_of_cd45_pos, the declared run's own
    # abundance measure, not explore's pct_of_gated. Columns are appended, so a
    # reader who ignores them sees the table they have always seen.
    if (!is.null(.total_counts) && !is.null(freq) && nrow(freq)) {
      freq <- attach_absolute_cells(freq, .total_counts,
                                    share_col = "pct_of_cd45_pos")
      .ncov <- sum(!is.na(freq$cells_absolute))
      log_msg("  cells_absolute added to population_frequencies.csv (",
              .ncov, " of ", nrow(freq), " row(s); the rest are acquisitions ",
              "with no external total)")

      # PER MILLILITRE OF BLOOD, where the sheet says how much was drawn.
      #
      # An external yield is the cells recovered from one draw, and the draws
      # are not the same size: on this cohort d0 and d3 are 18 mL and d7 is
      # 27 mL. Comparing raw yields across timepoints therefore confounds the
      # biology with the phlebotomy -- d7 looks 50% richer before a single cell
      # has changed. Dividing by the volume removes that, and cells/mL is the
      # quantity a haemogram reports anyway, so it is also the one that can be
      # compared against clinical numbers.
      #
      # Added as its own column rather than replacing cells_absolute: the raw
      # yield is what was measured, the per-mL figure is derived from it, and a
      # reader should be able to see both.
      if (!is.null(smap) && "blood_volume_ml" %in% names(smap)) {
        vol <- suppressWarnings(as.numeric(smap$blood_volume_ml))
        names(vol) <- smap$sample_id
        v <- unname(vol[freq$sample_id])
        v[!is.finite(v) | v <= 0] <- NA_real_
        freq$blood_volume_ml <- v
        freq$cells_per_ml <- freq$cells_absolute / v
        log_msg("  cells_per_ml added (", sum(!is.na(freq$cells_per_ml)),
                " row(s)); draw volumes ",
                paste(sort(unique(stats::na.omit(v))), collapse = "/"),
                " mL. Yields are NOT comparable between timepoints without this.")
      }
    }
  }

  if (!is.null(freq) && nrow(freq)) {
    freq$cuts_without_minimum <- population_cuts_without_minimum(
      freq, spec, thr_all, if (exists(".sr", inherits = FALSE)) .sr else NULL)
    freq$cut_above_positive_peak <- population_cuts_above_positive_peak(
      freq, spec, thr_all, if (exists(".sr", inherits = FALSE)) .sr else NULL)
    # A skipped CD45 gate makes every live cell the parent (--auto-fix-gates
    # in tissue with few leukocytes, or a panel without CD45): the percentages
    # are then of live cells, not of leukocytes.
    freq$parent_is_all_live <- vapply(as.character(freq$sample_id), function(s)
      isTRUE(startsWith(as.character(gates[[s]]$cd45_source %||% ""), "skipped")), logical(1))
    if (any(freq$parent_is_all_live[!freq$sample_id %in% declared_controls(smap)]))
      log_msg("WARNING the CD45 gate was skipped in ",
              length(unique(freq$sample_id[freq$parent_is_all_live])), " sample(s): their ",
              "percentages are of all live cells, not of leukocytes (parent_is_all_live in ",
              "population_frequencies.csv)")
    .po <- population_overlaps(freq, if (exists(".ovl", inherits = FALSE)) .ovl else NULL)
    freq$overlaps_with <- .po$text
    freq$cut_unstable <- population_unstable_cuts(
      freq, spec, if (exists("unc", inherits = FALSE) && !is.null(unc)) unc$thresholds else NULL)
    # Named per population as the other notes are: the per-threshold NOTE names
    # a marker, and a reader of the frequency table looks for a population.
    # "Most samples" counts the samples of the study only: in a set with many
    # FMO or background controls (11 of 17 samples in an open OMIP set) the
    # controls would otherwise decide which populations are named.
    .in_most <- function(flag) {
      k <- !freq$sample_id %in% declared_controls(smap)
      if (!any(k)) k <- rep(TRUE, nrow(freq))
      m <- tapply(flag[k], freq$population[k], mean)
      names(m)[!is.na(m) & m >= 0.5]
    }
    .cun <- .in_most(nzchar(freq$cut_unstable))
    if (length(.cun))
      log_msg("NOTE ", length(.cun), " population(s) rest on a cut found in fewer than 80% ",
              "of resamples in most samples: ", paste(utils::head(.cun, 12), collapse = ", "),
              if (length(.cun) > 12) ", ..." else "",
              ". The data barely determine where they start (see cut_unstable in ",
              "population_frequencies.csv)")
    # More than a third: in the open data sets whose definitions are clean the
    # median largest share per population was 2-4.5%, and the populations
    # above a third were real ambiguities (pDC against non-classical
    # monocytes 80-87%, lung CD11c+ Siglec F+ CD64+ cells against B cells).
    .pov <- .in_most(.po$max_share > 1 / 3)
    if (length(.pov))
      log_msg("WARNING ", length(.pov), " population(s) share more than a third of their events ",
              "with a definition of another lineage in most samples: ",
              paste(utils::head(.pov, 12), collapse = ", "),
              ". Their frequencies are not a count of one cell type (see overlaps_with in ",
              "population_frequencies.csv)")
    freq$cut_on_spread_receiver <- population_cuts_on_spread_receivers(
      freq, spec, if (exists(".spread_receivers", inherits = FALSE)) .spread_receivers else NULL)
    .csr <- .in_most(nzchar(freq$cut_on_spread_receiver))
    if (length(.csr))
      log_msg("NOTE ", length(.csr), " population(s) are defined by a tail-gate cut on a ",
              "channel that receives substantial spillover spreading: ",
              paste(utils::head(.csr, 12), collapse = ", "), if (length(.csr) > 12) ", ..." else "",
              ". Spread negative cells land above such a cut, so for an 'above' condition ",
              "the frequency is an upper bound (see cut_on_spread_receiver in ",
              "population_frequencies.csv and spreading_receivers.csv)")
    if (length(.bmap))
      freq <- background_frequencies(freq, .bmap,
                                     if (exists(".sr", inherits = FALSE)) .sr else NULL, spec)
    # Named in the log where most of a population's samples rest on such a cut.
    .cwm <- .in_most(nzchar(freq$cuts_without_minimum))
    if (length(.cwm))
      log_msg("NOTE ", length(.cwm), " population(s) rest on a cut with no density minimum ",
              "(a tail gate) in most samples: ", paste(utils::head(.cwm, 12), collapse = ", "),
              if (length(.cwm) > 12) ", ..." else "",
              ". Their frequencies depend on where that convention puts the cut; for rare ",
              "functional populations set the cut on a control (see cuts_without_minimum ",
              "in population_frequencies.csv)")
    .cap <- nzchar(freq$cut_above_positive_peak) & !freq$sample_id %in% declared_controls(smap)
    if (any(.cap))
      log_msg("WARNING ", length(unique(freq$population[.cap])), " population(s) in ",
              length(unique(freq$sample_id[.cap])), " sample(s) use a cut above a main peak that ",
              "lies far above zero signal: ",
              paste(utils::head(unique(freq$population[.cap]), 12), collapse = ", "),
              if (length(unique(freq$population[.cap])) > 12) ", ..." else "",
              ". Most cells may carry the marker and be counted as negative; on conventional ",
              "flow cytometry it can also be autofluorescence. Check the gating page, and use ",
              "an FMO or a thresholds: entry (cut_above_positive_peak in population_frequencies.csv)")
  }
  write.csv(freq, out_file(opt$outdir, "population_frequencies.csv"), row.names = FALSE)
  unlink(out_file(opt$outdir, "population_frequencies.partial.csv"))
  # The anchors' own frequencies: the technical error of staining, measurement
  # and gating together.
  .bc <- opt[["batch_column", exact = TRUE]]
  if (!is.null(.anchors) && !is.null(.bc) && .bc %in% names(smap)) {
    .af <- anchor_frequency_qc(freq, .anchors,
                               stats::setNames(as.character(smap[[.bc]]), smap$sample_id))
    if (!is.null(.af)) {
      write.csv(.af, out_file(opt$outdir, "anchor_frequencies.csv"), row.names = FALSE)
      log_msg("wrote anchor_frequencies.csv (technical spread over the batches: median CV ",
              round(stats::median(.af$cv_pct, na.rm = TRUE), 1), "%)")
    }
  }

  unav <- do.call(rbind, lapply(names(pops), function(s) {
    u <- pops[[s]]$scored$unavailable
    if (!length(u)) return(NULL)
    data.frame(sample_id = s, population = names(u), reason = unlist(u),
               row.names = NULL, stringsAsFactors = FALSE)
  }))
  if (!is.null(unav))
    write.csv(unav, out_file(opt$outdir, "populations_unavailable.csv"), row.names = FALSE)

  # POSITIVITY WITHIN EACH POPULATION, derived once and shared by the MFI and
  # functional-marker tables. See within_population_cut().
  .defm <- lapply(spec, function(dd) expand_pair_markers(unique(c(setdiff(names(dd), c("any_of", "parent")),
                                              any_of_markers(dd[["any_of"]]))), spec))
  .wcut <- list()
  within_cut <- function(s, nm, k) {
    key <- paste(s, nm, k, sep = "\r")
    if (!is.null(.wcut[[key]])) return(.wcut[[key]])
    P <- pops[[s]]; sel <- P$scored$masks[[nm]]
    trs <- transforms[[fpr$assignment[[s]]]]
    # zero signal on this marker's scale; scatter used as a gate is log10 and
    # strictly positive, so it has no floor (as the CD45+ cuts)
    is_mk <- k %in% names(reads[[s]]$marker_cols %||% list())
    out <- within_population_cut(
      P$tmat[sel, k], P$thresholds[[k]], defining = k %in% (.defm[[nm]] %||% character(0)),
      cd45_detail = P$details[[k]],
      resolve = function(x) resolve_threshold(
        k, x, adaptive = isTRUE(opt$adaptive_gates), tail = cfg_tail(cfg_thr[[k]]),
        floor = if (is_mk && !is.null(trs)) trs$fn(0, k) else -Inf))
    .wcut[[key]] <<- out
    out
  }
  mfi <- do.call(rbind, lapply(names(pops), function(s) {
    P <- pops[[s]]; m <- P$scored$masks
    if (!length(m)) return(NULL)
    # MARKERS ONLY. Scatter channels a specification uses as gates (SSC-A) sit
    # in tmat on log10 for gating; they are not stained markers, have no
    # intensity in that sense, and are not a marker state to test.
    tm <- P$tmat[, intersect(colnames(P$tmat), names(reads[[s]]$marker_cols)), drop = FALSE]
    if (!ncol(tm)) return(NULL)
    do.call(rbind, lapply(names(m), function(nm) {
      sel <- m[[nm]]
      if (sum(sel) < 10L) return(NULL)
      wc <- lapply(colnames(tm), function(mk) within_cut(s, nm, mk))
      # is_control / qc_status added here so qc_pass_rows() can do its job on this
      # table too. Without them a control tube's marker medians -- real numbers
      # describing an UNSTAINED sample -- enter the differential-state tests and
      # the phenotype heatmap silently, because qc_pass_rows() passes a table
      # through unchanged when the columns it filters on are absent. The
      # functional_markers table already carried both; this brings the MFI table
      # in line with it. Strictly additive: two new columns, no row or value
      # changes.
      data.frame(sample_id = s, panel = fpr$assignment[[s]], population = nm,
                 n_cells = sum(sel), marker = colnames(tm),
                 median_asinh = apply(tm[sel, , drop = FALSE], 2, median),
                 pct_positive = vapply(seq_along(wc), function(i)
                   100 * mean(tm[sel, i] > wc[[i]]$threshold), numeric(1)),
                 pct_positive_cd45_cut = vapply(colnames(tm), function(mk)
                   100 * mean(tm[sel, mk] > P$thresholds[[mk]]), numeric(1)),
                 positive_cut = vapply(wc, `[[`, numeric(1), "threshold"),
                 cut_scope = vapply(wc, `[[`, character(1), "scope"),
                 cut_source = vapply(wc, `[[`, character(1), "source"),
                 cut_needs_review = vapply(wc, `[[`, logical(1), "needs_review"),
                 is_control = isTRUE(verdicts[[s]]$is_control),
                 qc_status = verdicts[[s]]$qc_status %||% "pass",
                 row.names = NULL, stringsAsFactors = FALSE)
    }))
  }))
  # THE SAME MEDIAN IN INSTRUMENT UNITS, beside the analysis-scale one. A median
  # commutes with a monotone transform, so inverting median_asinh through the
  # panel's own transform IS the median intensity on the linear scale -- the
  # number a reader compares with a published MFI -- with no second pass over
  # events the pipeline has already freed. Added after median_asinh; every
  # consumer selects columns by name.
  # Scatter channels used as gates sit in tmat on a log10 scale, not through
  # the fluorescence transform (see STEP 4), so they are inverted as such: a
  # logicle inverse has no parameters for SSC-A, and an arcsinh one would turn
  # log10 units into a meaningless intensity.
  .mfi_scatter <- unique(unlist(lapply(names(pops), function(s)
    setdiff(colnames(pops[[s]]$tmat), names(reads[[s]]$marker_cols)))))
  if (!is.null(mfi) && nrow(mfi)) {
    .mfi_lin <- rep(NA_real_, nrow(mfi))
    for (.pn in unique(mfi$panel)) {
      .i <- which(mfi$panel == .pn)
      .mfi_lin[.i] <- mfi_back_transform(mfi$median_asinh[.i], mfi$marker[.i],
                                         transforms[[.pn]], scatter = .mfi_scatter)
    }
    .at <- match("median_asinh", names(mfi))
    mfi <- data.frame(mfi[seq_len(.at)], mfi = signif(.mfi_lin, 6),
                      mfi[-seq_len(.at)], check.names = FALSE,
                      stringsAsFactors = FALSE)
  }
  write.csv(mfi, out_file(opt$outdir, "population_marker_mfi.csv"), row.names = FALSE)

  # ---- functional marker blocks, scoped as the gating strategy specifies -----
  # population_marker_mfi.csv reports EVERY marker in EVERY population, which is
  # useful but unscoped. This table applies the document's four scoping rules
  # (exhaustion outside monocytes, homing and activation in CD3+ subsets,
  # HLA-DR/BTN in the monocyte subsets) so each functional marker is reported
  # only where it is interpretable.
  fx <- do.call(rbind, lapply(names(pops), function(s) {
    P <- pops[[s]]; tm <- P$tmat; m <- P$scored$masks
    if (!length(m)) return(NULL)
    do.call(rbind, lapply(names(blocks), function(bn) {
      b <- blocks[[bn]]
      mk_use <- intersect(b$markers, colnames(tm))
      pop_use <- resolve_block_populations(b, spec, names(m))
      if (!length(mk_use) || !length(pop_use)) return(NULL)
      do.call(rbind, lapply(pop_use, function(nm) {
        sel <- m[[nm]]
        if (sum(sel) < 10L) return(NULL)
        wc <- lapply(mk_use, function(k) within_cut(s, nm, k))
        data.frame(sample_id = s, panel = fpr$assignment[[s]], block = bn,
                   population = nm, n_cells = sum(sel), marker = mk_use,
                   median_asinh = vapply(mk_use, function(k)
                     median(tm[sel, k]), numeric(1)),
                   pct_positive = vapply(seq_along(mk_use), function(i)
                     100 * mean(tm[sel, mk_use[i]] > wc[[i]]$threshold), numeric(1)),
                   pct_positive_cd45_cut = vapply(mk_use, function(k)
                     100 * mean(tm[sel, k] > P$thresholds[[k]]), numeric(1)),
                   positive_cut = vapply(wc, `[[`, numeric(1), "threshold"),
                   cut_scope = vapply(wc, `[[`, character(1), "scope"),
                   cut_source = vapply(wc, `[[`, character(1), "source"),
                   cut_needs_review = vapply(wc, `[[`, logical(1), "needs_review"),
                   is_control = isTRUE(verdicts[[s]]$is_control),
                   qc_status = verdicts[[s]]$qc_status %||% "pass",
                   row.names = NULL, stringsAsFactors = FALSE)
      }))
    }))
  }))
  if (!is.null(fx)) {
    write.csv(fx, out_file(opt$outdir, "functional_markers.csv"), row.names = FALSE)
    log_msg("wrote functional_markers.csv (", nrow(fx), " rows across ",
            length(unique(fx$block)), " blocks)")
    # Distinguish the two reasons a block marker has no rows. Reporting both as
    # "absent from all panels" blames the panel for a marker it contains, and
    # sends the reader to the acquisition template instead of to the gate spec.
    want_b   <- unique(unlist(lapply(blocks, `[[`, "markers")))
    in_panel <- unique(unlist(lapply(pops, function(P) colnames(P$tmat))))
    miss_b   <- setdiff(want_b, in_panel)
    empty_b  <- setdiff(intersect(want_b, in_panel), unique(fx$marker))
    if (length(miss_b))
      log_msg("NOTE functional markers absent from all panels: ",
              paste(sort(miss_b), collapse = ", "))
    if (length(empty_b))
      log_msg("NOTE functional markers present in the panel but with no reportable ",
              "population (fewer than 10 cells in every scoped population): ",
              paste(sort(empty_b), collapse = ", "))
  }

  # ---- derived abundance ratios (e.g. CD4:CD8), from the config's `ratios:` -
  rt <- compute_population_ratios(freq, ratios)
  if (!is.null(rt)) {
    write.csv(rt, out_file(opt$outdir, "population_ratios.csv"), row.names = FALSE)
    log_msg("wrote population_ratios.csv (", length(unique(rt$ratio)), " ratio(s), ",
            length(unique(rt$sample_id)), " sample(s))")
  }

  if (length(all_cells)) {
    cu <- data.table::rbindlist(all_cells, use.names = TRUE, fill = TRUE)
    # One thread, see export_single_cell().
    data.table::fwrite(cu, out_file(opt$outdir, "cells_umap.csv"), nThread = 1L)
    log_msg("wrote cells_umap.csv (", nrow(cu), " cells)")

    # ---- optional FlowJo hand-off ------------------------------------------
    # Strictly ADDITIVE: everything above has already been written, and the run
    # continues to the group comparison below either way.
    #
    # Sourced rather than duplicated, and called with `cu` already in memory, so
    # the exporter cannot drift from the schema that just produced it and the
    # 13 MB CSV is not written and re-read for no reason.
    #
    # tryCatch, not a bare call: a failure here (unwritable --flowjo-outdir, a
    # flowCore complaint about one odd sample) must not discard a 40-minute run
    # whose real outputs are already on disk. It degrades to a warning.
    if (isTRUE(opt$flowjo_export)) {
      fj_dir <- opt$flowjo_outdir %||% out_dir(opt$outdir, "flowjo")
      tryCatch({
        export_flowjo_fcs(cu, fj_dir,
                          concat = !isTRUE(opt$flowjo_no_concat),
                          groups = !isTRUE(opt$flowjo_no_groups),
                          log    = log_msg)
      }, error = function(e) {
        log_msg("WARNING FlowJo export failed: ", conditionMessage(e))
        log_msg("        every default output above is unaffected")
      })
    }
  }

  # ---- between-group abundance comparison -----------------------------------
  # Groups come from the patient table via the sample map, so the grouping is
  # declared in the study metadata rather than parsed out of filenames. Absent a
  # group column the same figure still renders with all samples pooled, which is
  # the frequency overview.
  #
  # Computed here (not inside `if (!is.null(freq))` below) because
  # --absolute-counts wants the same group_of/p_src/grouped and is independent
  # of this run's own gating having produced a freq table at all.
  group_of <- NULL
  gcol <- opt$group_column %||% "cohort"
  if (!is.null(patients) && gcol %in% names(patients) &&
      !is.null(smap) && "patient_id" %in% names(smap)) {
    group_of <- resolve_group_of(patients, smap, gcol)
  } else if (!is.null(smap) && gcol %in% names(smap) &&
             "sample_id" %in% names(smap)) {
    # FALL BACK TO THE SAMPLE MAP. The patient table is optional -- a design
    # with no clinical metadata still has study groups -- and a sample map that
    # names the group column is a complete specification of the grouping on its
    # own. Requiring the patient table meant a run with `cohort` sitting in the
    # sample map reported it "not found in the patient table" and silently
    # skipped the grouped comparison, the compositional tests and the paired
    # test, which is most of the point of the run.
    #
    # sample_groups() follows the same order for the batch correction above.
    g <- as.character(smap[[gcol]])
    keep <- !is.na(g) & nzchar(g) & !is.na(smap$sample_id)
    if (any(keep)) {
      group_of <- setNames(g[keep], smap$sample_id[keep])
      log_msg("  group column '", gcol, "' taken from the sample map (",
              length(unique(group_of)), " group(s))")
    }
  }
  if (is.null(group_of) && !is.null(opt$group_column)) {
    log_msg("NOTE --group-column '", gcol, "' found in neither the patient ",
            "table nor the sample map; grouped comparison skipped. Available ",
            "in the sample map: ",
            paste(setdiff(names(smap), c("file", "sample_id")), collapse = ", "),
            if (!is.null(patients))
              paste0("; in the patient table: ",
                     paste(setdiff(names(patients), "patient_id"), collapse = ", ")))
  }
  # Defined here rather than at STEP 7c, where it used to be, because the design
  # feasibility table and the parametric tests below are the first things to use
  # it and a function is not visible before the line that creates it.
  #
  # Everything it wraps is an addition to a run that has already produced its
  # baseline output, so a failure inside one is logged and stepped over. An
  # addition that can delete the thing it was added to is not an addition.
  .ext_ok <- function(label, expr) {
    tryCatch(expr, error = function(e)
      log_msg("  WARNING ", label, " failed: ", conditionMessage(e),
              ", every other output is unaffected"))
  }

  # ---- --export-gates: each sample's declared populations ---------------------
  # One Gating-ML document per sample, since every sample has its own cuts. See
  # R/export-declared.R.
  if (isTRUE(opt$export_gates) && length(pops)) {
    .dg <- out_dir(opt$outdir, "declared_gates", format = "xml")
    dir.create(.dg, showWarnings = FALSE, recursive = TRUE)
    .n_dg <- 0L
    for (s in names(pops)) .ext_ok(paste0("declared gate export (", s, ")"), {
      .rs <- reads[[s]]; .pn <- fpr$assignment[[s]]
      .tr <- transforms[[.pn]] %||% make_transform("arcsinh", cofactor = gates[[s]]$cofactor)
      .sm <- stats::setNames(read_pnn(.rs)[unlist(.rs$scatter_cols)], names(.rs$scatter_cols))
      .ok <- write_declared_gating_ml(s, gates[[s]], pops[[s]], spec,
        out_file(.dg, paste0(gsub("[^A-Za-z0-9_.-]", "_", s), ".gatingml.xml")),
        transform = .tr, scatter_map = .sm,
        technical_map = if (length(.rs$technical))
          stats::setNames(read_pnn(.rs)[unname(.rs$technical)], names(.rs$technical)),
        channel_map = gating_ml_markers(list(.rs)),
        compensation_ref = gating_ml_compensation(list(.rs)),
        spillover = gating_ml_spillover(list(.rs), .ext_spill))
      if (!is.null(.ok)) .n_dg <- .n_dg + 1L
    })
    log_msg("wrote declared_gates/ (", .n_dg, " of ", length(pops), " sample(s), ",
            "Gating-ML 2.0: ", if (is_mass_run(opt)) "cell" else "scatter",
            ", singlet, live and CD45 gates, then each declared ",
            "population with that sample's cuts)")
  }

  # ---- --export-filtered-fcs: the events left after each step ----------------
  .fst <- parse_filter_steps(opt[["export_filtered_fcs", exact = TRUE]])
  if (!is.null(.fst) && length(pops)) .ext_ok("filtered FCS export", {
    .fdir <- file.path(opt$outdir, "filtered_fcs")
    .mb <- filtered_fcs_size(reads, gates, pops, .fst, !is.null(.removal))
    log_msg("--export-filtered-fcs ", opt[["export_filtered_fcs", exact = TRUE]],
            ": writing about ", format(round(.mb), big.mark = ","),
            " MB to filtered_fcs/ (none: write no files)")
    if (any(vapply(reads[names(pops)], function(r) isTRUE(r$subsampled), logical(1))))
      log_msg("  NOTE --max-events-per-file was given: the files hold the events this ",
              "run read, not every event of the originals")
    .fix <- export_filtered_fcs(
      reads, gates, pops,
      paths = vapply(reads[names(pops)], function(r) as.character(r$path %||% NA_character_), ""),
      outdir = .fdir, steps = .fst, values = opt$filtered_values %||% "stored",
      external = .ext_spill, acquisition = !is.null(.removal),
      cap = isTRUE(opt$keep_margin_events))
    log_msg("wrote filtered_fcs/ (", sum(!is.na(.fix$file)), " file(s) of ",
            length(unique(.fix$sample_id)), " sample(s), ", opt$filtered_values %||% "stored",
            " values; filtered_fcs_index.csv, event_filter.csv.gz)")
    if (any(grepl("^no events", .fix$note)))
      log_msg("  NOTE ", sum(grepl("^no events", .fix$note)), " step(s) left no events and ",
              "were not written; see the note column of the index")
  })

  # ---- --export-catalyst, -spectre, -cycondor: gated cells for other tools ---
  if ((isTRUE(opt$export_catalyst) || isTRUE(opt$export_spectre) ||
       isTRUE(opt$export_cycondor)) && length(pops))
    .ext_ok("single-cell export", {
      .ids <- setdiff(names(pops), declared_controls(smap))
      .sm_col <- function(k) if (!is.null(smap) && !is.null(k) &&
                                 all(c("sample_id", k) %in% names(smap)))
        as.character(smap[[k]])[match(.ids, as.character(smap$sample_id))]
      .or <- function(v, alt) { v <- v %||% alt; ifelse(is.na(v) | !nzchar(v), alt, v) }
      .smp <- data.frame(
        sample_id = .ids,
        condition = .or(if (!is.null(group_of)) unname(group_of[.ids]),
                        if (is.null(group_of)) "all" else "not given"),
        patient_id = .or(.sm_col("patient_id") %||% .sm_col(opt$paired_column), .ids),
        stringsAsFactors = FALSE)
      # The reference first: model-based tests take the first level as baseline.
      .smp$condition <- factor(.smp$condition,
        levels = unique(c(intersect(opt$reference_group, .smp$condition), sort(.smp$condition))))
      .smp$batch <- .sm_col(opt[["batch_column", exact = TRUE]])
      .smp$timepoint <- .sm_col("timepoint")
      .xc <- export_single_cell(
        reads, gates, pops, transforms, fpr$assignment, opt$outdir,
        catalyst = isTRUE(opt$export_catalyst), spectre = isTRUE(opt$export_spectre),
        cycondor = isTRUE(opt$export_cycondor),
        spec = spec, blocks = blocks, samples = .smp,
        umap = lapply(all_cells, function(d)
          d[, intersect(c("sample_id", "file_event", "umap_1", "umap_2"), names(d))]),
        external = .ext_spill, cap = isTRUE(opt$keep_margin_events))
      for (.i in seq_len(NROW(.xc)))
        log_msg("wrote ", .xc$output[.i], "/", basename(.xc$folder[.i]), "/ (",
                .xc$samples[.i], " sample(s), ", format(.xc$cells[.i], big.mark = ","),
                " CD45+ cells, ", .xc$markers[.i], " markers, ",
                switch(.xc$output[.i], catalyst = "compensated linear values",
                       spectre = "linear and transformed values", "transformed values"),
                if (isTRUE(.xc$sce[.i])) "; cyraven_sce.rds", ")")
      if (any(.xc$output == "catalyst" & !.xc$sce))
        log_msg("  NOTE cyraven_sce.rds not written: the Bioconductor package ",
                "SingleCellExperiment is not installed. The FCS files, panel.csv and ",
                "md.csv are complete without it")
      if (!is.null(opt$calibration_beads) && any(.xc$output != "cycondor"))
        log_msg("  NOTE the linear values are the instrument's, not bead-calibrated")
    })

  p_src <- if (identical(opt$p_adjust_display, "BH")) "BH" else "raw"
  grouped <- !is.null(group_of) && length(unique(group_of)) > 1L

  # WHY GROUPING AND TESTING ARE SEPARATE DECISIONS. `grouped` says a group
  # column resolved, and it goes on driving how figures are coloured and split.
  # `group_tests` says the between-group null hypothesis should actually be
  # tested. A cohort can legitimately want the first without the second: with one
  # donor in a group there is no comparison to make, yet the per-group figures
  # are still the point of the run. --no-group-tests separates the two.
  #
  # Diagnostics are deliberately NOT covered by it. Confounding, threshold drift
  # and batch mixing keep their own --no-* flags, because on a design too small
  # to test they become more informative, not less.
  min_group_n <- suppressWarnings(as.integer(opt$min_group_n %||% 3L))
  if (is.na(min_group_n) || min_group_n < 2L) min_group_n <- 3L
  group_tests <- grouped && !isTRUE(opt$no_group_tests)
  if (grouped) {
    .donor_of <- donors_of(smap)
    .ext_ok("design feasibility", {
      write_design_feasibility(group_of, gcol, min_group_n, opt$reference_group,
                               opt$outdir, donor_of = .donor_of,
                               tested = group_tests)
    })
  }
  # Between-group tests take one value per donor and group; see donor_level().
  .per_donor <- function(d, ...) if (grouped) donor_level(d, group_of, .donor_of, ...) else d
  if (group_tests && !is.null(.donor_of)) {
    .gs <- names(group_of)[!is.na(group_of) & names(group_of) %in% names(pops)]
    .dn <- .donor_of[.gs]; .dn <- .dn[!is.na(.dn) & nzchar(.dn)]
    .rep <- sum(duplicated(paste(.dn, group_of[names(.dn)], unlist(fpr$assignment[names(.dn)]),
                                 sep = "\r")))
    if (.rep > 0)
      log_msg("NOTE ", .rep, " sample(s) are repeats of a donor within one '", gcol, "' group. ",
              "The between-group tests use one value per donor and group (the median of its ",
              "samples); n_samples_reference and n_samples_comparison give the samples behind them")
  }
  if (grouped && !group_tests)
    log_msg("--no-group-tests: figures stay grouped by '", gcol,
            "', and no between-group test is run. Diagnostics are unaffected.")

  if (!is.null(freq)) {
    # One pass per marker panel when more than one is present -- the same
    # split fig_umap_overview()/fig_umap_markers() already use for the
    # embedding (sfx). Pooling populations scored under DIFFERENT marker sets
    # and thresholds into one bar chart, with no indication in the figure of
    # which panel a given point came from, is misleading in exactly the way
    # this pipeline's per-sample gating is careful to avoid everywhere else.
    # With a single panel -- the common case -- this is one iteration and every
    # filename below is unchanged from before.
    multi_panel <- length(fpr$panels) > 1L
    panel_names <- if (multi_panel) vapply(fpr$panels, `[[`, "", "name") else NA_character_
    for (pn in panel_names) {
      sfx    <- if (multi_panel) paste0("_", pn) else ""
      plabel <- if (multi_panel) pn else ""
      # sample_id -> timepoint, for the by-timepoint twin of each figure below.
      # NULL when the sheet has no timepoint or only one level, and every
      # caller is guarded on that, so a cross-sectional study writes exactly
      # the files it wrote before.
      .tp_of <- if (!is.null(smap) && "timepoint" %in% names(smap)) {
        .tv <- as.character(smap$timepoint)
        .ok <- !is.na(.tv) & nzchar(.tv) & !is.na(smap$sample_id)
        if (sum(.ok) && length(unique(.tv[.ok])) > 1L)
          stats::setNames(.tv[.ok], smap$sample_id[.ok]) else NULL
      } else NULL
      freq_p <- if (multi_panel) freq[freq$panel == pn, , drop = FALSE] else freq
      fx_p   <- if (multi_panel && !is.null(fx)) fx[fx$panel == pn, , drop = FALSE] else fx
      rt_p   <- if (multi_panel && !is.null(rt))
        rt[!is.na(rt$panel) & rt$panel == pn, , drop = FALSE] else rt

      gstats <- NULL
      if (group_tests) {
        gstats <- stats_group_comparison(.per_donor(freq_p), group_of,
                                         reference = opt$reference_group,
                                         min_n = min_group_n)
        if (!is.null(gstats)) {
          # Two columns appended after every existing one: the typical gate
          # uncertainty behind this population, and how many multiples of it the
          # observed difference is. A ratio below 1 says the groups differ by less
          # than the distance the cut itself moves, which no p-value discloses.
          #
          # Guarded on `unc` rather than left to the function's own NULL handling,
          # so --no-uncertainty writes the table it always wrote. Two columns of
          # NA are not information, and a file whose shape depends on a flag that
          # produced nothing is a worse contract than one that does not change.
          if (!is.null(unc))
            gstats <- tryCatch(annotate_gate_uncertainty(gstats, unc$frequencies,
                                                         freq = freq_p),
                               error = function(e) gstats)
          gstats <- annotate_cut_support(gstats, freq_p, group_of)
          write.csv(gstats, out_file(opt$outdir,
                                      paste0("group_comparison_stats", sfx, ".csv")),
                    row.names = FALSE)
          if (!is.null(unc)) {
            .nres <- sum(is.finite(gstats$difference_over_gate_u) &
                           gstats$difference_over_gate_u < 1 &
                           gstats$significant_raw, na.rm = TRUE)
            if (.nres > 0)
              log_msg("  NOTE ", .nres, " nominally significant result(s) differ ",
                      "by LESS than the gate placement uncertainty behind them. ",
                      "See difference_over_gate_u and threshold_uncertainty.csv.")
          }
          nsig <- sum(gstats$significant_raw, na.rm = TRUE)
          nbh  <- sum(gstats$significant_BH,  na.rm = TRUE)
          log_msg("wrote group_comparison_stats", sfx, ".csv (", nrow(gstats),
                  " tests; ", nsig, " with raw p<0.05, ", nbh,
                  " surviving BH correction)")
          if (nsig > 0 && nbh == 0)
            log_msg("NOTE no comparison survives multiple-testing correction, treat ",
                    "the raw-p hits as hypotheses to confirm, not findings.")

          # THE SAME COMPARISON ON CELL NUMBERS. Its own file, never merged into
          # the one above: a population that moves on cells_absolute but not on
          # pct_of_cd45_pos is a compartment that changed size, which a share
          # cannot represent because shares are constrained to sum to 100. The
          # converse is a redistribution at constant size. Merging the two
          # would erase the only distinction the external total buys.
          if ("cells_absolute" %in% names(freq_p) &&
              any(is.finite(freq_p$cells_absolute))) {
            astats <- tryCatch(
              stats_group_comparison(.per_donor(freq_p), group_of,
                                     reference = opt$reference_group,
                                     min_n = min_group_n,
                                     value_col = "cells_absolute"),
              error = function(e) {
                log_msg("  WARNING group tests on cells_absolute failed: ",
                        conditionMessage(e), ", every other output is unaffected")
                NULL
              })
            if (!is.null(astats) && nrow(astats)) {
              astats <- annotate_cut_support(astats, freq_p, group_of)
              astats$count_basis <- "dual-platform: share x external total"
              write.csv(astats, out_file(opt$outdir,
                        paste0("group_comparison_stats_absolute", sfx, ".csv")),
                        row.names = FALSE)
              log_msg("wrote group_comparison_stats_absolute", sfx, ".csv (",
                      nrow(astats), " tests; ",
                      sum(astats$significant_BH, na.rm = TRUE),
                      " surviving BH). These are dual-platform numbers and ",
                      "carry the external instrument's error as well as this run's.")
            }
          }
        }

        # The parametric equivalents, in their own files. Written beside the
        # rank tests rather than in place of them, so the primary result does
        # not change and the t-test or ANOVA a journal asks for exists with its
        # assumption checks attached.
        if (!isTRUE(opt$no_parametric)) {
          .ext_ok("parametric tests", {
            pt <- parametric_group_tests(.per_donor(freq_p), group_of,
                                         reference = opt$reference_group,
                                         min_n = min_group_n)
            if (!is.null(pt)) {
              write.csv(pt, out_file(opt$outdir,
                                      paste0("parametric_tests", sfx, ".csv")),
                        row.names = FALSE)
              nok <- sum(pt$assumptions_met, na.rm = TRUE)
              log_msg("wrote parametric_tests", sfx, ".csv (", nrow(pt),
                      " test(s); ", nok, " of ", nrow(pt),
                      " met both normality and equal-variance assumptions)")
              if (nok < nrow(pt))
                log_msg("  where assumptions_met is FALSE the rank test in ",
                        "group_comparison_stats", sfx, ".csv is the defensible one")
            }
            ph <- posthoc_group_tests(.per_donor(freq_p), group_of, min_n = min_group_n)
            if (!is.null(ph)) {
              write.csv(ph, out_file(opt$outdir,
                                      paste0("posthoc_tests", sfx, ".csv")),
                        row.names = FALSE)
              log_msg("wrote posthoc_tests", sfx, ".csv (", nrow(ph),
                      " pairwise comparison(s) across ",
                      length(unique(ph$test)), " method(s); read the one the ",
                      "assumption columns of parametric_tests", sfx,
                      ".csv point to)")
            }
          })
        }
        fig_group_comparison(
          freq_p, out_file(opt$outdir, paste0("group_comparison", sfx, ".png")),
          group_of = group_of, stats = gstats, reference = opt$reference_group,
          p_source = p_src, panel_label = plabel)

        # The same tests as one figure: effect against evidence, every population
        # at once. group_comparison.png is for reading one population, this is for
        # finding which one to read.
        if (!is.null(gstats))
          .ext_ok("group volcano", {
            fig_group_volcano(
              gstats, out_file(opt$outdir,
                                paste0("group_differences", sfx, ".png")),
              title_noun = if (nzchar(plabel))
                paste0("Population abundance, ", plabel) else "Population abundance")
          })
      }
      # Always rendered, pooled and in per-cent -- the cohort-composition view.
      fig_population_frequencies(
        freq_p, out_file(opt$outdir, paste0("population_frequencies", sfx, ".png")),
        panel_label = plabel)

      # EVERY CELL TYPE, PER TIMEPOINT. population_ratios_by_timepoint.png draws
      # only the ratios the config declares, which on most cohorts is CD4 to
      # CD8, so a reader looking for the gamma delta or NK compartments by visit
      # found nothing. This is each population as a ratio of CD45+ leukocytes,
      # one panel per cell type, the visits on the x axis.
      #
      # No stats, and outside `if (group_tests)` for the reason the functional
      # markers by timepoint are: the visits are the same patients, so a
      # between-group test would assert an independence the design does not
      # have, and the descriptive figure should not vanish under
      # --no-group-tests. The paired view is timepoint_trajectories_*.png.
      if (!is.null(.tp_of))
        .ext_ok("population ratios by cell type by timepoint", {
          .tp_lev <- levels(natural_cluster_factor(unique(.tp_of)))
          fig_group_comparison(
            freq_p, out_file(opt$outdir, paste0(
              "population_ratios_by_cell_type", sfx, "_by_timepoint.png")),
            group_of = .tp_of, stats = NULL, reference = .tp_lev[1],
            p_source = p_src, panel_label = plabel,
            value_col = "pct_of_cd45_pos",
            value_label = "% of CD45+ (cell type / CD45+ x 100)",
            # Two short lines, not one long one: the long form ran off the
            # right edge of the figure.
            value_caveat = paste0(
              "Same patients at each timepoint, so no test is shown; ",
              "lines per patient are in timepoint_trajectories_*.png.\n",
              "Cell numbers are in absolute_vs_share_by_timepoint.png."),
            title_noun = "Percent of CD45+ cells",
            group_noun = "timepoint")
        })

      # ---- functional-marker positivity, same grouping/stats as abundance ---
      if (!is.null(fx_p) && nrow(fx_p)) {
        fxstats <- NULL
        if (group_tests) {
          fxstats <- stats_group_comparison(
            .per_donor(fx_panel_key(fx_p)), group_of, reference = opt$reference_group,
            value_col = "pct_positive", min_n = min_group_n)
          if (!is.null(fxstats)) {
            write.csv(fxstats, out_file(opt$outdir,
                                         paste0("functional_markers_stats", sfx, ".csv")),
                      row.names = FALSE)
            log_msg("wrote functional_markers_stats", sfx, ".csv (",
                    nrow(fxstats), " tests)")
          }
        }
        fig_functional_markers(
          fx_p, out_file(opt$outdir, paste0("functional_markers", sfx, ".png")),
          group_of = if (grouped) group_of else NULL, stats = fxstats,
          reference = opt$reference_group, p_source = p_src, panel_label = plabel)
        # The same panels with the timepoint on the x axis instead of the study
        # group. No stats passed: the visits are the same patients, so the
        # between-group test these figures normally annotate does not apply to
        # them, and drawing its brackets here would assert independence the
        # design does not have.
        if (!is.null(.tp_of))
          .ext_ok("functional markers by timepoint", fig_functional_markers(
            fx_p, out_file(opt$outdir,
                            paste0("functional_markers", sfx, "_by_timepoint.png")),
            group_of = .tp_of, stats = NULL, reference = NULL,
            p_source = p_src, panel_label = plabel, group_noun = "timepoint"))
      }

      # ---- derived-ratio comparison, same grouping/stats as abundance ------
      if (!is.null(rt_p) && nrow(rt_p)) {
        rtstats <- NULL
        if (group_tests) {
          rtstats <- stats_group_comparison(.per_donor(rt_p), group_of,
                                            reference = opt$reference_group,
                                            value_col = "value",
                                            min_n = min_group_n)
          if (!is.null(rtstats)) {
            write.csv(rtstats, out_file(opt$outdir,
                                         paste0("population_ratios_stats", sfx, ".csv")),
                      row.names = FALSE)
            log_msg("wrote population_ratios_stats", sfx, ".csv (",
                    nrow(rtstats), " tests)")
          }
        }
        fig_population_ratios(
          rt_p, out_file(opt$outdir, paste0("population_ratios", sfx, ".png")),
          group_of = if (grouped) group_of else NULL, stats = rtstats,
          reference = opt$reference_group, p_source = p_src, panel_label = plabel)
        if (!is.null(.tp_of))
          .ext_ok("population ratios by timepoint", fig_population_ratios(
            rt_p, out_file(opt$outdir,
                            paste0("population_ratios", sfx, "_by_timepoint.png")),
            group_of = .tp_of, stats = NULL, reference = NULL,
            p_source = p_src, panel_label = plabel, group_noun = "timepoint"))
      }
    }
  }

  # ---- timepoint figures ----------------------------------------------------
  # Written whenever the sheet carries a timepoint and more than one level of
  # it. These are the PAIRED views: the samples at d0, d3 and d7 are the same
  # patients, so the between-group figures elsewhere in this run -- which treat
  # their groups as independent -- cannot represent them. See
  # R/figures-timepoint.R for why a per-subject trajectory rather than a
  # boxplot per visit.
  if (!is.null(smap) && "timepoint" %in% names(smap) && !is.null(freq) &&
      length(unique(stats::na.omit(smap$timepoint))) > 1L) {
    log_step("STEP 7d - timepoint figures")
    without_spending_draws({
      # Share first, then the absolute measures where a yield was supplied.
      # cells_per_ml is the one to read across timepoints: the draws differ in
      # size, so a raw yield confounds the biology with the phlebotomy.
      for (.vc in intersect(c("pct_of_cd45_pos", "cells_absolute", "cells_per_ml"),
                            names(freq))) {
        .ext_ok(paste0("timepoint trajectories (", .vc, ")"),
          fig_timepoint_trajectories(freq, smap,
            out_file(opt$outdir, paste0("timepoint_trajectories_", .vc, ".png")),
            value_col = .vc))
      }
      .ext_ok("subset balance by timepoint",
        fig_subset_balance(freq, smap,
          out_file(opt$outdir, "timepoint_subset_balance.png")))
      # absolute_vs_share with the timepoint on the x axis. The figure takes
      # whatever grouping it is handed, so this is the same panels read by day
      # rather than by infection focus.
      if ("cells_absolute" %in% names(freq) &&
          any(is.finite(freq$cells_absolute))) {
        .tpmap <- stats::setNames(as.character(smap$timepoint), smap$sample_id)
        .tpmap <- .tpmap[!is.na(.tpmap) & nzchar(.tpmap)]
        .ext_ok("absolute vs share by timepoint", fig_absolute_vs_share(
          freq, out_file(opt$outdir, "absolute_vs_share_by_timepoint.png"),
          group_of = .tpmap, panel_label = "by timepoint"))
      }
      if (exists("mfi", inherits = FALSE) && !is.null(mfi))
        .ext_ok("marker intensity by timepoint",
          fig_marker_by_timepoint(mfi, smap,
            out_file(opt$outdir, "timepoint_marker_intensity.png"),
            scale_label = .scale_lab))
    })
    log_msg("wrote timepoint figures: trajectories per population, subset ",
            "balance, marker intensity. These are the PAIRED views -- the same ",
            "patients at each visit -- and carry no p-value by design.")
  }

  # ---- external total cell count figures ------------------------------------
  # Drawn here, OUTSIDE `if (group_tests)`, and following the rule --absolute-
  # counts already sets below: the QC figure is unconditional, because it is
  # about whether the externally measured input is sane, and that question does
  # not depend on wanting a between-group test. Placed inside the test block
  # first, these vanished entirely under --no-group-tests -- the flag a user
  # sets precisely when the design cannot carry a test, which is when checking
  # the inputs matters most.
  #
  # The share-vs-absolute figure is descriptive, in the same class as
  # umap_density_by_group.png, which --no-group-tests also keeps. The absolute
  # TEST stays suppressed by that flag, as it should.
  #
  # without_spending_draws(): a figure that spends RNG draws shifts every later
  # embedding. See its definition in R/figures-total-counts.R.
  if (!is.null(.total_counts) && nrow(.total_counts) && !is.null(freq)) {
    without_spending_draws({
      .pans <- if (!is.null(freq$panel)) unique(freq$panel) else NA_character_
      for (.pn in .pans) {
        .fp <- if (is.na(.pn)) freq else freq[freq$panel == .pn, , drop = FALSE]
        .sfx <- if (length(.pans) > 1L && !is.na(.pn)) paste0("_", .pn) else ""
        .tcp <- .total_counts[.total_counts$sample_id %in% .fp$sample_id, ,
                              drop = FALSE]
        # The panel name reaches the image, not just the filename: on a
        # multi-panel run these are otherwise the same picture twice.
        .plab <- if (length(.pans) > 1L && !is.na(.pn)) .pn else ""
        if (nrow(.tcp))
          .ext_ok("total counts QC figure", fig_total_counts_qc(
            .tcp, out_file(opt$outdir, paste0("total_counts_qc", .sfx, ".png")),
            group_of = group_of, all_samples = unique(.fp$sample_id),
            panel_label = .plab))
        if ("cells_absolute" %in% names(.fp) && any(is.finite(.fp$cells_absolute)))
          .ext_ok("absolute vs share figure", fig_absolute_vs_share(
            .fp, out_file(opt$outdir, paste0("absolute_vs_share", .sfx, ".png")),
            group_of = group_of, panel_label = .plab))
      }
    })
  }

  # ---- external absolute cell counts ----------------------------------------
  # Either from --absolute-counts, or from the sheet's count.<population>
  # columns. Both arrive here as the same long table, so everything below is
  # blind to which supplied it.
  ac_path <- opt[["absolute_counts", exact = TRUE]]
  if (!is.null(ac_path) || !is.null(.sheet$counts)) {
    log_step("STEP 7b - absolute cell counts")
    ac <- if (!is.null(.sheet$counts)) .sheet$counts
          else load_absolute_counts(ac_path, smap, opt$outdir)
    if (!is.null(ac)) {
      run_samples <- names(verdicts)
      not_in_run <- setdiff(unique(ac$sample_id), run_samples)
      if (length(not_in_run)) {
        log_msg("  NOTE --absolute-counts: ", length(not_in_run), " matched sample(s) are",
                " not part of this run (different --dir/--files subset?), dropped: ",
                paste(not_in_run, collapse = ", "))
        ac <- ac[ac$sample_id %in% run_samples, , drop = FALSE]
      }
      missing_from_ac <- setdiff(run_samples, unique(ac$sample_id))
      if (length(missing_from_ac))
        log_msg("  NOTE --absolute-counts: ", length(missing_from_ac), " sample(s) in this",
                " run have no matching row in the counts file: ",
                paste(missing_from_ac, collapse = ", "))

      if (!nrow(ac)) {
        log_msg("NOTE --absolute-counts: no matched rows overlap this run's samples; skipped")
      } else {
        ac$is_control <- vapply(ac$sample_id,
                                function(s) isTRUE(verdicts[[s]]$is_control), logical(1))
        ac$qc_status  <- vapply(ac$sample_id,
                                function(s) verdicts[[s]]$qc_status %||% "pass", character(1))

        write.csv(ac[, c("sample_id", "population", "cells_per_ul", "is_control", "qc_status")],
                  out_file(opt$outdir, "absolute_counts.csv"), row.names = FALSE)
        log_msg("wrote absolute_counts.csv (", length(unique(ac$sample_id)), " sample(s), ",
                length(unique(ac$population)), " population(s))")

        # QC figure FIRST and unconditionally: this data was measured outside this
        # pipeline, so a mismatch or a unit error needs to be visible before the
        # (much more inviting) group-comparison figure gets read as a finding.
        fig_absolute_counts_qc(ac, out_file(opt$outdir, "absolute_counts_qc.png"),
                               group_of = group_of)

        acstats <- NULL
        if (group_tests) {
          acstats <- stats_group_comparison(.per_donor(ac), group_of, reference = opt$reference_group,
                                            value_col = "cells_per_ul",
                                            min_n = min_group_n)
          if (!is.null(acstats)) {
            write.csv(acstats, out_file(opt$outdir, "absolute_counts_stats.csv"),
                      row.names = FALSE)
            log_msg("wrote absolute_counts_stats.csv (", nrow(acstats), " tests)")
          }
        }
        fig_group_comparison(
          ac, out_file(opt$outdir, "absolute_counts.png"),
          group_of = if (grouped) group_of else NULL, stats = acstats,
          reference = opt$reference_group, p_source = p_src,
          value_col = "cells_per_ul", value_label = "cells / \u00b5L",
          value_caveat = paste(
            "Counts from --absolute-counts, not from this run.",
            "Check absolute_counts_qc.png first."),
          title_noun = "Absolute cell count (supplied)")
      }
    }
  }

  # ===========================================================================
  # STEP 7c -- EXTENDED ANALYSES
  # ===========================================================================
  # Placed after every baseline table and figure is on disk, and each item
  # wrapped in tryCatch, so nothing here can cost a completed run its results.
  # That is the same contract the FlowJo export above operates under, and for the
  # same reason: these are additions, and an addition that can delete the thing
  # it was added to is not an addition.
  log_step("STEP 7c - extension analyses")
  # .ext_ok is defined earlier in this function, before its first use in the
  # group-comparison section.

  .cells_all <- if (length(all_cells))
    as.data.frame(data.table::rbindlist(all_cells, use.names = TRUE, fill = TRUE))
  else NULL

  # ---- gate uncertainty figures ---------------------------------------------
  # Drawn here rather than at STEP 4b because the first of them wants the study
  # groups, which are not resolved until the comparison above.
  if (!is.null(unc)) {
    .ext_ok("gate uncertainty figures", {
      fig_frequency_uncertainty(unc$frequencies,
                                out_file(opt$outdir, "frequency_uncertainty.png"),
                                group_of = if (grouped) group_of else NULL)
      fig_uncertainty_budget(unc$budget,
                             out_file(opt$outdir, "uncertainty_budget.png"))
      fig_detection_limits(unc$frequencies,
                           out_file(opt$outdir, "detection_limits.png"))
    })
  }
  # Drawn here rather than at STEP 1b, where it is computed, so that adding this
  # diagnostic leaves every pre-existing figure byte-identical. See the note at
  # STEP 1b.
  if (!is.null(.aqc) && !is.null(.aqc$bins)) {
    .ext_ok("acquisition QC figure", {
      fig_acquisition_qc(.aqc$bins, out_file(opt$outdir, "acquisition_qc.png"),
                         summary = .aqc$summary)
    })
  }

  # ---- differential state: population x marker, tested on SAMPLES -----------
  if (!isTRUE(opt$no_differential_state) && !is.null(mfi) && TRUE) {
    .ext_ok("differential state", {
      ms <- if (group_tests)
        stats_marker_state(.per_donor(mfi, min_cells = 20L), group_of, reference = opt$reference_group,
                           min_n = min_group_n, spec = spec) else NULL
      if (group_tests && identical(tolower(opt$state_test %||% "rank"), "limma")) {
        .blk <- if (!is.null(opt$paired_column) && !is.null(smap) &&
                    all(c("sample_id", opt$paired_column) %in% names(smap)))
          setNames(as.character(smap[[opt$paired_column]]), as.character(smap$sample_id)) else NULL
        .ml <- stats_marker_state_limma(.per_donor(mfi, min_cells = 20L), group_of, reference = opt$reference_group,
                                        spec = spec, block = .blk)
        if (!is.null(.ml)) {
          write.csv(.ml, out_file(opt$outdir, "marker_state_stats_limma.csv"), row.names = FALSE)
          log_msg("wrote marker_state_stats_limma.csv (", nrow(.ml), " moderated test(s); ",
                  sum(.ml$significant_BH), " with BH p < 0.05; the rank test stays primary)")
        }
      }
      if (!is.null(ms)) {
        write.csv(ms, out_file(opt$outdir, "marker_state_stats.csv"), row.names = FALSE)
        log_msg("wrote marker_state_stats.csv (", nrow(ms), " tests; ",
                sum(ms$significant_raw, na.rm = TRUE), " with raw p<0.05, ",
                sum(ms$significant_BH, na.rm = TRUE), " surviving BH)")
        log_msg("  NOTE these are SAMPLE-level tests (n = donors). ",
                "subcluster_marker_shifts.csv ranks the same kind of shift over ",
                "POOLED CELLS and carries no p-value, the two answer different ",
                "questions and should not be read as one.")
      }
      fig_marker_state(mfi, out_file(opt$outdir, "marker_state.png"),
                       group_of = if (grouped) group_of else NULL, stats = ms,
                       reference = opt$reference_group, p_source = p_src,
                       scale_label = .scale_lab)
    })
  }

  # ---- phenotype and composition heatmaps ----------------------------------
  if (!isTRUE(opt$no_heatmaps) && TRUE) {
    .ext_ok("phenotype heatmap", {
      if (!is.null(mfi))
        fig_population_marker_heatmap(
          mfi, out_file(opt$outdir, "population_marker_heatmap.png"),
          annotate_expected = expected_positive_markers(spec),
          scale_label = .scale_lab)
    })
    .ext_ok("cohort composition heatmap", {
      if (!is.null(.cells_all) && grouped)
        fig_cohort_confusion(.cells_all,
                             out_file(opt$outdir, "cohort_composition_heatmap.png"),
                             group_col = gcol)
    })
  }

  # ---- marker intensity (MFI) summary --------------------------------------
  # Written on every run, grouped or not, and not under --no-heatmaps: the
  # table is the deliverable and the figures only make it readable. One heatmap
  # with the value in every tile and one dot plot per panel; a faceted heatmap
  # per study group where there are groups. See R/figures-mfi.R.
  .ext_ok("MFI summary", {
    if (!is.null(mfi) && nrow(mfi)) {
      .ms <- summarise_mfi(mfi, transforms = transforms,
                           group_of = if (grouped) group_of else NULL,
                           scatter = .mfi_scatter)
      if (!is.null(.ms) && nrow(.ms)) {
        write.csv(.ms, out_file(opt$outdir, "population_mfi_summary.csv"),
                  row.names = FALSE)
        log_msg("wrote population_mfi_summary.csv (", nrow(.ms), " rows: ",
                length(unique(.ms$population)), " population(s) x ",
                length(unique(.ms$marker)), " marker(s)",
                if (grouped) ", overall and per group" else "", ")")
        .fq <- if (!is.null(freq)) qc_pass_rows(freq) else NULL
        for (.pn in unique(.ms$panel)) {
          .sfx <- if (length(unique(.ms$panel)) > 1L) paste0("_", .pn) else ""
          .plab <- if (nzchar(.sfx)) paste0(", ", .pn) else ""
          .sub <- .ms[.ms$panel == .pn, , drop = FALSE]
          .share <- if (!is.null(.fq) && nrow(.fq)) {
            .f <- if ("panel" %in% names(.fq))
              .fq[is.na(.fq$panel) | .fq$panel == .pn, , drop = FALSE] else .fq
            tapply(.f$pct_of_cd45_pos, .f$population, stats::median, na.rm = TRUE)
          } else NULL
          .tr_lab <- transforms[[.pn]]$method %||% "transformed"
          fig_mfi_heatmap(.sub,
            out_file(opt$outdir, paste0("population_mfi_heatmap", .sfx, ".png")),
            freq = .share, freq_label = "median % of CD45+",
            title = paste0("Median fluorescence intensity per population", .plab),
            subtitle = paste0("Number: median of the sample medians, in instrument ",
                            "units. Colour: ", .tr_lab, " value, scaled per ",
                            "marker (1st to 99th percentile)"))
          fig_mfi_dotplot(.sub,
            out_file(opt$outdir, paste0("population_mfi_dotplot", .sfx, ".png")),
            title = paste0("Percent positive and intensity per population", .plab),
            subtitle = paste0("Dot size: median percent of cells above the cut of ",
                            "their own sample. Colour: median intensity, ",
                            "scaled per marker"))
          if (grouped)
            fig_mfi_heatmap(.sub,
              out_file(opt$outdir, paste0("population_mfi_heatmap_by_group",
                                           .sfx, ".png")),
              by_group = TRUE,
              title = paste0("Median fluorescence intensity per ", gcol, .plab),
              subtitle = paste0("Same colour scale in every panel; darker means dimmer. ",
                            "Values in instrument units"))
        }
      }
    }
  })

  # ---- compositional (CLR) re-test of the abundance comparison -------------
  if (!isTRUE(opt$no_compositional) && group_tests && !is.null(freq) &&
      TRUE) {
    .ext_ok("compositional analysis", {
      # The CLR closure is per SAMPLE, and a sample belongs to exactly one panel,
      # so the geometric mean is never taken across panels even in a multi-panel
      # run. What IS pooled is the resulting stats table -- the same convention
      # population_frequencies.csv already follows. Said out loud, because the
      # baseline splits FIGURES by panel for good reason.
      if (length(fpr$panels) > 1L)
        log_msg("  NOTE multi-panel run: CLR is computed within each sample (so ",
                "never across panels), but the stats table below pools panels, ",
                "as population_frequencies.csv does.")
      # THE PARTS ARE THE EXCLUSIVE LABELS, NOT THE DECLARED POPULATIONS.
      # population_frequencies.csv counts each population's own gate, and gates
      # nest and overlap by design: "CD3 pos" contains "CD3 pos CD4 pos". Those
      # are not parts of one whole, and a centred log-ratio over them changes
      # with which nested populations happen to be declared. Every CD45+ cell
      # carries exactly one most-specific label, the remainder included, so the
      # label counts are a composition in Aitchison's sense, and the CLR and its
      # raw-percentage comparison are computed over them.
      # The cohort's samples only: the zero replacement takes its delta from
      # the smallest share in the table, and a control tube's shares, which
      # the tests never read, set it for every sample.
      fexcl <- qc_pass_rows(exclusive_label_frequencies(pops, gates, verdicts,
                                                        fpr$assignment))
      fclr <- clr_frequencies(fexcl)
      if (!is.null(fclr)) {
        cstats <- stats_group_comparison(.per_donor(fclr), group_of,
                                         reference = opt$reference_group,
                                         value_col = "clr")
        if (!is.null(cstats)) {
          write.csv(cstats, out_file(opt$outdir, "compositional_clr_stats.csv"),
                    row.names = FALSE)
          log_msg("wrote compositional_clr_stats.csv (", nrow(cstats),
                  " tests on centred log-ratios; ", attr(fclr, "clr_n_zeros"),
                  " zero value(s) replaced at ",
                  if (is.finite(attr(fclr, "clr_delta") %||% NA_real_))
                    paste0("delta = ", signif(attr(fclr, "clr_delta"), 3))
                  else "65% of each sample's one-event detection limit", ")")
          raw <- try(stats_group_comparison(.per_donor(fexcl), group_of,
                                            reference = opt$reference_group,
                                            value_col = "pct_of_cd45_pos"),
                     silent = TRUE)
          if (inherits(raw, "try-error"))
            log_msg("  WARNING compositional concordance not written: ",
                    conditionMessage(attr(raw, "condition")))
          if (!inherits(raw, "try-error")) {
            conc <- compositional_concordance(raw, cstats)
            if (!is.null(conc)) {
              write.csv(conc, out_file(opt$outdir, "compositional_concordance.csv"),
                        row.names = FALSE)
              n_art <- sum(grepl("^raw_only", conc$verdict))
              n_msk <- sum(grepl("^clr_only", conc$verdict))
              log_msg("wrote compositional_concordance.csv (",
                      sum(conc$verdict == "robust_to_composition"),
                      " robust, ", n_art, " raw-only, ", n_msk, " CLR-only)")
              if (n_art > 0)
                log_msg("  NOTE ", n_art, " comparison(s) are significant on raw ",
                        "percentages but NOT on CLR. Percentages are forced to sum ",
                        "to 100, so those may be a consequence of another ",
                        "population moving rather than their own change.")
            }
          }
        }
      }
    })
  }

  # ---- count-model abundance test, opt-in (--edger) -------------------------
  # diffcyt-DA-edgeR on each panel's exclusive-label counts; beside the rank
  # tests, never instead of them. See stats_edger_abundance().
  if (isTRUE(opt$edger) && group_tests && !is.null(pops)) {
    .edger_test <- match.arg(tolower(opt$edger_test %||% "lrt"), c("lrt", "ql"))
    .edger_norm <- if (identical(toupper(opt$edger_norm %||% "none"), "TMM")) "TMM" else "none"
    # Paired designs are blocked by donor; see stats_edger_abundance().
    .edger_block <- if (!is.null(opt$paired_column) && !is.null(smap) &&
                        all(c("sample_id", opt$paired_column) %in% names(smap)))
      setNames(as.character(smap[[opt$paired_column]]), as.character(smap$sample_id)) else NULL
    .ext_ok("edgeR count-model abundance", {
      .cnt <- .per_donor(exclusive_label_frequencies(pops, gates, verdicts, fpr$assignment))
      .res <- list()
      for (.pn in unique(stats::na.omit(.cnt$panel %||% NA_character_))) {
        .r <- stats_edger_abundance(.cnt[.cnt$panel == .pn, , drop = FALSE],
                                    group_of, reference = opt$reference_group,
                                    min_n = min_group_n, test = .edger_test,
                                    norm = .edger_norm, block = .edger_block)
        if (!is.null(.r)) { .r$panel <- .pn; .res[[.pn]] <- .r }
      }
      if (all(is.na(.cnt$panel))) {
        .r <- stats_edger_abundance(.cnt, group_of, reference = opt$reference_group,
                                    min_n = min_group_n, test = .edger_test,
                                    norm = .edger_norm, block = .edger_block)
        if (!is.null(.r)) .res[["all"]] <- .r
      }
      if (length(.res)) {
        .er <- do.call(rbind, .res)
        write.csv(.er, out_file(opt$outdir, "edger_abundance_stats.csv"),
                  row.names = FALSE)
        log_msg("wrote edger_abundance_stats.csv (", nrow(.er), " test(s), ",
                sum(.er$significant_BH), " with BH-adjusted p < 0.05). A count ",
                "model of exclusive labels, beside the rank tests on percentages")
      } else {
        log_msg("  NOTE --edger: no comparison had enough samples per group or ",
                "populations with enough cells to test")
      }
    })
    if (isTRUE(opt$edger_nested) && !is.null(freq) && all(c("count", "n_parent_events") %in% names(freq)))
      .ext_ok("edgeR nested populations", {
        .fq <- .per_donor(freq[!is.na(freq$count), , drop = FALSE])
        .den <- nested_parent_denominators(.fq, attr(spec, "parents"))
        .Pm <- stats::xtabs(.den ~ population + sample_id, data = cbind(.fq, .den = .den))
        .Pm <- matrix(as.numeric(.Pm), nrow(.Pm), dimnames = dimnames(.Pm))
        .rn <- stats_edger_abundance(.fq, group_of, reference = opt$reference_group,
                                     min_n = min_group_n, test = .edger_test,
                                     norm = "none", block = .edger_block,
                                     offset_counts = .Pm)
        if (!is.null(.rn)) {
          write.csv(.rn, out_file(opt$outdir, "edger_nested_stats.csv"), row.names = FALSE)
          log_msg("wrote edger_nested_stats.csv (", nrow(.rn), " test(s), each population ",
                  "as a share of its parent, count model with a parent-count offset)")
        }
      })
  } else if (isTRUE(opt$edger)) {
    log_msg("  NOTE --edger: no between-group test runs on this cohort (",
            if (isTRUE(opt$no_group_tests)) "--no-group-tests" else "no grouping",
            "), so no edgeR test either")
  }

  # ---- confounding: is a cohort difference really an age or sex difference? -
  if (!isTRUE(opt$no_confounding) && grouped && !is.null(freq) &&
      TRUE) {
    .ext_ok("confounding diagnostic", {
      cvs <- trimws(strsplit(opt$covariates %||% "age,sex", ",")[[1]])
      cvs <- cvs[nzchar(cvs)]
      cf <- stats_confounding(.per_donor(freq), patients, smap, group_of, covariates = cvs)
      if (!is.null(cf)) {
        write.csv(cf, out_file(opt$outdir, "confounding_diagnostics.csv"),
                  row.names = FALSE)
        hi <- sum(grepl("^HIGH", cf$confounder_risk))
        log_msg("wrote confounding_diagnostics.csv (", nrow(cf), " checks; ",
                hi, " flagged HIGH)")
        if (hi > 0)
          log_msg("  NOTE ", hi, " population(s) have a covariate that is BOTH ",
                  "unbalanced across cohorts AND associated with abundance within ",
                  "cohorts. For ",
                  "those, a cohort difference and a covariate difference are not ",
                  "separable by this design.")
      }
    })
  }

  # ---- covariate-adjusted rank ANCOVA, opt-in (--rank-ancova) ----------------
  # A between-group test, so it follows group_tests; its own block, so neither
  # --no-confounding nor a failed diagnostic takes it down.
  if (isTRUE(opt$rank_ancova) && group_tests && !is.null(freq)) {
    .ext_ok("rank ANCOVA", {
      cvs <- trimws(strsplit(opt$covariates %||% "age,sex", ",")[[1]])
      cvs <- cvs[nzchar(cvs)]
      ra <- stats_rank_ancova(.per_donor(freq), patients, smap, group_of, covariates = cvs)
      if (!is.null(ra)) {
        write.csv(ra, out_file(opt$outdir, "covariate_adjusted_stats.csv"),
                  row.names = FALSE)
        log_msg("wrote covariate_adjusted_stats.csv (", nrow(ra),
                " EXPLORATORY rank-ANCOVA fits; ",
                sum(grepl("^NOT FITTED", ra$status)),
                " refused for too few residual df)")
      }
    })
  } else if (isTRUE(opt$rank_ancova)) {
    log_msg("  NOTE --rank-ancova: no between-group test runs on this cohort (",
            if (isTRUE(opt$no_group_tests)) "--no-group-tests" else "no grouping",
            "), so no rank ANCOVA either")
  }

  # ---- clinical variables against populations and markers -------------------
  # Read from the SHEET, not from `patients`: the sheet recognises a fixed set of
  # subject attributes and carries everything else as a study column, which is
  # exactly where a severity score or an outcome flag ends up. Taking them from
  # smap is what makes those columns reachable at all.
  .clin_opt <- opt[["clinical_columns", exact = TRUE]]
  if (!is.null(.clin_opt) && nzchar(.clin_opt) && !is.null(smap)) {
    .ext_ok("clinical association", {
      cl <- trimws(strsplit(.clin_opt, ",")[[1]]); cl <- cl[nzchar(cl)]
      .sid <- as.character(smap$sample_id %||% smap$file)
      # A CLINICAL COLUMN CAN LIVE IN EITHER TABLE, so both are searched.
      # read_samplesheet() moves the columns it recognises as subject attributes
      # -- age_years, sex, infection_focus, cohort and the rest -- out of the
      # sample map and into `patients`, keyed by patient_id. Everything it does
      # not recognise stays in the map. Looking in only one of the two made half
      # the sheet's own columns invisible: age_years and infection_focus were
      # reported "not in the sheet" for a sheet that plainly contains them.
      .clin_lookup <- function(cv) {
        if (cv %in% names(smap))
          return(stats::setNames(smap[[cv]], .sid))
        if (!is.null(patients) && cv %in% names(patients) &&
            "patient_id" %in% names(smap)) {
          row <- match(norm_id(smap$patient_id), norm_id(patients$patient_id))
          return(stats::setNames(patients[[cv]][row], .sid))
        }
        NULL
      }
      found <- stats::setNames(lapply(cl, .clin_lookup), cl)
      have <- cl[!vapply(found, is.null, logical(1))]
      miss <- setdiff(cl, have)
      if (length(miss))
        log_msg("  NOTE --clinical-columns in neither the sample map nor the ",
                "patient attributes, skipped: ", paste(miss, collapse = ", "))
      if (length(have)) {
        clin <- found[have]
        # BEFORE the association, and outside the branch that needs it to have
        # produced something. This figure is about the sheet's own columns: it
        # needs no frequency table and no estimable test, and on a cohort too
        # small for the association it is the one thing still worth drawing --
        # whether the variables the study collected say the same thing twice.
        fig_clinical_correlogram(
          clin, out_file(opt$outdir, "clinical_variables_correlation.png"))
        # THE PATIENT MAP MATTERS TO THE RESULT, not just to the labels. A column
        # that is constant within a patient is tested on one value per patient;
        # without this the survivor arm of a cohort sampled three times over is
        # one patient counted three times. See clin_variable_unit().
        .pat_of <- if ("patient_id" %in% names(smap))
          stats::setNames(as.character(smap$patient_id), .sid) else NULL
        # Marker intensity within populations: the pairs functional_markers.csv
        # scopes as interpretable, every pair only where no block resolved.
        ca <- stats_clinical_association(
          freq, if (!is.null(fx) && nrow(fx)) fx else mfi, clin,
          patient_of = .pat_of)
        if (!is.null(ca)) {
          if (!is.null(ca$populations)) {
            write.csv(ca$populations,
                      out_file(opt$outdir, "clinical_association.csv"),
                      row.names = FALSE)
            if (!is.null(attr(ca$populations, "skipped")))
              write.csv(attr(ca$populations, "skipped"),
                        out_file(opt$outdir, "clinical_variables_not_tested.csv"),
                        row.names = FALSE)
            log_msg("wrote clinical_association.csv (", nrow(ca$populations),
                    " population x variable test(s), ",
                    sum(ca$populations$significant_BH, na.rm = TRUE),
                    " significant after BH within variable; ",
                    sum(ca$populations$underpowered, na.rm = TRUE),
                    " on fewer than 10 samples)")
            fig_clinical_heatmap(ca$populations, "population",
                                 out_file(opt$outdir, "clinical_association.png"),
                                 title = "Clinical variables and population abundance")
            for (cv in have) {
              .cvsafe <- gsub("[^A-Za-z0-9]+", "_", cv)
              fig_clinical_detail(
                freq, clin[[cv]], cv,
                out_file(opt$outdir, paste0("clinical_", .cvsafe, ".png")))
              # The scatter shows the data, the forest shows how well the effect is
              # pinned down. Both per variable, because an interval is only
              # readable against one axis at a time.
              fig_clinical_forest(
                ca$populations, "population", cv,
                out_file(opt$outdir,
                          paste0("clinical_effects_", .cvsafe, ".png")))
            }
            # One picture of the whole cohort: severity, outcome, timepoint and
            # infection focus as strips over the population matrix.
            # Visit first, then the study group inside it: the two design
            # variables, so each timepoint is a contiguous block of columns and
            # the groups line up the same way within every block. Ordering by a
            # severity score instead scattered the visits and made the gradient
            # it produces look like a result.
            fig_clinical_landscape(
              freq, clin, out_file(opt$outdir, "clinical_landscape.png"),
              order_by = intersect(c("timepoint", opt$group_column), names(clin)))
          }
          if (!is.null(ca$markers)) {
            write.csv(ca$markers,
                      out_file(opt$outdir, "clinical_association_markers.csv"),
                      row.names = FALSE)
            log_msg("wrote clinical_association_markers.csv (",
                    nrow(ca$markers), " population x marker x variable test(s))")
            fig_clinical_heatmap(ca$markers, "population_marker",
                                 out_file(opt$outdir,
                                           "clinical_association_markers.png"),
                                 title = "Clinical variables and marker intensity per population")
          }
        } else {
          log_msg("  NOTE clinical association produced no testable pair; every ",
                  "variable was constant, all-missing, or below the minimum ",
                  "sample count")
        }
      }
    })
  }

  # ---- population abundance per acquisition batch ---------------------------
  # Separate from the batch diagnostics, which ask whether the EMBEDDING
  # separates by batch. This asks whether the reported numbers do.
  # opt$batch_column, not `bcol`: that name is assigned inside an earlier block
  # and is not in scope here.
  .bc <- opt[["batch_column", exact = TRUE]]
  if (!is.null(.bc) && !is.null(smap) && .bc %in% names(smap)) {
    .ext_ok("populations by batch", {
      .sidb <- as.character(smap$sample_id %||% smap$file)
      fig_populations_by_batch(
        freq, stats::setNames(as.character(smap[[.bc]]), .sidb),
        out_file(opt$outdir, "populations_by_batch.png"))
    })
  }

  # ---- agreement with manual gating, cell by cell ---------------------------
  if (!is.null(opt[["manual_membership", exact = TRUE]])) {
    .ext_ok("cell by cell agreement with manual gating", {
      .mm <- read_manual_membership(opt$manual_membership)
      .me <- manual_membership_tables(.mm, reads, gates, pops, opt[["manual_map", exact = TRUE]])
      if (length(.me$missing))
        log_msg("  NOTE ", length(.me$missing), " manual membership file(s) match no FCS file: ",
                paste(utils::head(.me$missing, 5), collapse = ", "))
      if (is.null(.me$events)) {
        log_msg("  WARNING no manual population could be compared; check the names in --manual-map")
      } else {
        write.csv(.me$events, out_file(opt$outdir, "manual_agreement_events.csv"), row.names = FALSE)
        .nr <- sum(.me$events$status != "compared")
        if (.nr) log_msg("  NOTE ", .nr, " gate(s) not compared: their counts differ from the ",
                         "workspace's own by more than 0.5% of the parent")
        .f <- sort(tapply(.me$events$f1, .me$events$cyraven_population, stats::median, na.rm = TRUE))
        log_msg("wrote manual_agreement_events.csv (", nrow(.me$events), " comparisons). Median F1, ",
                "lowest first: ", paste(sprintf("%s %.2f", names(.f), .f)[seq_len(min(6L, length(.f)))],
                                        collapse = ", "))
      }
    })
  }

  # ---- agreement with manual gating -----------------------------------------
  if (!is.null(opt$manual_frequencies) && !is.null(freq)) {
    .ext_ok("agreement with manual gating", {
      .man <- read_manual_frequencies(opt$manual_frequencies, opt$manual_map)
      .ag <- manual_agreement(qc_pass_rows(freq), .man)
      if (!is.null(.ag$populations)) {
        write.csv(.ag$populations, out_file(opt$outdir, "manual_agreement.csv"), row.names = FALSE)
        write.csv(.ag$samples, out_file(opt$outdir, "manual_agreement_samples.csv"),
                  row.names = FALSE)
        log_msg("wrote manual_agreement.csv (", nrow(.ag$populations), " population(s); ",
                "median absolute error ", signif(stats::median(.ag$populations$median_abs_error), 3),
                " points)")
      }
      if (nrow(.ag$unmatched)) {
        write.csv(.ag$unmatched, out_file(opt$outdir, "manual_agreement_unmatched.csv"),
                  row.names = FALSE)
        log_msg("  NOTE ", nrow(.ag$unmatched), " manual population(s) not compared; ",
                "see manual_agreement_unmatched.csv")
      }
    })
  }

  # ---- samples relative to one another (descriptive) -------------------------
  .ext_ok("sample ordination", {
    .clr <- tryCatch(clr_frequencies(qc_pass_rows(exclusive_label_frequencies(
      pops, gates, verdicts, fpr$assignment))), error = function(e) NULL)
    .ord <- sample_ordination(.clr, mfi)
    if (!is.null(.ord)) {
      write.csv(.ord, out_file(opt$outdir, "sample_ordination.csv"), row.names = FALSE)
      .sidb <- if (!is.null(smap)) as.character(smap$sample_id %||% smap$file) else NULL
      .bo <- if (!is.null(.bc) && !is.null(smap) && .bc %in% names(smap))
        stats::setNames(as.character(smap[[.bc]]), .sidb) else NULL
      fig_sample_ordination(.ord, out_file(opt$outdir, "sample_ordination.png"),
                            group_of = if (exists("group_of")) group_of else NULL,
                            batch_of = .bo)
    }
  })

  # ---- paired / repeated-measures design ------------------------------------
  if (!is.null(opt$paired_column) && !is.null(freq) && TRUE) {
    .ext_ok("paired comparison", {
      # The pairing and condition columns may live in either metadata table; look
      # in both rather than making the user remember which.
      .col_of <- function(cn) {
        if (!is.null(smap) && cn %in% names(smap) && "sample_id" %in% names(smap))
          return(setNames(as.character(smap[[cn]]), smap$sample_id))
        if (!is.null(patients) && cn %in% names(patients) && !is.null(smap) &&
            all(c("sample_id", "patient_id") %in% names(smap))) {
          r <- match(norm_id(smap$patient_id), norm_id(patients$patient_id))
          return(setNames(as.character(patients[[cn]][r]), smap$sample_id))
        }
        NULL
      }
      pr <- .col_of(opt$paired_column)
      cd <- if (!is.null(opt$condition_column)) .col_of(opt$condition_column) else NULL
      if (is.null(pr)) {
        log_msg("  NOTE --paired-column '", opt$paired_column,
                "' not found in the sample map or patient table; paired test skipped")
      } else if (is.null(cd)) {
        log_msg("  NOTE --paired-column needs --condition-column (which condition ",
                "each member of a pair is); paired test skipped")
      } else {
        ps <- stats_paired_comparison(freq, pr, cd)
        if (!is.null(ps)) {
          write.csv(ps, out_file(opt$outdir, "paired_comparison_stats.csv"),
                    row.names = FALSE)
          np <- tapply(ps$n_pairs, ps$comparison_condition, max)
          log_msg("wrote paired_comparison_stats.csv (", nrow(ps), " tests; pairs: ",
                  paste0(names(np), " vs ", ps$reference_condition[1], " ", np,
                         collapse = ", "), "; ",
                  sum(ps$n_incomplete_pairs_dropped), " incomplete pair-slots dropped)")
        } else {
          log_msg("  NOTE paired test produced nothing, check that every pairing ",
                  "unit has at least two conditions and at least 3 complete pairs exist")
        }
        # ---- trajectories, one line per patient across the conditions --------
        # Drawn whether or not the test above produced anything: the test needs
        # complete pairs and refuses without them, and a cohort with incomplete
        # follow-up is exactly the one where seeing the lines matters most.
        #
        # The colour is the first TWO-LEVEL clinical column, which is what an
        # outcome flag looks like. A numeric score cannot colour a line usefully
        # (twelve unique values, twelve colours) and a three-level variable makes
        # three medians out of a dozen patients, so neither is used here.
        .oc <- NULL; .ocn <- "outcome"
        .clin_names <- if (!is.null(.clin_opt) && nzchar(.clin_opt))
          trimws(strsplit(.clin_opt, ",")[[1]]) else character(0)
        for (cn in .clin_names) {
          v <- .col_of(cn)
          if (is.null(v)) next
          u <- unique(stats::na.omit(trimws(as.character(v))))
          if (length(u) == 2L) { .oc <- v; .ocn <- cn; break }
        }
        fig_clinical_trajectory(
          freq, cd, pr, out_file(opt$outdir, "population_trajectories.png"),
          outcome_of = .oc, outcome_name = .ocn)
      }
    })
  }

  # ---- threshold drift: does the GATE move with cohort? ---------------------
  if (!isTRUE(opt$no_threshold_drift) && grouped && !is.null(thr_all) &&
      TRUE) {
    .ext_ok("threshold drift", {
      td <- stats_threshold_drift(thr_all, group_of, spec = spec)
      if (!is.null(td)) {
        write.csv(td, out_file(opt$outdir, "threshold_drift_stats.csv"),
                  row.names = FALSE)
        nfl <- sum(grepl("^FLAGGED", td$drift_flag))
        log_msg("wrote threshold_drift_stats.csv (", nrow(td), " markers; ",
                nfl, " flagged)")
        if (nfl > 0)
          log_msg("  NOTE ", nfl, " marker(s) have per-sample thresholds that ",
                  "differ systematically by cohort. For the populations they ",
                  "define, part of any abundance difference is a difference in ",
                  "the DEFINITION, not in the biology.")
      }
      # The cuts are on each panel's transform; under logicle they are not
      # arcsinh values.
      fig_threshold_drift(thr_all, out_file(opt$outdir, "threshold_drift.png"),
                          group_of = group_of, stats = td,
                          reference = opt$reference_group,
                          y_label = paste0("derived threshold (", .scale_lab, ")"))
    })
  }

  # ---- acquisition-day design: report only ---------------------------------
  # Which groups, visits and controls were acquired on which day. Read from the
  # headers, so it runs with or without an embedding and with or without a
  # declared batch column; it changes no cut and no test. See
  # acquisition-design.R for why the day, not Cramer's V alone, is reported.
  .acq_dates <- NULL; .acq_design <- NULL
  if (length(reads)) {
    .ext_ok("acquisition design", {
      .acq_dates <- acquisition_dates(reads)
      .smap_col <- function(cn)
        if (!is.null(cn) && !is.null(smap) && cn %in% names(smap) &&
            "sample_id" %in% names(smap))
          setNames(as.character(smap[[cn]]), smap$sample_id) else NULL
      .acq_design <- acquisition_design(
        .acq_dates,
        is_control = vapply(names(reads), function(s)
          isTRUE(verdicts[[s]]$is_control), logical(1)),
        group_of = group_of, timepoint_of = .smap_col("timepoint"),
        batch_of = .smap_col(opt$batch_column),
        batch_name = opt$batch_column %||% "batch",
        reference = opt$reference_group)
      if (!is.null(.acq_design)) {
        write.csv(.acq_design$table, out_file(opt$outdir, "acquisition_design.csv"),
                  row.names = FALSE)
        write.csv(.acq_design$checks,
                  out_file(opt$outdir, "acquisition_design_checks.csv"),
                  row.names = FALSE)
        log_msg("wrote acquisition_design.csv (", nrow(.acq_design$table),
                " acquisition date(s)) and acquisition_design_checks.csv")
        .ck <- .acq_design$checks
        for (.i in seq_len(nrow(.ck))) {
          .warn <- (.ck$check[.i] == "shared_dates" && .ck$value[.i] == 0) ||
            .ck$check[.i] %in% c("outside_reference_dates",
                                 "declared_batch_spans_dates", "dates_unparsed")
          log_msg("  ", if (.warn) "NOTE " else "", .ck$statement[.i])
        }
      }
    })
  }

  # ---- drift over calendar time, inside the reference group ----------------
  # Batches compare everyone; inside one group a trend with date is the
  # instrument or the reagents. Descriptive: never gated on. See
  # drift-over-time.R.
  if (!is.null(.acq_dates)) {
    .ext_ok("drift over time", {
      .dts <- parse_fcs_date(.acq_dates)
      names(.dts) <- names(.acq_dates)
      .tp_of <- if (!is.null(smap) && all(c("sample_id", "timepoint") %in% names(smap)))
        setNames(as.character(smap$timepoint), smap$sample_id) else NULL
      dot <- drift_over_time(.dts, thr = thr_all, freq = freq,
                             mfi = if (exists("mfi", inherits = FALSE)) mfi else NULL,
                             group_of = group_of, reference = opt$reference_group,
                             timepoint_of = .tp_of,
                             group_is_timepoint = identical(gcol, "timepoint"),
                             seed = opt$seed %||% 42L)
      if (is.null(dot$table)) {
        log_msg("  drift over time not described: ", dot$reason)
      } else {
        write.csv(dot$table, out_file(opt$outdir, "drift_over_time.csv"),
                  row.names = FALSE)
        if (nrow(dot$outside))
          write.csv(dot$outside, out_file(opt$outdir, "drift_over_time_outside.csv"),
                    row.names = FALSE)
        .top <- dot$table[dot$table$interval_excludes_zero, , drop = FALSE]
        log_msg("wrote drift_over_time.csv (", dot$rule, ", ", length(dot$samples),
                " samples, ", dot$date_range[1], " to ", dot$date_range[2], "; ",
                nrow(.top), " of ", nrow(dot$table),
                " features with a slope interval excluding zero)")
        for (.i in seq_len(min(3L, nrow(.top))))
          log_msg("  ", .top$feature_type[.i], " ",
                  paste(stats::na.omit(c(.top$population[.i], .top$marker[.i])), collapse = " / "),
                  ": rho ", .top$spearman_rho[.i], ", ", .top$change_over_span_sd[.i],
                  " SD over ", .top$span_days[.i], " days")
        if (nrow(dot$outside))
          log_msg("  NOTE ", nrow(dot$outside), " sample(s) of other groups were ",
                  "acquired outside these dates (drift_over_time_outside.csv); the ",
                  "trend cannot be carried over to them")
        if (!is.null(thr_all))
          fig_drift_over_time(thr_all, .dts, dot$samples,
                              out_file(opt$outdir, "drift_over_time.png"),
                              stats = dot$table, rule = dot$rule,
                              y_label = paste0("cut (", .scale_lab, ")"))
      }
    })
  }

  # ---- shared-day sensitivity test -----------------------------------------
  # Each group against the reference on the acquisition days holding both. A
  # sensitivity analysis beside the main tests; not run on repeated measures,
  # where samples within a day are not independent. See
  # shared-day-sensitivity.R.
  if (!is.null(.acq_dates) && grouped && !is.null(opt$reference_group) &&
      !is.null(freq)) {
    .ext_ok("shared-day sensitivity", {
      .repeated <- !is.null(opt$paired_column) || identical(gcol, "timepoint")
      .day <- parse_fcs_date(.acq_dates)
      .day <- setNames(ifelse(is.na(.day), .acq_dates, format(.day, "%Y-%m-%d")),
                       names(.acq_dates))
      if (.repeated) {
        log_msg("  shared-day sensitivity not run: repeated measures (--paired-column ",
                "or a timepoint group), where samples within a day are not independent")
      } else if (length(unique(stats::na.omit(.day[names(group_of)]))) > 1L) {
        sds <- stats_shared_day_sensitivity(freq, .day, group_of, opt$reference_group,
                                            seed = opt$seed %||% 42L)
        if (!is.null(sds)) {
          write.csv(sds, out_file(opt$outdir, "shared_day_sensitivity.csv"),
                    row.names = FALSE)
          .ns <- unique(sds$comparison[sds$n_days == 0L])
          log_msg("wrote shared_day_sensitivity.csv (", length(unique(sds$comparison)),
                  " comparison(s); a sensitivity analysis on same-day samples only)")
          for (.c in .ns)
            log_msg("  NOTE ", .c, ": not separable from acquisition date, no shared day")
          for (.c in setdiff(unique(sds$comparison), .ns)) {
            .r <- sds[sds$comparison == .c, , drop = FALSE]
            log_msg("  ", .c, ": ", .r$n_days[1], " shared day(s), ",
                    max(.r$n_group), " + ", max(.r$n_reference), " samples of ",
                    max(.r$n_group_all), " + ", max(.r$n_reference_all),
                    "; ", sum(.r$p_adj < 0.05, na.rm = TRUE), " of ", nrow(.r),
                    " population(s) at BH p < 0.05 within days; smallest attainable p ",
                    signif(min(.r$min_attainable_p, na.rm = TRUE), 3))
          }
        }
      }
    })
  }

  # ---- mixed-effects abundance model for repeated measures, opt-in ---------
  # Every sample, incomplete donors included; beside the paired tests, never
  # instead of them. See stats-mixed-abundance.R.
  if (isTRUE(opt$mixed_model)) {
    .ext_ok("mixed-effects abundance model", {
      .mcol <- function(cn) {
        if (is.null(cn)) return(NULL)
        if (!is.null(smap) && cn %in% names(smap) && "sample_id" %in% names(smap))
          return(setNames(as.character(smap[[cn]]), smap$sample_id))
        if (!is.null(patients) && cn %in% names(patients) && !is.null(smap) &&
            all(c("sample_id", "patient_id") %in% names(smap))) {
          r <- match(norm_id(smap$patient_id), norm_id(patients$patient_id))
          return(setNames(as.character(patients[[cn]][r]), smap$sample_id))
        }
        NULL
      }
      .donor <- .mcol(opt$paired_column)
      .time <- .mcol(opt$condition_column)
      if (is.null(pops) || is.null(.donor) || is.null(.time)) {
        log_msg("  NOTE --mixed-model needs --paired-column (the donor) and ",
                "--condition-column (the visit), both found in the sample map or ",
                "patient table; not run")
      } else if (!requireNamespace("lme4", quietly = TRUE)) {
        log_msg("  NOTE --mixed-model needs the package lme4, which is not installed; not run")
      } else {
        # A between-donor group only when it is constant within every donor and
        # is not the visit itself.
        .grp <- NULL
        if (!is.null(group_of) && !identical(gcol, opt$condition_column)) {
          .g <- group_of[intersect(names(group_of), names(.donor))]
          .per <- tapply(.g, .donor[names(.g)], function(v) length(unique(stats::na.omit(v))))
          if (length(unique(stats::na.omit(.g))) >= 2L && all(.per <= 1L)) .grp <- .g
          else if (length(unique(stats::na.omit(.g))) >= 2L)
            log_msg("  NOTE --mixed-model: '", gcol, "' varies within a donor, so it is ",
                    "not fitted as a between-donor group")
        }
        .day <- NULL
        if (!is.null(opt$mixed_random)) {
          if (identical(opt$mixed_random, "acquisition_date")) {
            if (!is.null(.acq_dates)) {
              .d <- parse_fcs_date(.acq_dates)
              .day <- setNames(ifelse(is.na(.d), .acq_dates, format(.d, "%Y-%m-%d")),
                               names(.acq_dates))
            }
          } else .day <- .mcol(opt$mixed_random)
          if (is.null(.day))
            log_msg("  NOTE --mixed-random '", opt$mixed_random, "' not found; ",
                    "fitted with the donor intercept only")
        }
        .cnt <- exclusive_label_frequencies(pops, gates, verdicts, fpr$assignment)
        .panels <- unique(stats::na.omit(.cnt$panel %||% NA_character_))
        .res <- list()
        for (.pn in if (length(.panels)) .panels else NA_character_) {
          .c <- if (is.na(.pn)) .cnt else .cnt[.cnt$panel == .pn, , drop = FALSE]
          .r <- stats_mixed_abundance(.c, .donor, .time, group_of = .grp, day_of = .day,
                                      reference_time = opt$reference_group,
                                      reference_group = opt$reference_group,
                                      n_boot = opt$mixed_bootstrap %||% 199L,
                                      seed = opt$seed %||% 42L)
          if (!is.null(.r)) { .r$panel <- .pn; .res[[length(.res) + 1L]] <- .r }
        }
        if (length(.res)) {
          .mm <- do.call(rbind, .res)
          write.csv(.mm, out_file(opt$outdir, "mixed_abundance_stats.csv"), row.names = FALSE)
          .tt <- .mm[.mm$row == "term", , drop = FALSE]
          log_msg("wrote mixed_abundance_stats.csv (", length(unique(.mm$population)),
                  " population(s), ", max(.mm$n_samples), " samples from ",
                  max(.mm$n_donors), " donors; random: ", paste(names(table(.mm$random[!duplicated(.mm$population)])),
                  table(.mm$random[!duplicated(.mm$population)]), sep = " x", collapse = ", "),
                  "; p from ",
                  if ((opt$mixed_bootstrap %||% 199L) > 0L)
                    paste(opt$mixed_bootstrap %||% 199L, "parametric-bootstrap draws")
                  else "the chi-squared reference, anti-conservative at this size",
                  "; ",
                  paste0(tapply(.tt$p_adj < 0.05, .tt$term, sum, na.rm = TRUE), " at BH p < 0.05 for ",
                         names(tapply(.tt$p_adj, .tt$term, length)), collapse = ", "),
                  "; ", sum(.mm$singular[!duplicated(.mm$population)]),
                  " singular fit(s))")
        } else {
          log_msg("  NOTE --mixed-model: no population had enough samples with cells to fit")
        }
      }
    })
  }

  # ---- batch-effect diagnostic ---------------------------------------------
  if (!is.null(.cells_all) && TRUE) {
    .ext_ok("batch diagnostic", {
      bcol <- opt$batch_column
      bcells <- .cells_all
      if (!is.null(bcol) && !bcol %in% names(bcells)) {
        # Not already merged onto the cells table -- pull it from the metadata.
        v <- NULL
        if (!is.null(smap) && bcol %in% names(smap) && "sample_id" %in% names(smap))
          v <- setNames(as.character(smap[[bcol]]), smap$sample_id)
        else if (!is.null(patients) && bcol %in% names(patients) && !is.null(smap) &&
                 all(c("sample_id", "patient_id") %in% names(smap)))
          v <- setNames(as.character(patients[[bcol]][
            match(norm_id(smap$patient_id), norm_id(patients$patient_id))]),
            smap$sample_id)
        if (!is.null(v)) bcells[[bcol]] <- unname(v[bcells$sample_id])
        else {
          log_msg("  NOTE --batch-column '", bcol, "' not found anywhere; ",
                  "falling back to the FCS acquisition date")
          bcol <- NULL
        }
      }
      if (is.null(bcol)) {
        # Free batch variable: the $DATE keyword every acquisition writes. Used
        # only when it actually varies -- one date is one batch, and a diagnostic
        # of a single batch is a figure that can only say "yes, they match".
        ad <- vapply(names(reads), function(s) {
          k <- reads[[s]]$keywords
          v <- k[["$DATE"]] %||% k[["DATE"]] %||% NA_character_
          as.character(v)[1]
        }, character(1))
        if (length(unique(stats::na.omit(ad))) > 1L) {
          bcells$acquisition_date <- unname(ad[bcells$sample_id])
          bcol <- "acquisition_date"
          log_msg("  batch variable: FCS $DATE keyword (",
                  length(unique(stats::na.omit(ad))), " distinct dates)")
        }
      }
      if (!is.null(bcol)) {
        # The timepoint is attached BEFORE the report, not just before the
        # figure: it is now one of the variables batch is tested against, and on
        # a repeated-measures design it is the primary comparison. Whether the
        # embedded cell table already carries it depends on which covariates
        # resolved, so a missing column is filled from the sample sheet rather
        # than assumed.
        if (!"timepoint" %in% names(bcells) && !is.null(smap) &&
            all(c("sample_id", "timepoint") %in% names(smap)))
          bcells$timepoint <- unname(setNames(
            as.character(smap$timepoint), smap$sample_id)[bcells$sample_id])
        br <- batch_mixing_report(bcells, bcol,
                                  group_col = c(gcol, "timepoint"),
                                  seed = opt$seed)
        # A DECLARED COLUMN THAT IS NOT AN ACQUISITION BATCH. When one of its
        # levels spans several acquisition dates, the dates are examined too
        # and their rows added beside the declared column's (`batch_column`
        # tells them apart). The figure and the drift tables stay on the
        # declared column, which is what the user asked about.
        .br_summary <- br$summary; .br_conf <- br$confounding
        if (!is.null(br) && !identical(bcol, "acquisition_date") &&
            !is.null(.acq_design) &&
            "declared_batch_spans_dates" %in% .acq_design$checks$check &&
            length(unique(stats::na.omit(.acq_dates[unique(bcells$sample_id)]))) > 1L) {
          .bc2 <- bcells
          .bc2$acquisition_date <- unname(.acq_dates[.bc2$sample_id])
          br_d <- batch_mixing_report(.bc2, "acquisition_date",
                                      group_col = c(gcol, "timepoint"),
                                      seed = opt$seed)
          if (!is.null(br_d)) {
            .br_summary <- rbind(.br_summary, br_d$summary)
            if (!is.null(br_d$confounding)) {
              .br_conf <- rbind(.br_conf, br_d$confounding)
              .br_conf <- .br_conf[order(-.br_conf$cramers_v), , drop = FALSE]
            }
            log_msg("  batch variable also examined: FCS $DATE (",
                    length(unique(stats::na.omit(.bc2$acquisition_date))),
                    " distinct dates), because '", bcol, "' spans several")
          }
        }
        if (!is.null(br)) {
          write.csv(.br_summary, out_file(opt$outdir, "batch_mixing_stats.csv"),
                    row.names = FALSE)
          if (!is.null(.br_conf))
            write.csv(.br_conf,
                      out_file(opt$outdir, "batch_group_confounding.csv"),
                      row.names = FALSE)
          log_msg("wrote batch_mixing_stats.csv, ",
                  paste0(.br_summary$batch_column, ": ", .br_summary$verdict,
                         collapse = "; "))
          # Every variable that is at least moderately entangled with batch, not
          # only the one that crosses the "no correction is safe" line. A
          # moderate association still means a difference along that variable is
          # partly an acquisition difference, and the reader has to be told
          # which variable it is.
          if (!is.null(.br_conf)) {
            .cf <- .br_conf[!grepl("^(low|not estimable)", .br_conf$verdict),
                            , drop = FALSE]
            for (.i in seq_len(nrow(.cf)))
              log_msg("  NOTE ", .cf$batch_column[.i], " overlaps ", .cf$group_column[.i],
                      " (Cramer's V = ", .cf$cramers_v[.i], ", ",
                      .cf$verdict[.i], "). A difference along ",
                      .cf$group_column[.i], " is partly an acquisition ",
                      "difference; this pipeline reports the overlap rather ",
                      "than correcting it away.")
          }
          # Split by visit: a batch effect repeats inside every facet, whereas a
          # visit effect is one facet differing from its neighbours. Pooled,
          # the two are the same picture.
          fig_batch_diagnostic(bcells, br,
                               out_file(opt$outdir, "batch_diagnostic.png"), bcol,
                               facet_col = "timepoint")
        }

        # WHICH channel moved, not merely whether the batches mix. iLISI above is
        # a property of the embedding and names nothing anyone can act on; a
        # flagged marker names a reagent lot or a detector.
        #
        # Two views, because they fail differently. The threshold test reuses
        # stats_threshold_drift() with batch as the grouping variable -- it was
        # always generic in that argument -- and sees drift that moves the CUT.
        # The distributional test sees a marker that changed its spread or lost
        # its separation while the density minimum between the modes stayed put,
        # which the first cannot detect at all.
        # The embedding's own features: the cell table also carries columns
        # joined on from the sample sheet (age, BMI), which are not markers.
        .mbd_feats <- unique(unlist(lapply(embeddings, `[[`, "features")))
        mbd <- marker_batch_drift(bcells, bcol,
                                  markers = if (length(.mbd_feats)) .mbd_feats,
                                  seed = opt$seed %||% 42L)
        if (!is.null(mbd)) {
          write.csv(mbd, out_file(opt$outdir, "marker_batch_drift.csv"),
                    row.names = FALSE)
          nfl <- sum(mbd$verdict == "differs between batches")
          log_msg("wrote marker_batch_drift.csv (", nfl, " of ", nrow(mbd),
                  " marker(s) differ between batches by at least half their own ",
                  "spread", if (nfl) paste0("; worst: ", mbd$marker[1], ", ",
                                            mbd$emd_over_mad[1], " MAD") else "", ")")
        }
        bmap <- setNames(as.character(bcells[[bcol]]), bcells$sample_id)
        bmap <- bmap[!duplicated(names(bmap))]
        btd <- stats_threshold_drift(thr_all, bmap, spec)
        if (!is.null(btd)) {
          write.csv(btd, out_file(opt$outdir, "threshold_batch_drift.csv"),
                    row.names = FALSE)
          log_msg("wrote threshold_batch_drift.csv (the same test as ",
                  "threshold_drift_stats.csv, grouped by ", bcol,
                  " instead of by study group)")
        }
      }
    })
  }

  # The reads of one embedding's panel, whose $PnN the exported gates name; all
  # of them where the embedding is not one panel's.
  .in_panel <- function(pn) {
    s <- names(fpr$assignment)[fpr$assignment %in% pn]
    if (length(s)) s else names(reads)
  }

  # ---- unsupervised clustering vs the gate spec -----------------------------
  if (isTRUE(opt$unsupervised) && TRUE) {
    for (pn in names(embeddings)) {
      .ext_ok(paste0("unsupervised clustering (", pn, ")"), {
        sfx2 <- if (length(embeddings) > 1L) paste0("_", pn) else ""
        # Every embedded cell, the unlabelled remainder included: hiding it
        # (the figure copy, without --other) left the agreement nothing to call
        # an undescribed population, which is what the check is for.
        ec <- all_cells[[pn]] %||% embeddings[[pn]]$cells
        uc <- run_unsupervised_clusters(ec, embeddings[[pn]]$features,
                                        n_clusters = opt$cluster_k,
                                        grid = opt$cluster_grid, seed = opt$seed,
                                        scale_method = umap_scale_method(opt))
        if (!is.null(uc)) {
          out <- data.frame(sample_id = ec$sample_id,
                            event_index = ec$event_index,
                            population_label = ec$population_label,
                            cluster = uc$cluster, som_node = uc$node,
                            stringsAsFactors = FALSE)
          write.csv(out, out_file(opt$outdir,
                    paste0("unsupervised_clusters", sfx2, ".csv")), row.names = FALSE)
          ag <- cluster_gate_agreement(ec, uc$cluster, spec = spec,
                                       cluster_markers = uc$markers)
          if (!is.null(ag)) {
            write.csv(ag$per_cluster, out_file(opt$outdir,
                      paste0("cluster_gate_agreement_clusters", sfx2, ".csv")),
                      row.names = FALSE)
            write.csv(ag$per_population, out_file(opt$outdir,
                      paste0("cluster_gate_agreement_populations", sfx2, ".csv")),
                      row.names = FALSE)
            nun <- sum(grepl("^UNDESCRIBED", ag$per_cluster$interpretation))
            nsus <- sum(grepl("^SUSPECT", ag$per_population$interpretation))
            log_msg("wrote cluster_gate_agreement_*", sfx2, ".csv (", nun,
                    " undescribed cluster(s), ", nsus,
                    " population(s) with a suspect threshold)")
            if (nsus > 0)
              log_msg("  NOTE a population flagged SUSPECT THRESHOLD has cells ",
                      "that cluster together phenotypically but fail its Boolean ",
                      "gate. That is a gating problem, not a biological result.")
          }
          fig_unsupervised_clusters(ec, uc$cluster, out_file(opt$outdir,
                                    paste0("unsupervised_clusters", sfx2, ".png")),
                                    agreement = ag, panel_label = pn)

          # ---- learned gating strategies for undescribed clusters ------------
          # Runs only on request. It answers the question the agreement table
          # RAISES but cannot settle -- what IS that cluster -- by fitting a
          # gate to it. Nothing it produces re-enters the analysis: the scored
          # populations, frequencies and every tested result are untouched
          # whether this runs or not. It proposes; a human disposes.
          if (isTRUE(opt$explain_clusters) && !is.null(ag)) {
            .ext_ok(paste0("learned gate proposals (", pn, ")"), {
              ex <- explain_unmatched_clusters(
                ec, uc$cluster, embeddings[[pn]]$features, ag,
                max_clusters = opt$explain_max_clusters %||% 4L,
                max_depth    = opt$explain_max_depth %||% 4L)
              if (!is.null(ex)) {
                write.csv(ex$summary, out_file(opt$outdir,
                          paste0("cluster_gate_proposals", sfx2, ".csv")),
                          row.names = FALSE)
                write.csv(ex$polygons, out_file(opt$outdir,
                          paste0("cluster_gate_polygons", sfx2, ".csv")),
                          row.names = FALSE)
                if (isTRUE(opt$export_gates))
                  .ext_ok(paste0("gate export (", pn, ")"), {
                    .tr <- transforms[[pn]]
                    write_gating_ml(ex$polygons,
                      out_file(opt$outdir,
                                paste0("cluster_gates", sfx2, ".gatingml.xml")),
                      transform = .tr, id_col = "cluster",
                      x_col = "x_asinh", y_col = "y_asinh",
                      channel_map = gating_ml_markers(reads[.in_panel(pn)]),
                      compensation_ref = gating_ml_compensation(reads),
                      spillover = gating_ml_spillover(reads[.in_panel(pn)], .ext_spill))
                    .lin <- polygons_linear_table(ex$polygons, .tr,
                              id_col = "cluster", x_col = "x_asinh",
                              y_col = "y_asinh")
                    if (!is.null(.lin))
                      write.csv(.lin, out_file(opt$outdir,
                        paste0("cluster_gate_polygons_linear", sfx2, ".csv")),
                        row.names = FALSE)
                  })
                log_msg("wrote cluster_gate_proposals", sfx2, ".csv and ",
                        "cluster_gate_polygons", sfx2, ".csv (",
                        length(ex$strategies), " strategy/strategies)")
                log_msg("  NOTE a proposed gate is DESCRIPTIVE. It says where ",
                        "these cells sit in marker space, not that they are a ",
                        "real population. Metrics are held-out, but the cluster ",
                        "itself came from the same cells.")
                # Not `fx`: .ext_ok evaluates in this function's frame, so the
                # name would overwrite the functional-marker table that the
                # timepoint split reads later.
                .fxm <- as.matrix(ec[, intersect(embeddings[[pn]]$features,
                                                 names(ec)), drop = FALSE])
                for (kk in names(ex$strategies)) {
                  fig_gate_strategy(
                    .fxm, as.integer(uc$cluster == as.integer(kk)),
                    ex$strategies[[kk]],
                    out_file(opt$outdir, paste0("cluster_gate_strategy_",
                                                 kk, sfx2, ".png")),
                    label = paste0("cluster ", kk))
                }
              }
            })
          }
        }
      })
    }
  }

  # ---- labels supplied by another tool --------------------------------------
  # Runs on the embedded cells, so it sits after the clustering block and needs
  # nothing from it. What it produces is a gate for a population this package did
  # not define, measured on donors it was not fitted to. Descriptive throughout:
  # no scored population, frequency or test is touched.
  if (!is.null(opt$external_labels)) {
    .ext_ok("external label gates", {
      .lab <- read_external_labels(opt$external_labels)
      for (pn in names(embeddings)) {
        sfx3 <- if (length(embeddings) > 1L) paste0("_", pn) else ""
        # Every gated cell is joined; explain_external_labels() fits on the
        # labelled ones only, since an unlabelled cell's type is unknown.
        .ec <- join_external_labels(all_cells[[pn]] %||% embeddings[[pn]]$cells, .lab)
        if (is.null(.ec)) next
        # The person, where the sample map names one: with several samples per
        # person, leaving out one sample keeps the same person in training.
        .ec$.donor <- as.character(.ec$sample_id)
        if (!is.null(smap) && all(c("sample_id", "patient_id") %in% names(smap))) {
          .who <- as.character(smap$patient_id)[match(.ec$.donor, as.character(smap$sample_id))]
          .ec$.donor[!is.na(.who)] <- .who[!is.na(.who)]
        }
        .ld <- label_disagreement(
          .ec, embeddings[[pn]]$features, .ec$.donor,
          max_cells = opt$transfer_max_cells %||% 20000L,
          cores = {
            .t <- suppressWarnings(as.integer(opt$threads %||% 0L))
            if (is.na(.t) || .t < 1L)
              max(1L, (parallel::detectCores() %||% 2L) - 1L) else .t
          },
          seed = opt$seed %||% 42L)
        if (!is.null(.ld)) {
          write.csv(.ld$summary, out_file(opt$outdir,
                    paste0("label_disagreement", sfx3, ".csv")), row.names = FALSE)
          write.csv(.ld$per_donor, out_file(opt$outdir,
                    paste0("label_disagreement_donors", sfx3, ".csv")), row.names = FALSE)
          .top <- .ld$summary[is.finite(.ld$summary$share_disagree_worst) &
                                .ld$summary$share_disagree_worst > 0.1, , drop = FALSE]
          log_msg("  wrote label_disagreement", sfx3, ".csv (", nrow(.ld$summary),
                  " label(s))",
                  if (nrow(.top)) paste0("; more than 10% of a donor's cells look like ",
                    "another label in the other donors: ",
                    paste(.top$label, collapse = ", ")))
        }
        .xl <- explain_external_labels(
          .ec, embeddings[[pn]]$features, donor_col = ".donor",
          seed = opt$seed %||% 42L,
          max_labels = opt$external_max_labels %||% 6L,
          max_donors = opt$transfer_max_donors %||% 8L,
          transfer_max_cells = opt$transfer_max_cells %||% 20000L,
          max_depth = opt$explain_max_depth %||% 4L)
        if (is.null(.xl)) next
        write.csv(.xl$summary, out_file(opt$outdir,
                  paste0("external_label_gates", sfx3, ".csv")), row.names = FALSE)
        if (!is.null(.xl$polygons))
          write.csv(.xl$polygons, out_file(opt$outdir,
                    paste0("external_label_polygons", sfx3, ".csv")),
                    row.names = FALSE)
        if (!is.null(.xl$transfer)) {
          write.csv(.xl$transfer, out_file(opt$outdir,
                    paste0("gate_transferability", sfx3, ".csv")), row.names = FALSE)
          write.csv(.xl$transfer_summary, out_file(opt$outdir,
                    paste0("gate_transferability_summary", sfx3, ".csv")),
                    row.names = FALSE)
          .weak <- .xl$transfer_summary[
            is.finite(.xl$transfer_summary$f1_min) &
              .xl$transfer_summary$f1_min < 0.5, , drop = FALSE]
          if (nrow(.weak))
            log_msg("  NOTE ", nrow(.weak), " gate(s) score below F1 0.5 on at ",
                    "least one held-out donor, so they describe the donors they ",
                    "were fitted to rather than the population: ",
                    paste(.weak$label, collapse = ", "))
        }
        for (kk in names(.xl$strategies))
          fig_gate_strategy(
            as.matrix(.ec[, intersect(embeddings[[pn]]$features, names(.ec)),
                          drop = FALSE]),
            as.integer(!is.na(.ec$external_label) & .ec$external_label == kk),
            .xl$strategies[[kk]],
            out_file(opt$outdir, paste0("external_label_strategy_",
                                         gsub("[^A-Za-z0-9_.-]", "_", kk),
                                         sfx3, ".png")),
            label = kk)
        if (isTRUE(opt$export_gates) && !is.null(.xl$polygons))
          .ext_ok(paste0("gate export (", pn, ", external labels)"), {
            .tr <- transforms[[pn]]
            write_gating_ml(.xl$polygons, out_file(opt$outdir,
                            paste0("external_label_gates", sfx3, ".gatingml.xml")),
                            transform = .tr,
                            channel_map = gating_ml_markers(reads[.in_panel(pn)]),
                            compensation_ref = gating_ml_compensation(reads),
                            spillover = gating_ml_spillover(reads[.in_panel(pn)], .ext_spill))
            .lin <- polygons_linear_table(.xl$polygons, .tr)
            if (!is.null(.lin))
              write.csv(.lin, out_file(opt$outdir,
                        paste0("external_label_polygons_linear", sfx3, ".csv")),
                        row.names = FALSE)
          })
      }
    })
  }

  # ---- conformance against an accepted baseline -----------------------------
  # The second reference. thresholds_used.csv compares each sample against its
  # peers in this run and catches one bad tube; this compares the run against a
  # run that was accepted earlier and catches the case where everything moved
  # together, which the peer check cannot see because the peers moved with it.
  .drift_failed <- FALSE
  if (!is.null(opt$baseline)) {
    # The verdict is taken from what the block RETURNS rather than assigned from
    # inside it, so it does not depend on which environment .ext_ok's promise
    # happens to evaluate in.
    .drift_failed <- isTRUE(.ext_ok("specification conformance", {
      .bl <- read_spec_baseline(opt$baseline)
      .cf <- specification_conformance(thr_all, freq, spec, .bl,
                                       transform = opt$transform %||% "arcsinh",
                                       transforms = transforms)
      if (!is.null(.cf$markers))
        write.csv(.cf$markers, out_file(opt$outdir,
                  "specification_conformance.csv"), row.names = FALSE)
      if (!is.null(.cf$populations))
        write.csv(.cf$populations, out_file(opt$outdir,
                  "specification_conformance_populations.csv"), row.names = FALSE)
      if (!is.null(.cf$spec_changes))
        write.csv(.cf$spec_changes, out_file(opt$outdir,
                  "specification_changes.csv"), row.names = FALSE)
      log_msg("conformance against baseline of ", .cf$summary$baseline_created,
              ": ", .cf$summary$n_fail, " failure(s), ",
              .cf$summary$n_qualify, " qualified, ",
              .cf$summary$n_method_changed %||% 0L, " placed by a different method")
      if ((.cf$summary$n_method_changed %||% 0L) > 0)
        log_msg("  NOTE for some markers the baseline's cuts came from a control ",
                "tube and this run's from the samples (or the reverse); their ",
                "verdict is 'method changed', not a pass or a fail. Acquire the ",
                "same control with the new batch, or re-baseline.")
      if (isTRUE(.cf$summary$transform_changed))
        log_msg("  NOTE the transform differs from the baseline's, so thresholds ",
                "are on a different scale and no marker comparison is meaningful. ",
                "Re-baseline, or re-run with the baseline's transform.")
      if (isTRUE(.cf$summary$spec_changed))
        log_msg("  NOTE the population specification changed since the baseline; ",
                "see specification_changes.csv. A redefined population is a ",
                "different measurement, not a drifting one.")
      if (.cf$summary$n_fail > 0)
        log_msg("  WARNING this run no longer places its cuts where the baseline ",
                "did. Frequencies from the two runs are not the same measurement ",
                "and should not be pooled until someone has looked.")
      .cf$summary$n_fail > 0
    }))
  }
  if (!is.null(opt$write_baseline)) {
    .ext_ok("baseline", {
      write_spec_baseline(opt$write_baseline, thr_all, freq, spec, opt, cofactors,
                          transforms)
      log_msg("wrote baseline ", opt$write_baseline,
              " (compare a later run against it with --baseline)")
    })
  }

  # ---- MIFlowCyt report -----------------------------------------------------
  # Written by default, because a reporting standard nobody remembers to ask for
  # is one nobody files. Costs nothing: the instrument section is keywords this
  # run already holds and discards, and the analysis section is the run itself.
  if (!isTRUE(opt$no_miflowcyt)) {
    .ext_ok("MIFlowCyt report", {
      write_miflowcyt(out_file(opt$outdir, "miflowcyt.md"), reads, opt = opt,
                      spec = spec, transforms = transforms, fpr = fpr,
                      thresholds = thr_all, removal = .removal)
    })
  }

  # ---- the methods catalogue, and the evidence for it ---------------------
  # Immunophenotyping papers report t-tests and ANOVA; this run reports rank
  # tests. statistical_methods.csv states every commonly reported method and
  # what was done about it, and normality_tests.csv carries the Shapiro-Wilk
  # and Brown-Forsythe results that justify the choice, so a reader can check
  # it rather than take it on trust. Both are written on every run, including
  # ungrouped ones, where the catalogue records why no test ran at all.
  .ext_ok("statistical methods catalogue", {
    ngrp <- if (!is.null(group_of))
      length(unique(stats::na.omit(unname(group_of)))) else NA_integer_
    ntest <- if (exists("gstats", inherits = FALSE) && !is.null(gstats))
      nrow(gstats) else NA_integer_
    # What ran is read from what was written, so the catalogue cannot list a
    # test this run did not compute, or omit one it did.
    .wrote <- function(pat) length(output_list(opt$outdir, pat)) > 0L
    smt <- statistical_methods_table(
      n_groups = ngrp, paired = .wrote("^paired_comparison_stats\\.csv$"),
      n_tests = ntest,
      ran = list(group_tests = group_tests,
                 parametric = .wrote("^parametric_tests.*\\.csv$"),
                 compositional = .wrote("^compositional_clr_stats\\.csv$"),
                 uncertainty = !is.null(unc),
                 normality = !is.null(freq) && !is.null(group_of),
                 batch = .wrote("^batch_mixing_stats\\.csv$"),
                 confounding = .wrote("^confounding_diagnostics\\.csv$"),
                 rank_ancova = .wrote("^covariate_adjusted_stats\\.csv$"),
                 edger = .wrote("^edger_abundance_stats\\.csv$"),
                 shared_day = .wrote("^shared_day_sensitivity\\.csv$"),
                 mixed = .wrote("^mixed_abundance_stats\\.csv$")))
    write.csv(smt, out_file(opt$outdir, "statistical_methods.csv"),
              row.names = FALSE)
    log_msg("wrote statistical_methods.csv (", nrow(smt),
            " methods; ", sum(smt$role == "used"), " used)")
  })
  .ext_ok("normality and variance diagnostics", {
    if (!is.null(freq) && !is.null(group_of)) {
      nt <- normality_report(.per_donor(freq), group_of)
      if (!is.null(nt) && nrow(nt)) {
        write.csv(nt, out_file(opt$outdir, "normality_tests.csv"),
                  row.names = FALSE)
        nnorm <- sum(grepl("^departs", nt$interpretation))
        log_msg("wrote normality_tests.csv (", nrow(nt), " tests; ", nnorm,
                " departing from normal). Shapiro-Wilk at these group sizes ",
                "has little power, so a non-significant result is not ",
                "evidence of normality -- which is the argument for the ",
                "rank tests used above.")
      }
    }
  })

  # ---- explore mode -------------------------------------------------------
  # Everything below writes into <outdir>/explore/ and touches no existing
  # output. Wrapped like every other extension, so a failure here cannot take
  # down a run whose declared deliverables are already on disk.
  if (isTRUE(opt$explore)) {
    .ext_ok("explore mode", {
      # --maybe-learn is the only thing that lets the two analyses see each
      # other. Without it explore gets the transform and the group labels and
      # nothing else: the transform because it is a property of the panel
      # derived from the data rather than anything the specification decided,
      # and the group labels because they come from the sample sheet, not from
      # the analysis. Thresholds, QC verdicts, scored populations and the
      # confounding verdict are all products of the declared run, so they are
      # withheld, and explore names its clusters against cuts it places on each
      # sample's own cells (see run_explore()).
      .learn <- isTRUE(opt$maybe_learn)
      .conf <- NULL
      if (.learn) {
        .cpath <- out_file(opt$outdir, "batch_group_confounding.csv")
        if (file.exists(.cpath))
          .conf <- utils::read.csv(.cpath, stringsAsFactors = FALSE)
      }
      log_msg("explore: ", if (.learn)
        "--maybe-learn is set, the declared run lends its thresholds, QC verdicts and confounding verdict"
        else "isolated from the declared analysis; pass --maybe-learn to link them")
      .ex <- run_explore(reads, fpr, opt, opt$outdir, transforms = transforms,
                         gates = if (.learn) gates else NULL,
                         verdicts = if (.learn) verdicts else NULL,
                         pops = if (.learn) pops else NULL,
                         group_of = ungroup_anchors(group_of, smap),
                         donor_of = donors_of(smap), confounding = .conf,
                         total_counts = .total_counts,
                         file_paths = fcs)

      # The other direction, and the only thing explore is allowed to add to
      # the declared deliverables. One file, written only under the flag, so a
      # run without it produces byte-identical output to a run with no
      # --explore at all.
      if (.learn && !is.null(.ex$gaps) && nrow(.ex$gaps)) {
        write.csv(.ex$gaps, out_file(opt$outdir, "spec_gaps.csv"),
                  row.names = FALSE)
        nlump <- sum(.ex$gaps$issue == "population spans several clusters")
        nmiss <- sum(.ex$gaps$issue == "cluster no declared population covers")
        log_msg("wrote spec_gaps.csv (", nlump, " population(s) spanning ",
                "several clusters, ", nmiss, " cluster(s) nothing covers). ",
                "This is what unsupervised clustering says about the ",
                "specification, and it exists only because --maybe-learn is set.")

        # THE NEXT SPECIFICATION, ASSEMBLED RATHER THAN DESCRIBED.
        #
        # spec_gaps.csv says which clusters nothing covers; the explore
        # suggested spec says what those clusters are. Until now the user had
        # to read one, find the entry in the other, and paste it into a third
        # file by hand -- and the suggested spec could not be run even then,
        # because it was written in a vocabulary no parser accepts.
        #
        # This writes the declared specification with the uncovered clusters
        # appended as further populations, in the config's own format, ready
        # to pass straight back as --config. It is still a DRAFT: a cluster is
        # not a population, the names are placeholders, and the entries want
        # merging and naming before anyone reports a frequency from them.
        # Nothing in this run uses it.
        .nextcfg <- try(write_suggested_config(
          cfg, .ex, out_file(opt$outdir, "suggested_config_next_run.yaml")),
          silent = TRUE)
        if (inherits(.nextcfg, "try-error"))
          log_msg("  WARNING suggested_config_next_run.yaml not written: ",
                  conditionMessage(attr(.nextcfg, "condition")))
        if (!inherits(.nextcfg, "try-error") && !is.null(.nextcfg))
          log_msg("wrote suggested_config_next_run.yaml (", .nextcfg$n_declared,
                  " declared population(s) + ", .nextcfg$n_added,
                  " draft population(s) for the clusters nothing covered). ",
                  "Curate it, then pass it as --config; nothing in THIS run ",
                  "used it.")
      }
    })
  }

  # ---- the whole figure set, once per timepoint ---------------------------
  # Placed here, before the report, so the split figures exist when the report
  # sweeps the directory. See R/split-by.R for why this is a second pass over
  # the computed artefacts rather than a pipeline run per visit.
  if (isTRUE(opt$split_by_timepoint)) {
    .ext_ok("split figures by timepoint", {
      log_step("STEP 7e - figures split by timepoint")
      .mp <- length(fpr$panels) > 1L
      for (.pn in names(.split_panels)) {
        .bypanel <- function(x) if (.mp && !is.null(x) && "panel" %in% names(x))
          x[!is.na(x$panel) & x$panel == .pn, , drop = FALSE] else x
        split_figures_by_timepoint(list(
          smap         = smap,
          freq         = .bypanel(freq),
          mfi          = .bypanel(mfi),
          fx           = .bypanel(fx),
          rt           = .bypanel(rt),
          tc           = .total_counts,
          ufreq        = if (!is.null(unc)) unc$frequencies else NULL,
          cells        = .split_panels[[.pn]]$cells,
          markers      = .split_panels[[.pn]]$markers,
          feature_cols = .split_panels[[.pn]]$markers,
          panel_label  = if (.mp) .pn else "",
          # The clinical variables and the donor map travel with the rest, so
          # each visit's figures can refit the associations on that visit's
          # samples instead of showing a cohort-level fit beside one visit's
          # data. Both may be NULL; the split checks.
          clin         = if (exists("clin", inherits = FALSE)) clin else NULL,
          patient_of   = if (exists(".pat_of", inherits = FALSE)) .pat_of else NULL,
          colors       = fcs_colors(),
          scale_label  = .scale_lab),
          opt$outdir)
      }
    })
  }

  # ---- run report ------------------------------------------------------------
  # Written last so it can index everything the run actually produced, and
  # written by default because the reading order is the part of this package a
  # directory listing cannot convey.
  # Files are written into <outdir>/<NN_step>/<format>/ as they are made
  # (out_file()); any still written by its flat name is moved now, before the
  # report links the files, and named in the log.
  .ext_ok("output folder layout", {
    .mv <- organise_outputs(opt$outdir, since = .run_started - 1)
    if (length(.mv))
      log_msg("NOTE layout: moved ", length(.mv), " file(s) written outside their ",
              "step folder: ", paste(utils::head(.mv, 10), collapse = ", "),
              if (length(.mv) > 10) ", ..." else "")
  })
  if (!isTRUE(opt$no_report)) {
    .ext_ok("run report", {
      write_run_report(opt$outdir, opt = opt, verdicts = verdicts)
    })
  }

  # ---- session state --------------------------------------------------------
  if (!isTRUE(opt$no_session)) {
    log_step("STEP 8 - saving session state")
    state <- list(reads = reads, gates = gates, verdicts = verdicts,
                  panels = fpr, cofactors = cofactors, populations = pops,
                  embeddings = embeddings, patients = patients,
                  tables = list(gate_counts = gate_counts, staining_qc = qc,
                                frequencies = freq, mfi = mfi,
                                thresholds = do.call(rbind, thr_rows),
                                unavailable = unav),
                  recon = recon, options = opt, spec = spec, blocks = blocks)
    save_session(out_file(opt$outdir, "session_state.RData"), state,
                 keep_exprs = isTRUE(opt$keep_exprs))
  }

  log_step("DONE - outputs in ", normalizePath(opt$outdir))
  log_msg("INSPECT 02_gating/png/recon_diagnostics.png AND 02_gating/png/gating_qc.png ",
          "BEFORE using any numbers.")
  # Flips the on.exit manifest writer from "failed" to "completed". Set here, at
  # the last statement, so it can only be TRUE if everything above actually ran.
  .finished_ok <- TRUE
  # --fail-on-drift raises AFTER the run is marked completed, because it is not a
  # run failure: every output was produced and every one of them is on disk. It
  # is a verdict about whether this cohort is comparable to the baseline, raised
  # as an error only so a scheduled job can act on it.
  if (isTRUE(opt$fail_on_drift) && isTRUE(.drift_failed))
    stop("specification conformance failed against ", opt$baseline,
         ": see specification_conformance.csv. Every output was written; ",
         "this is --fail-on-drift reporting the verdict as an exit code.",
         call. = FALSE)
  invisible(TRUE)
}

