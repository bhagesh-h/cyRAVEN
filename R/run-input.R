# Steps that read the settings, the sample sheet and the FCS files.
# They are called in the order that pipeline.R gives; see run-state.R.

# The sample id that the sample sheet gives to a file, or NULL.
sample_id_for <- function(f, smap) {
    sid <- if (!is.null(smap)) {
        row <- smap[smap$file == basename(f), ]
        (row$sample_id %||% row$well %||% NA)[1]
    } else {
        NA
    }
    if (is.na(sid) || !nzchar(as.character(sid))) NULL else sid
}

# The function that reads one FCS file with the options of this run: markers
# resolved, margin events removed and the spillover matrix applied.
file_reader <- function(opt, smap, ignore_ch, ext_spill, named_markers) {
    force(opt)
    force(smap)
    force(ignore_ch)
    force(ext_spill)
    force(named_markers)
    function(f, external = ext_spill) {
        rd <- read_fcs_resolved(
            f,
            sample_id = sample_id_for(f, smap),
            max_events = opt$max_events_per_file %||% 0L,
            ignore_channels = ignore_ch,
            # a viability metal often has no label to find it by
            keep_af = c(
                named_markers,
                if (is_mass_run(opt)) opt$viability_marker
            ),
            margins = if (isTRUE(opt$keep_margin_events)) "cap" else "remove",
            platform = opt$platform %||% "fluorescence"
        )
        rd$exprs <- maybe_compensate(
            rd$exprs,
            rd$keywords,
            external = external,
            platform = rd$platform
        )
        rd$compensation <- attr(rd$exprs, "compensation") %||% NA_character_
        rd$spillover <- attr(rd$exprs, "spillover")
        attr(rd$exprs, "compensation") <- attr(rd$exprs, "spillover") <- NULL
        # the removed events get the matrix the kept ones got
        if (
            !is.null(rd$margin_removed) &&
                startsWith(rd$compensation %||% "", "compensated") &&
                !is.null(rd$spillover) &&
                all(colnames(rd$spillover) %in% colnames(rd$margin_removed))
        ) {
            .cn <- colnames(rd$spillover)
            rd$margin_removed[, .cn] <- as.matrix(rd$margin_removed[, .cn]) %*%
                solve(rd$spillover)
        }
        rd$path <- f
        if (length(rd$af_cols)) {
            rd$af <- rd$exprs[, unlist(rd$af_cols), drop = FALSE]
            colnames(rd$af) <- names(rd$af_cols)
        }
        rd$lower_limit <- lower_limit_outliers(rd$exprs, unname(rd$marker_cols))
        rd
    }
}

# Options that cannot work stop the run before any file is read.
#
# Asked-for methods that cannot run stop the run here, before any file is
# read. --peacoqc changes every count, so continuing without it would report
# uncleaned numbers from a run that asked for cleaned ones.
check_run_options <- function(opt) {
    if (isTRUE(opt$peacoqc) && !requireNamespace("PeacoQC", quietly = TRUE)) {
        stop(
            "--peacoqc needs the Bioconductor package PeacoQC (installed in ",
            "the cyRAVEN image)",
            call. = FALSE
        )
    }
    if (isTRUE(opt$edger) && !requireNamespace("edgeR", quietly = TRUE)) {
        stop(
            "--edger needs the Bioconductor package edgeR (installed in the ",
            "cyRAVEN image)",
            call. = FALSE
        )
    }
    # Options with a fixed set of values are checked here, so that a wrong
    # spelling stops the run and does not select the default.
    for (.ch in list(
        list("subsample", c("uniform", "rare")),
        list("p_adjust_display", c("raw", "BH")),
        list("transform", c("arcsinh", "logicle", "none")),
        list("platform", c("fluorescence", "mass")),
        list("overlap_label", c("ambiguous", "conditions")),
        list("filtered_values", c("stored", "compensated"))
    )) {
        .v <- opt[[.ch[[1]], exact = TRUE]]
        if (!is.null(.v) && !.v %in% .ch[[2]]) {
            stop(
                "--",
                gsub("_", "-", .ch[[1]]),
                " must be one of ",
                paste(.ch[[2]], collapse = ", "),
                "; got '",
                .v,
                "'",
                call. = FALSE
            )
        }
    }
    if (isTRUE(opt$compute_spillover)) {
        if (is.null(opt[["single_stains", exact = TRUE]])) {
            stop(
                "--compute-spillover needs the single-stain controls: ",
                "--single-stains <directory>",
                call. = FALSE
            )
        }
        if (!is.null(opt[["spillover", exact = TRUE]])) {
            stop(
                "--compute-spillover and --spillover both say which matrix to ",
                "use; give one",
                call. = FALSE
            )
        }
        if (!requireNamespace("MASS", quietly = TRUE)) {
            stop(
                "--compute-spillover needs the R package MASS (installed in ",
                "the cyRAVEN image)",
                call. = FALSE
            )
        }
    }
    invisible(NULL)
}

# The settings of the config file, with the defaults of a section left out.
#
# `parent:` keys are resolved here, once, so every later step sees each
# population's complete conditions, and the cuts a child places within its
# parent are derived per sample at scoring. See resolve_population_parents().
read_config_settings <- function(opt, cfg) {
    spec <- resolve_population_parents(
        cfg$populations %||% default_population_spec()
    )
    # The built-in specification transcribes one laboratory's gating document,
    # and its myeloid entries are sets defined by marker, not the monocyte
    # subsets of the consensus nomenclature (Ziegler-Heitbrock et al. 2010):
    # "CD16 pos" holds NK cells and neutrophils as well as monocytes, and
    # intermediate monocytes are CD14-high, not CD14-intermediate. Said every
    # time it is used, because a run without --config gets it silently
    # otherwise.
    if (is.null(cfg$populations)) {
        log_msg(
            "NOTE no --config: scoring the built-in population specification, ",
            "a transcription of one lab's gating document. Its CD14/CD16 ",
            "populations are marker-defined sets, not the classical, ",
            "intermediate and non-classical monocytes; for those, and for a ",
            "consensus panel, pass --config ",
            "system.file('config', 'config_cohorts.yaml', package = 'cyRAVEN')"
        )
    }
    blocks <- cfg$functional_blocks %||% default_functional_blocks()
    # Unlike `blocks`, no built-in default: a ratio hardcoded to population
    # names from one study's panel would be silently wrong (or absent) on
    # another, so this is opt-in per config (see compute_population_ratios()).
    ratios <- cfg$ratios %||% list()
    cfg_thr <- cfg$thresholds %||% list()
    # Manual corrections per sample and marker. cfg_thr applies one value to
    # every sample; see resolve_threshold(). `ovr_applied` collects the entries
    # that matched, so that entries for other samples can be reported.
    cfg_ovr <- cfg$sample_overrides %||% list()
    ovr_applied <- character(0)
    # Fluorescence-minus-one controls, declared through the sample map rather
    # than the config because which tube is a control is a property of the
    # acquisition. Both are absent on a run that declares none, and nothing
    # below changes.
    fmo_map <- NULL
    fmo_group <- NULL
    fmo_used <- list()
    ctrl_refused <- list()
    # Every fig_*() call below defaults to `colors = fcs_colors()`, resolved as
    # a default argument at call time, setting the package's palette here is
    # what makes a --config `colors:` override reach every figure with no other
    # change. See default_colors() for the full key list.
    set_fcs_colors(cfg$colors)
    # Anchors the study colours (green = reference) for every discrete scale.
    set_reference_group(opt$reference_group)
    min_cd45 <- cfg$gating$staining_qc$min_cd45_pct_of_live %||%
        opt$min_cd45_pct
    # No published minimum exists, so the share is reported and judged only
    # against one the assay declares.
    min_live <- as.numeric(
        cfg$gating$staining_qc$min_live_pct_of_singlets %||%
            opt[["min_live_pct", exact = TRUE]] %||%
            NA_real_
    )
    mad_k <- cfg$gating$singlet_band$mad_k %||% opt$singlet_mad_k
    list(
        spec = spec,
        blocks = blocks,
        ratios = ratios,
        cfg_thr = cfg_thr,
        cfg_ovr = cfg_ovr,
        ovr_applied = ovr_applied,
        fmo_map = fmo_map,
        fmo_group = fmo_group,
        fmo_used = fmo_used,
        ctrl_refused = ctrl_refused,
        min_cd45 = min_cd45,
        min_live = min_live,
        mad_k = mad_k
    )
}

# The sample sheet of --samples, and the options that the config sets.
#
# `sheet` is non-NULL only on the unified route. Its three components are the
# same structures the separate loaders return, so every later step reads
# one of them without knowing which route supplied it.
read_run_sheet <- function(opt, fcs, cfg) {
    sheet <- NULL
    if (!is.null(opt[["samples", exact = TRUE]])) {
        clash <- c(
            "--sample-map" = !is.null(opt$sample_map),
            "--patient-table" = !is.null(opt$patient_table),
            "--absolute-counts" = !is.null(opt[[
                "absolute_counts",
                exact = TRUE
            ]])
        )
        if (any(clash)) {
            stop(
                "--samples supersedes ",
                paste(names(clash)[clash], collapse = ", "),
                " and cannot be combined with ",
                if (sum(clash) > 1L) "them" else "it",
                ".\n  The sheet carries the same facts in one file; two ",
                "sources of ",
                "truth for one fact is what this format removes.",
                call. = FALSE
            )
        }
        log_step("STEP 0b - reading the sample sheet")
        .refd_sheet <- if (!is.null(opt$reference_date)) {
            rr <- as.Date(opt$reference_date, format = "%Y-%m-%d")
            if (is.na(rr)) {
                stop(
                    "--reference-date must be YYYY-MM-DD, got: ",
                    opt$reference_date,
                    call. = FALSE
                )
            }
            rr
        } else {
            Sys.Date()
        }
        sheet <- read_samplesheet(
            opt$samples,
            fcs,
            column_map = cfg$metadata$column_map %||% default_column_map(),
            value_map = cfg$metadata$value_translations %||%
                default_value_map(),
            reference_date = .refd_sheet,
            count_unit = cfg$samples$count_unit %||% "cells/uL"
        )
        # The YAML may name which study column plays which role, so that the
        # pair of files specifies a run without further flags. An explicit flag
        # still wins: a config is a study's standing choice, a flag is this
        # run's.
        for (r in c("group_column", "batch_column", "tissue_column")) {
            v <- cfg$samples[[r]]
            if (!is.null(v) && is.null(opt[[r]])) {
                opt[[r]] <- v
                log_msg(
                    "  ",
                    sub("_", "-", paste0("--", r)),
                    " ",
                    v,
                    " (from the config)"
                )
            }
        }
        # clinical_columns is a LIST in the YAML and a comma-separated string on
        # the command line, so it is collapsed to one form here rather than
        # handled twice downstream.
        if (
            is.null(opt[["clinical_columns", exact = TRUE]]) &&
                !is.null(cfg$samples[["clinical_columns"]])
        ) {
            opt$clinical_columns <- paste(
                unlist(cfg$samples[["clinical_columns"]]),
                collapse = ","
            )
            log_msg(
                "  --clinical-columns ",
                opt$clinical_columns,
                " (from the config)"
            )
        }
    }
    list(sheet = sheet, opt = opt)
}

# Which control tube is the reference for which marker.
read_control_map <- function(smap, fmo_map, fmo_group) {
    if (!is.null(smap)) {
        fmo_map <- parse_fmo_map(smap)
        if (!is.null(fmo_map)) {
            .sid <- smap$sample_id %||% smap$well %||% smap$file
            fmo_group <- if ("control_group" %in% names(smap)) {
                setNames(
                    trimws(as.character(smap$control_group)),
                    as.character(.sid)
                )
            } else {
                NULL
            }
            log_msg(
                "reference control(s) declared for ",
                length(unique(fmo_map$marker)),
                " marker(s) across ",
                length(unique(fmo_map$sample_id)),
                " file(s): ",
                paste(
                    utils::head(sort(unique(fmo_map$marker)), 8),
                    collapse = ", "
                ),
                if (length(unique(fmo_map$marker)) > 8) ", ..." else ""
            )
            # Say which kind they are. A tube missing several reagents at once
            # is not the control the FMO literature describes: the reagents it
            # also leaves out are not spilling into the channel either, so its
            # negative is narrower than a true FMO's and the cut it anchors is
            # permissive. The run uses it regardless, because it is still a far
            # better reference than a quantile of the parent, and records it as
            # `fmm_q995` so the reader can see which thresholds rest on it.
            .mm <- unique(fmo_map$sample_id[
                fmo_map$control_kind == "minus_multiple"
            ])
            for (.f in .mm) {
                .n <- sum(fmo_map$sample_id == .f)
                log_msg(
                    "  NOTE ",
                    .f,
                    " leaves out ",
                    .n,
                    " reagents at once, so it is fluorescence-minus-multiple ",
                    "rather than minus-one. Its negative carries no spreading ",
                    "from the other ",
                    .n - 1L,
                    ", which makes it narrower than a true FMO and the cuts ",
                    "it anchors permissive. Recorded as fmm_q995 in ",
                    "thresholds_used.csv."
                )
            }
        }
    }
    list(fmo_map = fmo_map, fmo_group = fmo_group)
}

# The spillover matrix to apply in place of the one in the files, or NULL.
#
# A spillover matrix supplied on the command line replaces every file's own.
# Read once, before any file, so a malformed matrix stops the run here.
# --compute-spillover computes one first and hands it on as --spillover, so
# everything that reads the files again (--explore, the exports) uses it too.
spillover_to_apply <- function(opt, fcs, ignore_ch) {
    .computed <- isTRUE(opt[["compute_spillover", exact = TRUE]])
    if (.computed) {
        opt$spillover <- run_compute_spillover(opt, fcs, ignore_ch)
    }
    ext_spill <- read_spillover_file(
        opt[["spillover", exact = TRUE]],
        opt$platform %||% "fluorescence"
    )
    if (.computed) {
        attr(
            ext_spill,
            "origin"
        ) <- "matrix from single stains (--compute-spillover)"
    }
    if (!is.null(ext_spill)) {
        log_msg(
            "compensating every file with the ",
            if (.computed) "computed" else "supplied",
            " spillover matrix (",
            ncol(ext_spill),
            " detectors) in place of its own $SPILLOVER"
        )
    }
    list(opt = opt, ext_spill = ext_spill)
}

# Reads the FCS files, several at a time with --read-threads.
#
# Reading the files, optionally in parallel. The files are independent, and
# reading is the slowest step of a large cohort. Everything after it is
# sequential, because cofactors, thresholds and the embedding are derived
# across samples and use one random stream.
#
# The workers are forked, so a matrix is not copied twice as with a socket
# cluster. On Windows the files are read one after another, with a note.
read_all_files <- function(opt, fcs, read_one) {
    n_threads <- suppressWarnings(as.integer(opt$read_threads %||% 1L))
    if (is.na(n_threads) || n_threads < 1L) {
        n_threads <- 1L
    }
    n_threads <- min(n_threads, length(fcs))
    if (n_threads > 1L && .Platform$OS.type != "unix") {
        log_msg(
            "--read-threads ",
            n_threads,
            " ignored: forking needs a Unix host, reading sequentially"
        )
        n_threads <- 1L
    }

    if (n_threads > 1L) {
        log_msg(
            "reading ",
            length(fcs),
            " file(s) on ",
            n_threads,
            " thread(s). Peak memory scales with the thread count."
        )
        reads <- parallel::mclapply(
            fcs,
            read_one,
            mc.cores = n_threads,
            mc.preschedule = FALSE
        )
        bad <- vapply(
            reads,
            function(r) inherits(r, "try-error") || is.null(r$sample_id),
            logical(1)
        )
        if (any(bad)) {
            stop(
                "parallel read failed for ",
                sum(bad),
                " file(s): ",
                paste(basename(fcs[bad]), collapse = ", "),
                ". Re-run with --threads 1 for the actual error."
            )
        }
        names(reads) <- vapply(reads, `[[`, "", "sample_id")
        for (rd in reads) {
            log_msg(
                "  ",
                basename(rd$file),
                ": ",
                rd$n_events,
                " events",
                if (isTRUE(rd$subsampled)) {
                    paste0(
                        " (evenly sampled from ",
                        rd$n_events_file,
                        " in file)"
                    )
                } else {
                    ""
                },
                ", ",
                length(rd$marker_cols),
                " markers, sample_id '",
                rd$sample_id,
                "'"
            )
        }
    } else {
        reads <- list()
        for (f in fcs) {
            log_msg(
                "reading ",
                basename(f),
                " (",
                round(file.size(f) / 1e6),
                " MB)"
            )
            rd <- read_one(f)
            log_msg(
                "  ",
                rd$n_events,
                " events",
                if (isTRUE(rd$subsampled)) {
                    paste0(
                        " (evenly sampled from ",
                        rd$n_events_file,
                        " in file)"
                    )
                } else {
                    ""
                },
                ", ",
                length(rd$marker_cols),
                " markers, sample_id '",
                rd$sample_id,
                "'"
            )
            reads[[length(reads) + 1L]] <- rd
        }
    }
    reads
}

# Names the files by sample id and stops when the sheet gives one id twice.
unique_sample_ids <- function(smap, reads) {
    .af_set <- unique(unlist(
        lapply(reads, function(r) {
            setdiff(names(r$af_cols), names(r$marker_cols))
        }),
        use.names = FALSE
    ))
    if (length(.af_set)) {
        log_msg(
            "autofluorescence channel(s) set aside, not markers: ",
            paste(sort(.af_set), collapse = ", "),
            " (in ",
            sum(vapply(reads, function(r) length(r$af_cols) > 0L, logical(1))),
            " of ",
            length(reads),
            " file(s); see autofluorescence_qc.csv)"
        )
    }
    # One sample id per file. The reads are keyed by sample_id, and a second
    # file with the same id would replace the first. Two files with one id in
    # the sheet stop the run. Ids derived without a sheet ($WELLID, $SRC, a
    # prefix such as "B01") are replaced by the file name where they clash.
    .ids <- vapply(reads, `[[`, "", "sample_id")
    if (anyDuplicated(.ids)) {
        .from_sheet <- vapply(
            reads,
            function(r) !is.null(sample_id_for(r$file, smap)),
            logical(1)
        )
        .clash <- .ids %in% .ids[duplicated(.ids)]
        if (any(.clash & .from_sheet)) {
            stop(
                "the sample sheet gives the same sample_id to more than one ",
                "file: ",
                paste(unique(.ids[.clash & .from_sheet]), collapse = ", "),
                ". Each acquisition needs its own sample_id.",
                call. = FALSE
            )
        }
        .stem <- sub(
            "\\.fcs$",
            "",
            vapply(reads, function(r) basename(r$file), ""),
            ignore.case = TRUE
        )
        log_msg(
            "  NOTE ",
            sum(.clash),
            " file(s) derived the same sample_id (",
            paste(utils::head(unique(.ids[.clash]), 5), collapse = ", "),
            "); their file names are used instead"
        )
        .ids[.clash] <- make.unique(.stem[.clash])
        for (.i in which(.clash)) {
            reads[[.i]]$sample_id <- .ids[.i]
        }
    }
    names(reads) <- .ids
    reads
}

# Writes what reading changed in each file.
#
# Saturated events removed (or capped under --keep-margin-events), values
# above a declared range that is too low counted and kept, log channels
# linearised, and the compensation actually applied. Written for every run,
# because each of these changes the events every later number is computed
# from, and none of them is visible in the files themselves.
write_read_qc <- function(opt, reads) {
    .rq <- do.call(
        rbind,
        lapply(reads, function(r) {
            mg <- r$margin %||% list()
            sc <- r$channel_scale
            data.frame(
                sample_id = r$sample_id,
                file = basename(r$file %||% NA_character_),
                events_kept = r$n_events,
                margin_events = mg$n_at_margin %||% 0L,
                margin_removed = mg$n %||% 0L,
                # saturated in scatter only: kept, see read_fcs_resolved()
                scatter_saturated_kept = mg$n_scatter_kept %||% 0L,
                pct_margin = round(
                    100 *
                        (mg$n_at_margin %||% 0L) /
                        max(1L, r$n_events + (mg$n %||% 0L)),
                    4
                ),
                margin_channels = paste(
                    sprintf("%s %d", names(mg$by_channel), mg$by_channel),
                    collapse = "; "
                ),
                # Not saturated: values spread on above a declared range that is
                # too low, kept as measured (capped under --keep-margin-events).
                above_declared_range = mg$n_above_range %||% 0L,
                pct_above_declared_range = round(
                    100 *
                        (mg$n_above_range %||% 0L) /
                        max(1L, r$n_events + (mg$n %||% 0L)),
                    4
                ),
                above_range_channels = paste(
                    sprintf("%s %d", names(mg$above_range), mg$above_range),
                    collapse = "; "
                ),
                # counted, not removed: see lower_limit_outliers()
                below_lower_limit = attr(r$lower_limit, "events") %||% 0L,
                lower_limit_channels = paste(
                    sprintf("%s %d", names(r$lower_limit), r$lower_limit),
                    collapse = "; "
                ),
                linearised_channels = if (is.null(sc)) {
                    ""
                } else {
                    paste(
                        sc$channel[sc$stored == "log, linearised"],
                        collapse = "; "
                    )
                },
                range_not_used = if (is.null(sc)) {
                    ""
                } else {
                    paste(
                        sc$channel[
                            sc$stored ==
                                "log declared on floats, used as stored"
                        ],
                        collapse = "; "
                    )
                },
                compensation = r$compensation %||% NA_character_,
                stringsAsFactors = FALSE
            )
        })
    )
    if (!is.null(.rq) && nrow(.rq)) {
        write.csv(
            .rq,
            out_file(opt$outdir, "margin_events.csv"),
            row.names = FALSE
        )
        log_msg(
            "wrote margin_events.csv (",
            sum(.rq$margin_events),
            " saturated event(s) across ",
            sum(.rq$margin_events > 0),
            " of ",
            nrow(.rq),
            " file(s), ",
            sum(.rq$margin_removed),
            if (isTRUE(opt$keep_margin_events)) " capped" else " removed",
            ", ",
            sum(.rq$scatter_saturated_kept),
            " saturated in scatter only and kept; ",
            sum(.rq$above_declared_range),
            " event(s) above a declared range ",
            if (isTRUE(opt$keep_margin_events)) "capped" else "kept",
            ")"
        )
    }
    invisible(NULL)
}

# The compensation of each file, and the panels that the files form.
find_panels <- function(opt, reads) {
    comp_state <- compensation_status(reads)
    sepw <- separation_word(comp_state$method) # the word the figures use
    if (!is.null(comp_state)) {
        write.csv(
            comp_state,
            out_file(opt$outdir, "compensation_status.csv"),
            row.names = FALSE
        )
        .cst_n <- table(comp_state$status)
        log_msg(
            "wrote compensation_status.csv (",
            paste(.cst_n, names(.cst_n), collapse = ", "),
            ")"
        )
        if (length(.cst_n) > 1L) {
            log_msg(
                "  WARNING the files do not share one compensation status; a ",
                "population compared across them may differ for that reason ",
                "alone"
            )
        }
        .cst_long <- which.max(comp_state$matrix_n_dates)
        if (length(.cst_long) && comp_state$matrix_n_dates[.cst_long] > 1L) {
            log_msg(
                "  NOTE one spillover matrix was used on ",
                comp_state$matrix_n_dates[.cst_long],
                " acquisition dates over ",
                comp_state$matrix_span_days[.cst_long],
                " days; residual_spillover_pairs.csv shows whether it still ",
                "fits"
            )
        }
        if (any(nzchar(comp_state$flags))) {
            log_msg(
                "  NOTE ",
                sum(nzchar(comp_state$flags)),
                " file(s) with a matrix to check: ",
                paste(
                    unique(unlist(strsplit(
                        comp_state$flags[nzchar(comp_state$flags)],
                        "; "
                    ))),
                    collapse = "; "
                )
            )
        }
    }
    .opt_mk <- if (!is.null(opt$panel_optional_markers)) {
        trimws(strsplit(opt$panel_optional_markers, ",")[[1]])
    } else {
        character(0)
    }
    if (length(.opt_mk)) {
        log_msg(
            "  panel fingerprint ignores: ",
            paste(.opt_mk, collapse = ", "),
            " (scored where present, UNAVAILABLE where absent)"
        )
    }
    fpr <- fingerprint_panels(reads, optional = .opt_mk)
    list(comp_state = comp_state, sepw = sepw, fpr = fpr)
}

# Puts the intensities on the scale of the calibration beads.
#
# Applied before any cofactor or threshold is derived, because the point
# is to change the units everything downstream is expressed in. Applying it
# later would leave the thresholds on one scale and the medians on another.
calibrate_to_beads <- function(opt, reads) {
    if (!is.null(opt$calibration_beads)) {
        .cal <- tryCatch(
            {
                if (is.null(opt$calibration_values)) {
                    stop(
                        "--calibration-beads needs --calibration-values",
                        call. = FALSE
                    )
                }
                bd <- read_fcs_resolved(opt$calibration_beads)
                av <- read.csv(
                    opt$calibration_values,
                    stringsAsFactors = FALSE,
                    check.names = FALSE
                )
                fit_bead_calibration(
                    bd$exprs,
                    bd$marker_cols,
                    av,
                    min_r2 = opt$calibration_min_r2 %||% 0.98,
                    channel_names = bd$channel_names
                )
            },
            error = function(e) {
                log_msg(
                    "WARNING bead calibration failed: ",
                    conditionMessage(e),
                    ". The run continues in instrument units"
                )
                NULL
            }
        )
        if (!is.null(.cal)) {
            write.csv(
                .cal,
                out_file(opt$outdir, "calibration.csv"),
                row.names = FALSE
            )
            .nok <- sum(grepl("^calibrated", .cal$verdict))
            log_msg(
                "wrote calibration.csv (",
                .nok,
                " of ",
                nrow(.cal),
                " channel(s) converted to the assigned units)"
            )
            if (.nok < nrow(.cal)) {
                log_msg(
                    "  NOTE ",
                    nrow(.cal) - .nok,
                    " channel(s) were NOT converted and remain in instrument ",
                    "units. Intensities from calibrated and uncalibrated ",
                    "channels are not on the same scale and must not be ",
                    "compared. See the verdict column"
                )
            }
            if (.nok) {
                for (s in names(reads)) {
                    ap <- apply_bead_calibration(
                        reads[[s]]$exprs,
                        reads[[s]]$marker_cols,
                        .cal,
                        channel_names = reads[[s]]$channel_names
                    )
                    reads[[s]]$exprs <- ap$exprs
                }
                log_msg(
                    "  applied to ",
                    length(reads),
                    " sample(s); every intensity ",
                    "below is in the assigned units, not channel units"
                )
            }
        }
    }
    reads
}
