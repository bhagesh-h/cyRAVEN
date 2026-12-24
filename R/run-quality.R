# Steps that check and clean the events of each file, and the run without a
# config. They are called in the order that pipeline.R gives; see run-state.R.

# The detector settings of each file.
#
# Detector settings across files, and between samples and their controls.
write_detector_settings <- function(opt, smap, reads) {
    .ds <- tryCatch(
        detector_settings(reads, controls = declared_controls(smap)),
        error = function(e) NULL
    )
    if (!is.null(.ds$table)) {
        write.csv(
            .ds$table,
            out_file(opt$outdir, "detector_settings.csv"),
            row.names = FALSE
        )
        for (.n in .ds$notes) {
            log_msg("  ", .n)
        }
    }
    invisible(NULL)
}

# Controls recorded on beads cannot be a reference for cells.
#
# Beads or cells: a control that is a bead tube sets cuts at bead background.
find_bead_controls <- function(opt, fmo_map, ctrl_refused, smap, reads) {
    bead_controls <- character(0)
    core <- NULL
    if (!is_mass_run(opt)) {
        core <- tryCatch(
            scatter_core_table(reads, controls = declared_controls(smap)),
            error = function(e) NULL
        )
        if (!is.null(core)) {
            write.csv(
                core,
                out_file(opt$outdir, "scatter_core.csv"),
                row.names = FALSE
            )
            .bl <- core$sample_id[core$bead_like]
            if (length(.bl)) {
                log_msg(
                    "  WARNING ",
                    length(.bl),
                    " file(s) have a scatter core more than ten times ",
                    "tighter than the samples' median, as beads do: ",
                    paste(utils::head(.bl, 6), collapse = ", ")
                )
            }
            bead_controls <- intersect(.bl, declared_controls(smap))
            if (length(bead_controls) && !isTRUE(opt$allow_bead_controls)) {
                log_msg(
                    "  control(s) ",
                    paste(bead_controls, collapse = ", "),
                    " look like beads and are NOT used to set cuts ",
                    "(--allow-bead-controls to use them anyway)"
                )
                if (!is.null(fmo_map)) {
                    fmo_map <- fmo_map[
                        !fmo_map$sample_id %in% bead_controls,
                        ,
                        drop = FALSE
                    ]
                }
                for (.b in bead_controls) {
                    ctrl_refused[[length(ctrl_refused) + 1L]] <- data.frame(
                        sample_id = NA_character_,
                        marker = NA_character_,
                        control = .b,
                        reason = "scatter core as tight as beads (scatter_core.csv)",
                        stringsAsFactors = FALSE
                    )
                }
            } else {
                bead_controls <- character(0)
            }
        }
    }
    list(
        bead_controls = bead_controls,
        core = core,
        fmo_map = fmo_map,
        ctrl_refused = ctrl_refused
    )
}

# Signal over time in each file.
#
# Checked before any threshold is derived, because this is the last point at
# which events can be excluded: every later cofactor, threshold and frequency is
# computed from the events that remain. The report is always written; events are
# removed only on request.
check_acquisition <- function(opt, reads) {
    acq_qc <- NULL
    # What removed events before gating, if anything did; the MIFlowCyt record
    # states it.
    removal <- NULL
    if (!isTRUE(opt$no_acquisition_qc)) {
        log_step("STEP 1b - acquisition-time stability")
        acq_qc <- tryCatch(
            run_acquisition_qc(
                reads,
                n_bins = opt$acquisition_bins %||% 40L,
                mad_k = opt$acquisition_mad_k %||% 5
            ),
            error = function(e) {
                log_msg(
                    "  WARNING acquisition QC failed: ",
                    conditionMessage(e),
                    ", every other output is unaffected"
                )
                NULL
            }
        )
        if (!is.null(acq_qc)) {
            write.csv(
                acq_qc$summary,
                out_file(opt$outdir, "acquisition_qc.csv"),
                row.names = FALSE
            )
            n_un <- sum(
                acq_qc$summary$verdict %in% c("unstable", "unstable, minor")
            )
            log_msg(
                "wrote acquisition_qc.csv (",
                n_un,
                " of ",
                nrow(acq_qc$summary),
                " sample(s) carry a flagged interval)"
            )
            if (!is.null(acq_qc$bins)) {
                write.csv(
                    acq_qc$bins,
                    out_file(opt$outdir, "acquisition_qc_bins.csv"),
                    row.names = FALSE
                )
            }
            # The figure is drawn later, with the other figures (step 7c). Drawn
            # here it changed the rendering of later figures through the state
            # of ggplot2 and grid; the tables were identical.
            if (any(acq_qc$summary$verdict == "no Time channel")) {
                log_msg(
                    "  NOTE ",
                    sum(acq_qc$summary$verdict == "no Time channel"),
                    " file(s) carry no Time channel, so acquisition stability ",
                    "cannot be assessed for them"
                )
            }

            # Removal, when asked for. Done by rewriting the event matrix, so
            # every stage below sees the cleaned file and nothing needs to know
            # this happened. The counts change, which is exactly why it is
            # opt-in.
            if (isTRUE(opt$drop_unstable_events) && !isTRUE(opt$peacoqc)) {
                n_drop <- 0L
                n_files <- 0L
                for (s in names(acq_qc$flagged)) {
                    fl <- acq_qc$flagged[[s]]
                    if (
                        is.null(fl) ||
                            !any(fl) ||
                            length(fl) != nrow(reads[[s]]$exprs)
                    ) {
                        next
                    }
                    reads[[s]]$exprs <- reads[[s]]$exprs[!fl, , drop = FALSE]
                    if (!is.null(reads[[s]][["af"]])) {
                        reads[[s]][["af"]] <- reads[[s]][["af"]][
                            !fl,
                            ,
                            drop = FALSE
                        ]
                    }
                    if (!is.null(reads[[s]]$file_event)) {
                        reads[[s]]$file_event <- reads[[s]]$file_event[!fl]
                    }
                    if (!is.null(reads[[s]]$scatter_saturated)) {
                        reads[[s]]$scatter_saturated <- lapply(
                            reads[[s]]$scatter_saturated,
                            `[`,
                            !fl
                        )
                    }
                    reads[[s]]$n_events <- nrow(reads[[s]]$exprs)
                    n_drop <- n_drop + sum(fl)
                    n_files <- n_files + 1L
                }
                log_msg(
                    "--drop-unstable-events removed ",
                    n_drop,
                    " event(s) from ",
                    n_files,
                    " file(s). Every count, threshold and frequency below ",
                    "is computed on the remaining events, and the decision is ",
                    "recorded in the run manifest"
                )
                removal <- "drop_unstable_events"
            }
        }
        if (
            isTRUE(opt$drop_unstable_events) &&
                !isTRUE(opt$peacoqc) &&
                is.null(acq_qc)
        ) {
            log_msg(
                "  WARNING --drop-unstable-events: acquisition QC did not ",
                "run, so no events were removed"
            )
        }
    }
    list(acq_qc = acq_qc, removal = removal, reads = reads)
}

# Removes the events that PeacoQC flags.
#
# The validated alternative to removing the in-house detector's intervals:
# PeacoQC's flagged events are removed before any cofactor, threshold or
# frequency is derived. Run after check_acquisition(), so acquisition_qc.csv
# still describes the acquisition as it was. Replaces --drop-unstable-events
# when both are given.
clean_with_peacoqc <- function(opt, reads, removal) {
    if (isTRUE(opt$peacoqc)) {
        log_step("STEP 1c - PeacoQC")
        if (isTRUE(opt$drop_unstable_events)) {
            log_msg(
                "  --peacoqc given: its flagged events are removed instead of ",
                "the in-house detector's (--drop-unstable-events ignored)"
            )
        }
        .pq <- list()
        for (s in names(reads)) {
            r <- tryCatch(peacoqc_one(reads[[s]]), error = function(e) {
                log_msg("  WARNING PeacoQC on ", s, ": ", conditionMessage(e))
                NULL
            })
            if (is.null(r)) {
                next
            }
            n0 <- nrow(reads[[s]]$exprs)
            ok <- !is.null(r$good) && length(r$good) == n0
            if (ok) {
                reads[[s]]$exprs <- reads[[s]]$exprs[r$good, , drop = FALSE]
                if (!is.null(reads[[s]][["af"]])) {
                    reads[[s]][["af"]] <- reads[[s]][["af"]][
                        r$good,
                        ,
                        drop = FALSE
                    ]
                }
                if (!is.null(reads[[s]]$file_event)) {
                    reads[[s]]$file_event <- reads[[s]]$file_event[r$good]
                }
                if (!is.null(reads[[s]]$scatter_saturated)) {
                    reads[[s]]$scatter_saturated <- lapply(
                        reads[[s]]$scatter_saturated,
                        `[`,
                        r$good
                    )
                }
                reads[[s]]$n_events <- nrow(reads[[s]]$exprs)
            }
            .pq[[s]] <- data.frame(
                sample_id = s,
                events_before = n0,
                events_removed = if (ok) n0 - sum(r$good) else 0L,
                pct_removed = if (ok) round(r$pct_removed, 3) else NA_real_,
                pct_isolation_tree = round(r$pct_it, 3),
                pct_mad = round(r$pct_mad, 3),
                pct_consecutive = round(r$pct_consecutive, 3),
                note = if (ok) {
                    r$reason %||% NA_character_
                } else {
                    (r$reason %||% "no events removed")
                },
                stringsAsFactors = FALSE
            )
        }
        if (length(.pq)) {
            .pq <- do.call(rbind, .pq)
            write.csv(
                .pq,
                out_file(opt$outdir, "peacoqc_summary.csv"),
                row.names = FALSE
            )
            log_msg(
                "wrote peacoqc_summary.csv (",
                sum(.pq$events_removed),
                " event(s) removed across ",
                sum(.pq$events_removed > 0),
                " of ",
                nrow(.pq),
                " file(s); median ",
                round(stats::median(.pq$pct_removed, na.rm = TRUE), 2),
                "% per file). Every count, threshold and frequency below is ",
                "on the remaining events"
            )
            .big <- .pq[
                is.finite(.pq$pct_removed) & .pq$pct_removed > 30,
                ,
                drop = FALSE
            ]
            if (nrow(.big)) {
                log_msg(
                    "  NOTE PeacoQC removed more than 30% of ",
                    nrow(.big),
                    " file(s): ",
                    paste(.big$sample_id, collapse = ", "),
                    ". Look at those acquisitions"
                )
            }
            removal <- "peacoqc"
        } else {
            log_msg(
                "  WARNING --peacoqc: PeacoQC ran on no file, so no events ",
                "were removed"
            )
        }
    }
    list(reads = reads, removal = removal)
}

# Clusters the cells without a population list.
explore_without_config <- function(opt, fcs, sheet, smap, reads, fpr) {
    log_step("EXPLORE ONLY - unsupervised discovery, declared analysis skipped")
    tr_only <- list()
    for (p in fpr$panels) {
        # The transform asked for, as STEP 2 builds it; this path always built
        # arcsinh, so --transform logicle was ignored here without a word.
        if (identical(opt$transform %||% "arcsinh", "logicle")) {
            .lp <- derive_logicle_pooled(
                reads,
                transform_samples(p$samples, smap),
                m = opt$logicle_m %||% 4.5,
                seed = opt$seed %||% 42L
            )
            if (is.null(.lp)) {
                stop(
                    "panel '",
                    p$name,
                    "': no logicle parameters could be derived"
                )
            }
            tr_only[[p$name]] <- make_transform("logicle", logicle = .lp)
            next
        }
        cf <- opt[["cofactor", exact = TRUE]] %||%
            derive_cofactor_pooled(
                reads,
                transform_samples(p$samples, smap),
                cells = !isTRUE(opt$all_events_cofactor)
            )
        tr_only[[p$name]] <- make_transform(
            "arcsinh",
            cofactor = cf,
            per_marker = if (
                isTRUE(opt$per_marker_cofactor) &&
                    is.null(opt[["cofactor", exact = TRUE]])
            ) {
                attr(cf, "per_marker_negative")
            } else {
                NULL
            }
        )
    }

    # The grouping is resolved here as well, because this path returns before
    # step 6. The order is the same: the patient table first, then the sample
    # map.
    .ex_patients <- if (!is.null(sheet)) sheet$patients else NULL
    .ex_gcol <- opt$group_column %||% "cohort"
    .ex_group <- NULL
    if (
        !is.null(.ex_patients) &&
            .ex_gcol %in% names(.ex_patients) &&
            !is.null(smap) &&
            "patient_id" %in% names(smap)
    ) {
        .ex_group <- resolve_group_of(.ex_patients, smap, .ex_gcol)
    } else if (
        !is.null(smap) &&
            .ex_gcol %in% names(smap) &&
            "sample_id" %in% names(smap)
    ) {
        g <- as.character(smap[[.ex_gcol]])
        keep <- !is.na(g) & nzchar(g) & !is.na(smap$sample_id)
        if (any(keep)) .ex_group <- setNames(g[keep], smap$sample_id[keep])
    }
    if (!is.null(.ex_group)) {
        log_msg(
            "  group column '",
            .ex_gcol,
            "' -> ",
            length(unique(.ex_group)),
            " group(s) across ",
            length(.ex_group),
            " acquisition(s)"
        )
    } else if (!is.null(opt$group_column)) {
        log_msg(
            "  NOTE --group-column '",
            .ex_gcol,
            "' resolved to nothing; the ",
            "explore clusters will be described but not tested"
        )
    }

    # --total-counts. Loaded on this path too, because the compositional limit
    # it lifts applies to explore's clusters exactly as it applies to declared
    # populations, arguably more, since a cluster has no external definition
    # to fall back on.
    .ex_tc <- NULL
    if (!is.null(opt[["total_counts", exact = TRUE]])) {
        log_step("EXPLORE ONLY - external total cell counts")
        .ex_tc <- tryCatch(
            load_total_counts(
                opt[["total_counts", exact = TRUE]],
                smap,
                opt$outdir
            ),
            error = function(e) {
                log_msg(
                    "  WARNING --total-counts failed: ",
                    conditionMessage(e),
                    ". Every other output is unaffected."
                )
                NULL
            }
        )
        if (!is.null(.ex_tc)) {
            write.csv(
                .ex_tc,
                out_file(opt$outdir, "total_counts.csv"),
                row.names = FALSE
            )
        }
    }

    run_explore(
        reads,
        fpr,
        opt,
        opt$outdir,
        transforms = tr_only,
        group_of = ungroup_anchors(.ex_group, smap),
        donor_of = donors_of(smap),
        total_counts = .ex_tc,
        file_paths = fcs
    )
    # No manifest write here: the on.exit handler above already owns that file,
    # writes it to the right path, and flips it to "completed" off .finished_ok.
    # An explicit call duplicated it and passed the DIRECTORY where the function
    # wants the file path, which failed with "cannot open file: Is a directory".
    log_step("DONE - outputs in ", normalizePath(opt$outdir))
    invisible(NULL)
}
