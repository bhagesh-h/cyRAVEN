# Steps that write the tables of cuts, spillover, frequencies and intensities.
# They are called in the order that pipeline.R gives; see run-state.R.

# Positivity within each population, derived once and used by the MFI and the
# functional-marker tables. See within_population_cut().
# Returns the function that gives the cut of a sample, population and marker.
positivity_cuts <- function(opt, spec, cfg_thr, reads, fpr, transforms, pops) {
    force(opt)
    force(cfg_thr)
    force(reads)
    force(fpr)
    force(transforms)
    force(pops)
    .defm <- lapply(spec, function(dd) {
        expand_pair_markers(
            unique(c(
                setdiff(names(dd), c("any_of", "parent")),
                any_of_markers(dd[["any_of"]])
            )),
            spec
        )
    })
    .wcut <- list()
    function(s, nm, k) {
        key <- paste(s, nm, k, sep = "\r")
        if (!is.null(.wcut[[key]])) {
            return(.wcut[[key]])
        }
        P <- pops[[s]]
        sel <- P$scored$masks[[nm]]
        trs <- transforms[[fpr$assignment[[s]]]]
        # zero signal on this marker's scale; scatter used as a gate is log10
        # and strictly positive, so it has no floor (as the CD45+ cuts)
        is_mk <- k %in% names(reads[[s]]$marker_cols %||% list())
        out <- within_population_cut(
            P$tmat[sel, k],
            P$thresholds[[k]],
            defining = k %in% (.defm[[nm]] %||% character(0)),
            cd45_detail = P$details[[k]],
            resolve = function(x) {
                resolve_threshold(
                    k,
                    x,
                    adaptive = isTRUE(opt$adaptive_gates),
                    tail = cfg_tail(cfg_thr[[k]]),
                    floor = if (is_mk && !is.null(trs)) trs$fn(0, k) else -Inf
                )
            }
        )
        .wcut[[key]] <<- out
        out
    }
}

# The staining check of each sample.
write_staining_table <- function(opt, smap, reads, fpr, gates, verdicts) {
    gate_counts <- do.call(rbind, lapply(gates, `[[`, "counts"))
    write.csv(
        gate_counts,
        out_file(opt$outdir, "gate_counts.csv"),
        row.names = FALSE
    )
    unlink(out_file(opt$outdir, "gate_counts.partial.csv"))

    qc <- do.call(
        rbind,
        lapply(names(verdicts), function(s) {
            data.frame(
                sample_id = s,
                panel = fpr$assignment[[s]],
                file = reads[[s]]$file,
                n_events = reads[[s]]$n_events,
                pct_cd45_of_live = round(verdicts[[s]]$pct_cd45_of_live, 3),
                pct_live_of_singlets = round(
                    verdicts[[s]]$pct_live_of_singlets %||% NA_real_,
                    3
                ),
                pct_live_if_dominant_dead = round(
                    verdicts[[s]]$pct_live_if_dominant_dead %||%
                        NA_real_,
                    3
                ),
                verdict = verdicts[[s]]$verdict,
                qc_status = verdicts[[s]]$qc_status %||% NA,
                included = verdicts[[s]]$include,
                # Saturated events removed at reading, as a share of the events
                # read. Above 1% the scatter gate is drawn without the file's
                # largest or brightest events, so it is flagged here and not
                # only in the log.
                pct_margin_removed = {
                    .mg <- reads[[s]]$margin$n %||% 0L
                    round(
                        100 *
                            .mg /
                            max(1L, (reads[[s]]$n_events %||% 0L) + .mg),
                        3
                    )
                },
                margin_flag = {
                    .mg <- reads[[s]]$margin$n %||% 0L
                    100 * .mg / max(1L, (reads[[s]]$n_events %||% 0L) + .mg) > 1
                },
                stringsAsFactors = FALSE
            )
        })
    )
    # compared within a panel and a tissue: digests differ in viability
    .qt <- sample_tissues(
        smap,
        opt[["tissue_column", exact = TRUE]] %||% "tissue"
    )
    .qt <- if (!is.null(.qt)) unname(.qt[as.character(qc$sample_id)])
    qc$live_share_outlier <- live_share_outliers(
        qc$pct_live_of_singlets,
        qc$panel,
        .qt
    )
    for (i in which(qc$live_share_outlier %in% TRUE)) {
        .same <- qc$panel == qc$panel[i] &
            (if (is.null(.qt)) TRUE else (.qt %in% .qt[i]))
        log_msg(
            "WARNING ",
            qc$sample_id[i],
            ": ",
            round(qc$pct_live_of_singlets[i], 1),
            "% of singlets live, more than 15 points from the median of its ",
            "panel",
            if (!is.null(.qt) && !is.na(.qt[i])) {
                paste0(" and tissue (", .qt[i], ")")
            } else {
                ""
            },
            " (",
            round(
                stats::median(qc$pct_live_of_singlets[.same], na.rm = TRUE),
                1
            ),
            "%). Check the viability dye's plot: a dim mode of damaged cells ",
            "on the live side of the cut, or a real difference in viability"
        )
    }
    write.csv(qc, out_file(opt$outdir, "staining_qc.csv"), row.names = FALSE)
    list(gate_counts = gate_counts, qc = qc)
}

# Marks the cuts that differ from those of the other samples.
flag_scale_outliers <- function(
    opt,
    spec,
    smap,
    fpr,
    verdicts,
    scoped_rows,
    thr_all
) {
    if (!"panel" %in% names(thr_all)) {
        thr_all$panel <- unlist(
            fpr$assignment[thr_all$sample_id],
            use.names = FALSE
        )
    }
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
        tg <- cut_two_groups(stats::setNames(
            v[peer],
            thr_all$sample_id[idx][peer]
        ))
        if (!is.null(tg)) {
            .split_rows[[length(.split_rows) + 1L]] <- list(
                panel = thr_all$panel[idx[1]],
                marker = thr_all$marker[idx[1]],
                within = NA_character_,
                tg = tg,
                v = stats::setNames(v, thr_all$sample_id[idx])
            )
        }
    }
    # The cuts populations defined within a parent actually use: the same check.
    if (length(scoped_rows)) {
        .sr0 <- do.call(rbind, scoped_rows)
        if (!"panel" %in% names(.sr0)) {
            .sr0$panel <- unlist(
                fpr$assignment[.sr0$sample_id],
                use.names = FALSE
            )
        }
        .sr0 <- .sr0[!is_derived_key(.sr0$marker), , drop = FALSE]
        .sk <- paste(.sr0$panel, .sr0$marker, .sr0$within, sep = "\r")
        .sc_out <- list()
        for (key in unique(.sk)) {
            idx <- which(.sk == key)
            v <- .sr0$threshold[idx]
            peer <- !.sr0$sample_id[idx] %in% .ctl_ids &
                vapply(
                    .sr0$sample_id[idx],
                    function(s) {
                        identical(verdicts[[s]]$qc_status %||% "pass", "pass")
                    },
                    logical(1)
                )
            so <- cut_scale_outliers(v, peer)
            if (any(so$scale_outlier)) {
                .sc_out[[length(.sc_out) + 1L]] <- cbind(
                    .sr0[
                        idx[so$scale_outlier],
                        c("sample_id", "marker", "within", "threshold"),
                        drop = FALSE
                    ],
                    so[
                        so$scale_outlier,
                        c("peer_median", "robust_z", "n_peers")
                    ]
                )
            }
            tg <- cut_two_groups(stats::setNames(
                v[peer],
                .sr0$sample_id[idx][peer]
            ))
            if (!is.null(tg)) {
                .split_rows[[length(.split_rows) + 1L]] <- list(
                    panel = .sr0$panel[idx[1]],
                    marker = .sr0$marker[idx[1]],
                    within = .sr0$within[idx[1]],
                    tg = tg,
                    v = stats::setNames(v, .sr0$sample_id[idx])
                )
            }
        }
        if (length(.sc_out)) {
            .so <- do.call(rbind, .sc_out)
            log_msg(
                "WARNING ",
                nrow(.so),
                " cut(s) derived within a parent are inconsistent ",
                "with the same cut in the other samples of the panel:"
            )
            for (i in seq_len(min(nrow(.so), 12L))) {
                .pu <- populations_using_cut(spec, .so$marker[i], .so$within[i])
                log_msg(
                    "    ",
                    .so$sample_id[i],
                    " / ",
                    .so$marker[i],
                    " within ",
                    .so$within[i],
                    ": ",
                    round(.so$threshold[i], 2),
                    " vs median ",
                    .so$peer_median[i],
                    " of ",
                    .so$n_peers[i],
                    " other sample(s) (robust z ",
                    .so$robust_z[i],
                    ")",
                    if (length(.pu)) {
                        paste0("; used by ", paste(.pu, collapse = ", "))
                    }
                )
            }
            if (nrow(.so) > 12L) {
                log_msg("    ... and ", nrow(.so) - 12L, " more")
            }
        }
    }
    # A cut no population uses (an all-cell cut of a marker every definition
    # cuts within a parent) is recorded but not warned about: its spread
    # changes no reported number.
    .unused <- character(0)
    for (r in .split_rows) {
        .pu <- populations_using_cut(spec, r$marker, r$within)
        if (!length(.pu)) {
            .unused <- c(.unused, r$marker)
            next
        }
        .fmt <- function(ids) {
            paste0(ids, " (", round(r$v[ids], 2), ")", collapse = ", ")
        }
        log_msg(
            "WARNING the ",
            r$marker,
            " cuts",
            if (!is.na(r$within)) {
                paste0(" within ", r$within)
            } else {
                " on all cells"
            },
            " fall into two groups ",
            round(r$tg$gap, 2),
            " apart: ",
            .fmt(r$tg$low),
            " against ",
            .fmt(r$tg$high),
            ". The density minimum chosen differs between files, so no single ",
            "sample is the outlier; check which minimum is right",
            if (length(.pu)) paste0(". Used by ", paste(.pu, collapse = ", "))
        )
    }
    .used_all <- vapply(
        thr_all$marker,
        function(k) {
            length(populations_using_cut(spec, k)) > 0L
        },
        logical(1)
    )
    .unused <- unique(c(
        .unused,
        thr_all$marker[which(thr_all$scale_outlier & !.used_all)]
    ))
    if (length(.unused)) {
        log_msg(
            "NOTE the all-cell cuts of ",
            paste(.unused, collapse = ", "),
            " differ between samples (two groups or a scale outlier, see ",
            "thresholds_used.csv), but no population definition uses them ",
            "(functional_markers.csv shows them only in ",
            "pct_positive_cd45_cut; its pct_positive uses cuts within each ",
            "population)"
        )
    }
    n_out <- sum(thr_all$scale_outlier & .used_all, na.rm = TRUE)
    if (n_out) {
        bad <- thr_all[which(thr_all$scale_outlier & .used_all), ]
        log_msg(
            "WARNING ",
            n_out,
            " all-cell threshold(s) inconsistent with the same marker in ",
            "other samples of the same panel; per-sample frequencies of the ",
            "populations that use them are NOT comparable. See scale_outlier ",
            "in thresholds_used.csv:"
        )
        for (i in seq_len(min(nrow(bad), 12L))) {
            .pu <- populations_using_cut(spec, bad$marker[i])
            log_msg(
                "    ",
                bad$sample_id[i],
                " / ",
                bad$marker[i],
                ": ",
                round(bad$threshold[i], 2),
                " vs peer median ",
                bad$peer_median[i],
                " (robust z ",
                bad$robust_z[i],
                ")",
                if (length(.pu)) {
                    paste0("; used by ", paste(.pu, collapse = ", "))
                }
            )
        }
        if (nrow(bad) > 12L) {
            log_msg("    ... and ", nrow(bad) - 12L, " more")
        }
        # Per-marker summary: which markers are unstable, and over what range.
        sm <- do.call(
            rbind,
            lapply(
                split(thr_all, paste(thr_all$panel, thr_all$marker)),
                function(d) {
                    data.frame(
                        panel = d$panel[1],
                        marker = d$marker[1],
                        n = nrow(d),
                        median = round(median(d$threshold, na.rm = TRUE), 3),
                        min = round(min(d$threshold, na.rm = TRUE), 3),
                        max = round(max(d$threshold, na.rm = TRUE), 3),
                        n_outlier = sum(d$scale_outlier, na.rm = TRUE),
                        n_fallback = sum(no_minimum(d$source)),
                        stringsAsFactors = FALSE
                    )
                }
            )
        )
        write.csv(
            sm[order(-sm$n_outlier), ],
            out_file(opt$outdir, "threshold_scale_qc.csv"),
            row.names = FALSE
        )
    }
    thr_all
}

# Every cut and how it was placed.
#
# Consistency of the thresholds across samples
#
# needs_review describes how one threshold was derived (TRUE without a density
# minimum). It does not show a threshold from a valley that lies far from the
# threshold of the same marker in the other samples. If a threshold falls
# toward zero in one tube, almost every event there is positive, and a
# population is near 0% in some samples and high in others.
#
# Each threshold is compared with the median of the other samples of the panel
# for the same marker, scaled by their MAD.
write_threshold_table <- function(
    opt,
    spec,
    cfg_ovr,
    ovr_applied,
    smap,
    fpr,
    verdicts,
    thr_rows,
    scoped_rows
) {
    thr_all <- do.call(rbind, thr_rows)
    # is_control and qc_status, as the frequency and MFI tables carry them, so
    # qc_pass_rows() can keep controls and staining-QC failures out of the
    # threshold drift tests and the baseline comparison; without them it passed
    # every row through.
    if (!is.null(thr_all) && nrow(thr_all)) {
        thr_all$is_control <- vapply(
            thr_all$sample_id,
            function(s) {
                isTRUE(verdicts[[s]]$is_control)
            },
            logical(1)
        )
        thr_all$qc_status <- vapply(
            thr_all$sample_id,
            function(s) {
                verdicts[[s]]$qc_status %||% "pass"
            },
            character(1)
        )
    }
    # The override columns are written only when the run declares an override.
    if (!is.null(thr_all) && !length(cfg_ovr)) {
        thr_all <- thr_all[,
            setdiff(names(thr_all), c("override_reason", "override_by")),
            drop = FALSE
        ]
    }
    # Same rule for the derived pair: they are carried on every row, and written
    # only by a run where a control actually replaced a cut.
    if (!is.null(thr_all) && !any(is.finite(thr_all$derived_threshold))) {
        thr_all <- thr_all[,
            setdiff(names(thr_all), c("derived_threshold", "derived_source")),
            drop = FALSE
        ]
    }
    if (length(cfg_ovr)) {
        report_unused_overrides(cfg_ovr, ovr_applied)
        if (length(ovr_applied)) {
            log_msg(
                "applied ",
                length(ovr_applied),
                " manual threshold override(s); they are recorded with their ",
                "reason in thresholds_used.csv and listed in the run manifest"
            )
        }
    }
    thr_all$scale_outlier <- FALSE
    thr_all$peer_median <- NA_real_
    thr_all$robust_z <- NA_real_
    if (!is.null(thr_all) && nrow(thr_all)) {
        thr_all <- flag_scale_outliers(
            opt,
            spec,
            smap,
            fpr,
            verdicts,
            scoped_rows,
            thr_all
        )
    }
    write.csv(
        thr_all,
        out_file(opt$outdir, "thresholds_used.csv"),
        row.names = FALSE
    )
    thr_all
}

# The cuts within parents, along pairs and on contours.
#
# Cuts a population places within its parent. A separate table, because
# thresholds_used.csv holds one cut per sample and marker and every consumer
# of it relies on that.
write_parent_cut_tables <- function(
    opt,
    gates,
    pops,
    scoped_rows,
    pair_rows,
    contour_rows
) {
    parent_cuts <- NULL
    if (length(scoped_rows)) {
        parent_cuts <- do.call(rbind, scoped_rows)
        write.csv(
            parent_cuts,
            out_file(opt$outdir, "thresholds_within_parents.csv"),
            row.names = FALSE
        )
        log_msg(
            "wrote thresholds_within_parents.csv (",
            nrow(parent_cuts),
            " cut(s) derived within ",
            length(unique(parent_cuts$within)),
            " parent population(s); ",
            sum(!is.finite(parent_cuts$threshold)),
            " not derivable)"
        )
    }

    # Two-marker (pair:) cuts: the direction and line chosen per sample.
    if (length(pair_rows)) {
        .pr <- do.call(rbind, pair_rows)
        write.csv(.pr, out_file(opt$outdir, "pair_cuts.csv"), row.names = FALSE)
        .src <- ifelse(is.na(.pr$source), "none", .pr$source)
        log_msg(
            "wrote pair_cuts.csv (",
            nrow(.pr),
            " two-marker cut(s): ",
            sum(startsWith(.src, "valley")),
            " at a valley, ",
            sum(.src == "pair_corner"),
            " without one, through the corner of the two ",
            "markers' cuts and flagged, ",
            sum(startsWith(.src, "none")),
            " not placed (parent too small or marker missing))"
        )
        if (any(.pr$angle_at_limit)) {
            log_msg(
                "NOTE ",
                sum(.pr$angle_at_limit),
                " pair cut(s) found their deepest valley at the edge of the ",
                "directions tried (angle_at_limit): there the two populations ",
                "separate along one marker more than along the diagonal, and ",
                "a single-marker cut may serve as well"
            )
        }
        tryCatch(
            fig_pair_gates(pops, gates, .pr, opt$outdir),
            error = function(e) {
                log_msg(
                    "NOTE pair_gates figure not drawn: ",
                    conditionMessage(e)
                )
            }
        )
    }
    # Two-marker mixture contours: the cluster and contour fitted per sample.
    if (length(contour_rows)) {
        .cr <- do.call(rbind, contour_rows)
        write.csv(
            .cr,
            out_file(opt$outdir, "contour_cuts.csv"),
            row.names = FALSE
        )
        log_msg(
            "wrote contour_cuts.csv (",
            nrow(.cr),
            " mixture contour(s): ",
            sum(.cr$fitted),
            " fitted, ",
            sum(!.cr$fitted),
            " not (parent too small, marker missing or ",
            "no fit); K at the top of the range tried in ",
            sum(.cr$k_at_max),
            ")"
        )
        if (any(.cr$k_at_max)) {
            log_msg(
                "NOTE ",
                sum(.cr$k_at_max),
                " contour fit(s) chose the largest number of clusters tried ",
                "(k_at_max): more were not tried, and the cluster kept can ",
                "change with the range; a wider k: range shows whether it does"
            )
        }
        tryCatch(
            fig_contour_gates(pops, gates, .cr, opt$outdir),
            error = function(e) {
                log_msg(
                    "NOTE contour_gates figure not drawn: ",
                    conditionMessage(e)
                )
            }
        )
    }
    parent_cuts
}

# The spillover spreading matrix from single stains.
#
# Only where the controls are supplied. Named by detector, and by the marker
# the samples carry on that detector where the first sample says.
report_spreading_matrix <- function(
    opt,
    spec,
    ignore_ch,
    ext_spill,
    read_one,
    reads,
    fpr,
    core,
    gates,
    transforms,
    pops
) {
    if (!is.null(opt[["single_stains", exact = TRUE]])) {
        .ssm <- tryCatch(
            {
                .sf <- list.files(
                    opt$single_stains,
                    pattern = "[.]fcs$",
                    full.names = TRUE,
                    ignore.case = TRUE
                )
                .st <- lapply(.sf, function(f) {
                    r <- read_fcs_resolved(
                        f,
                        max_events = opt$max_events_per_file %||% 0L,
                        ignore_channels = ignore_ch
                    )
                    r$exprs <- maybe_compensate(
                        r$exprs,
                        r$keywords,
                        external = ext_spill
                    )
                    r
                })
                names(.st) <- basename(.sf)
                # An unstained tube among the controls is the reference for
                # AutoSpectral's secondary spill, and is not itself a row.
                .un <- names(.st)[grepl(
                    "unstain|autofluor",
                    names(.st),
                    ignore.case = TRUE
                )]
                if (length(.un) > 1L) {
                    log_msg(
                        "  --single-stains: ",
                        length(.un),
                        " files look unstained; the first, ",
                        .un[1],
                        ", is the unstained reference"
                    )
                }
                .core_ref <- if (!is.null(core)) {
                    stats::median(
                        core$log10_core_area[!core$is_control],
                        na.rm = TRUE
                    )
                } else {
                    NA_real_
                }
                spillover_spreading_matrix(
                    .st,
                    unstained = if (length(.un)) .un[1] else NULL,
                    core_reference = .core_ref
                )
            },
            error = function(e) {
                log_msg("WARNING --single-stains: ", conditionMessage(e))
                NULL
            }
        )
        .ctl <- if (!is.null(.ssm)) attr(.ssm, "controls") else NULL
        if (!is.null(.ctl)) {
            write.csv(
                .ctl,
                out_file(opt$outdir, "single_stain_controls.csv"),
                row.names = FALSE
            )
            log_msg(
                "wrote single_stain_controls.csv (",
                sum(.ctl$status == "used"),
                " used, ",
                sum(.ctl$status == "refused"),
                " refused)"
            )
            for (.i in which(.ctl$status == "refused")) {
                log_msg(
                    "  NOTE control ",
                    .ctl$control[.i],
                    " refused: ",
                    .ctl$reason[.i]
                )
            }
            for (.i in which(nzchar(.ctl$warnings))) {
                log_msg(
                    "  NOTE control ",
                    .ctl$control[.i],
                    ": ",
                    .ctl$warnings[.i]
                )
            }
            if (
                any(.ctl$particle %in% "bead-like") &&
                    any(.ctl$particle %in% "cell-like")
            ) {
                log_msg(
                    "  NOTE the controls mix beads and cells; bead and cell ",
                    "spectra differ, so their rows are not interchangeable ",
                    "(particle in single_stain_controls.csv)"
                )
            }
        }
        if (!is.null(.ssm) && nrow(.ssm)) {
            .r1 <- reads[[1]]
            .mk_of <- stats::setNames(
                names(.r1$marker_cols),
                .r1$channel_names[unname(.r1$marker_cols)]
            )
            .ssm$source_marker <- unname(.mk_of[.ssm$source_detector])
            .ssm$receiver_marker <- unname(.mk_of[.ssm$receiver_detector])
            write.csv(
                .ssm,
                out_file(opt$outdir, "spillover_spreading_matrix.csv"),
                row.names = FALSE
            )
            log_msg(
                "wrote spillover_spreading_matrix.csv (",
                length(unique(.ssm$control)),
                " single-stain control(s), ",
                nrow(.ssm),
                " coefficient(s))"
            )
            # cells above a cut by less than the spreading they receive
            .spc <- tryCatch(
                do.call(
                    rbind,
                    lapply(names(pops), function(s) {
                        P <- pops[[s]]
                        if (is.null(P$tmat)) {
                            return(NULL)
                        }
                        # Read again: the linear values were released after
                        # scoring, and every stained marker is needed here, not
                        # only those a population names.
                        .r <- suppressMessages(read_one(reads[[s]]$path))
                        .lin <- .r$exprs[
                            match(reads[[s]]$file_event, .r$file_event),
                            unname(.r$marker_cols),
                            drop = FALSE
                        ]
                        colnames(.lin) <- names(.r$marker_cols)
                        .tr <- transforms[[fpr$assignment[[s]]]]
                        r <- spread_positive_check(
                            .lin,
                            vapply(
                                names(P$thresholds),
                                function(m) {
                                    as.numeric(.tr$inv(P$thresholds[[m]], m))
                                },
                                numeric(1)
                            ),
                            .ssm,
                            gates[[s]]$masks$cd45_pos,
                            P$scored$masks,
                            spec
                        )
                        if (!is.null(r)) {
                            cbind(sample_id = s, r, stringsAsFactors = FALSE)
                        }
                    })
                ),
                error = function(e) {
                    log_msg(
                        "  WARNING spread-aware check failed: ",
                        conditionMessage(e)
                    )
                    NA
                }
            )
            if (is.data.frame(.spc)) {
                write.csv(
                    .spc,
                    out_file(opt$outdir, "spread_positive_check.csv"),
                    row.names = FALSE
                )
                .w <- .spc[.spc$population == "CD45+", , drop = FALSE]
                .w <- sort(
                    tapply(.w$pct_within_spread, .w$marker, stats::median),
                    decreasing = TRUE
                )
                log_msg(
                    "wrote spread_positive_check.csv. Positive cells within ",
                    "the spreading they receive, median of samples: ",
                    paste(
                        sprintf("%s %.0f%%", names(.w), .w)[seq_len(min(
                            5L,
                            length(.w)
                        ))],
                        collapse = ", "
                    )
                )
            } else if (is.null(.spc)) {
                log_msg(
                    "  NOTE the controls' detectors are not the samples' ",
                    "markers; spread_positive_check.csv not written"
                )
            }
        } else {
            log_msg(
                "NOTE --single-stains: no control gave a usable positive and ",
                "negative population; no spreading matrix written"
            )
        }
    }
    invisible(NULL)
}

# Positive cells that metal spillover could explain.
report_mass_spillover <- function(
    opt,
    spec,
    ext_spill,
    read_one,
    reads,
    fpr,
    gates,
    transforms,
    pops
) {
    if (is_mass_run(opt)) {
        .ms <- tryCatch(
            lapply(stats::setNames(nm = names(pops)), function(s) {
                P <- pops[[s]]
                if (is.null(P$tmat)) {
                    return(NULL)
                }
                # Every metal channel as measured, read again: spillover comes
                # from channels without a marker too.
                .r <- suppressMessages(read_one(
                    reads[[s]]$path,
                    external = NULL
                ))
                .i <- match(reads[[s]]$file_event, .r$file_event)
                .iso <- mass_isotope(.r$channel_names)
                .k <- which(!is.na(.iso) & !duplicated(.iso))
                .x <- .r$exprs[.i, .k, drop = FALSE]
                .co <- if (
                    startsWith(reads[[s]]$compensation %||% "", "compensated")
                ) {
                    compensate_mass(.r$exprs, ext_spill)$exprs[
                        .i,
                        .k,
                        drop = FALSE
                    ]
                }
                colnames(.x) <- .iso[.k]
                if (!is.null(.co)) {
                    colnames(.co) <- .iso[.k]
                }
                .mk <- stats::setNames(
                    names(.r$marker_cols),
                    .iso[unname(.r$marker_cols)]
                )
                .mk <- .mk[!is.na(names(.mk))]
                .tr <- transforms[[fpr$assignment[[s]]]]
                .ct <- vapply(
                    .mk[.mk %in% names(P$thresholds)],
                    function(m) {
                        as.numeric(.tr$inv(P$thresholds[[m]], m))
                    },
                    numeric(1)
                )
                mass_spillover_check(
                    .x,
                    .ct,
                    .mk,
                    gates[[s]]$masks$cd45_pos,
                    P$scored$masks,
                    spec,
                    .co
                )
            }),
            error = function(e) {
                log_msg(
                    "  WARNING mass spillover screen failed: ",
                    conditionMessage(e),
                    ", every other output is unaffected"
                )
                NULL
            }
        )
        .mt <- mass_spillover_tables(.ms)
        if (!is.null(.mt$positive)) {
            write.csv(
                .mt$pairs,
                out_file(opt$outdir, "mass_spillover_pairs.csv"),
                row.names = FALSE
            )
            write.csv(
                .mt$positive,
                out_file(opt$outdir, "mass_spillover_positive.csv"),
                row.names = FALSE
            )
            .w <- .mt$positive[
                .mt$positive$population == "CD45+",
                ,
                drop = FALSE
            ]
            .w <- sort(
                tapply(.w$pct_explained, .w$marker, stats::median),
                decreasing = TRUE
            )
            log_msg(
                "wrote mass_spillover_pairs.csv and ",
                "mass_spillover_positive.csv. Positive cells ",
                if (is.null(ext_spill)) {
                    "that metal spillover could explain at most"
                } else {
                    "that the supplied matrix put below the cut"
                },
                ", median of samples: ",
                paste(
                    sprintf("%s %.0f%%", names(.w), .w)[seq_len(min(
                        5L,
                        length(.w)
                    ))],
                    collapse = ", "
                )
            )
        } else {
            log_msg(
                "  NOTE no metal pair could be screened; ",
                "mass_spillover_positive.csv not written"
            )
        }
    }
    invisible(NULL)
}

# The spreading that the dye spectra of the panel predict.
#
# What the fluorochromes predict, before any cell is looked at;
# report_spreading() joins it to the observed spreading. Library spectra are
# read, never shipped. See panel-spectral.R.
report_expected_spreading <- function(opt, reads, fpr) {
    predicted_spread <- list()
    if (!isTRUE(opt$no_spreading) && length(reads)) {
        tryCatch(
            {
                .ref_cache <- list()
                for (.pn in unique(unlist(fpr$assignment))) {
                    .s1 <- names(fpr$assignment)[vapply(
                        fpr$assignment,
                        identical,
                        logical(1),
                        .pn
                    )]
                    .s1 <- .s1[.s1 %in% names(reads)][1]
                    if (is.na(.s1)) {
                        next
                    }
                    .rd <- reads[[.s1]]
                    .cyt <- .rd$keywords[["$CYT"]] %||% NA_character_
                    .key <- paste(opt$reference_spectra %||% "", .cyt)
                    .ref <- .ref_cache[[.key]] %||%
                        read_reference_spectra(opt$reference_spectra, .cyt)
                    .ref_cache[[.key]] <- .ref
                    .mc <- .rd$marker_cols
                    .r <- panel_spectral_complexity(
                        .rd$channel_names[unname(.mc)],
                        names(.mc),
                        .rd$descs[unname(.mc)],
                        .ref
                    )
                    if (!is.null(.r$reason)) {
                        log_msg(
                            "  ",
                            .pn,
                            ": expected spreading not computed: ",
                            .r$reason
                        )
                        next
                    }
                    .r$pairs$panel <- .pn
                    .r$unmatched$panel <- rep(.pn, nrow(.r$unmatched))
                    predicted_spread[[.pn]] <- .r
                    log_msg(
                        .pn,
                        ": expected spreading from the ",
                        .r$instrument,
                        " library spectra of ",
                        .r$n_matched,
                        " fluorochrome(s); complexity index ",
                        .r$condition_number,
                        if (nrow(.r$unmatched)) {
                            paste0(
                                "; no library spectrum for ",
                                paste(.r$unmatched$candidate, collapse = ", ")
                            )
                        } else {
                            ""
                        }
                    )
                }
                if (length(predicted_spread)) {
                    .pp <- do.call(
                        rbind,
                        lapply(predicted_spread, function(x) {
                            x$pairs$complexity_index <- x$condition_number
                            x$pairs$instrument <- x$instrument
                            x$pairs
                        })
                    )
                    .pp$basis <- "expected, from library spectra"
                    write.csv(
                        .pp,
                        out_file(opt$outdir, "panel_spectral_complexity.csv"),
                        row.names = FALSE
                    )
                    .um <- do.call(
                        rbind,
                        lapply(predicted_spread, `[[`, "unmatched")
                    )
                    if (!is.null(.um) && nrow(.um)) {
                        write.csv(
                            .um,
                            out_file(
                                opt$outdir,
                                "panel_unmatched_fluorochromes.csv"
                            ),
                            row.names = FALSE
                        )
                    }
                    log_msg(
                        "wrote panel_spectral_complexity.csv (",
                        nrow(.pp),
                        " fluorochrome pair(s))"
                    )
                }
            },
            error = function(e) {
                log_msg(
                    "  WARNING expected spreading failed: ",
                    conditionMessage(e),
                    ", every other output is unaffected"
                )
            }
        )
    }
    predicted_spread
}

# Spillover spreading measured in the samples.
#
# Diagnostic only, and the explanation for a class of quantile_fallback this
# package could otherwise only report without a cause.
report_spreading <- function(
    opt,
    smap,
    fpr,
    gates,
    verdicts,
    pops,
    thr_all,
    predicted_spread
) {
    spread_receivers <- NULL
    if (!isTRUE(opt$no_spreading)) {
        .sp <- tryCatch(
            run_spreading_report(
                pops,
                gates,
                thr_all,
                fpr$assignment,
                max_samples = opt$spreading_max_samples %||% 8L,
                exclude = c(
                    declared_controls(smap),
                    names(verdicts)[vapply(
                        verdicts,
                        function(v) {
                            !identical(v$qc_status %||% "pass", "pass")
                        },
                        logical(1)
                    )]
                )
            ),
            error = function(e) {
                log_msg(
                    "  WARNING spreading report failed: ",
                    conditionMessage(e),
                    ", every other output is unaffected"
                )
                NULL
            }
        )
        if (!is.null(.sp) && length(predicted_spread)) {
            # The library's prediction beside what the cells showed, per pair.
            .hot <- do.call(
                rbind,
                lapply(predicted_spread, function(x) {
                    rbind(
                        data.frame(
                            panel = x$pairs$panel,
                            a = x$pairs$marker_a,
                            b = x$pairs$marker_b,
                            h = x$pairs$hotspot
                        ),
                        data.frame(
                            panel = x$pairs$panel,
                            a = x$pairs$marker_b,
                            b = x$pairs$marker_a,
                            h = x$pairs$hotspot
                        )
                    )
                })
            )
            .sp$pairs$expected_hotspot <- .hot$h[match(
                paste(
                    .sp$pairs$panel,
                    .sp$pairs$source,
                    .sp$pairs$receiver,
                    sep = "\r"
                ),
                paste(.hot$panel, .hot$a, .hot$b, sep = "\r")
            )]
            .ok <- is.finite(.sp$pairs$expected_hotspot) &
                is.finite(.sp$pairs$median_spreading)
            if (sum(.ok) >= 10L) {
                .rho <- suppressWarnings(stats::cor.test(
                    .sp$pairs$expected_hotspot[.ok],
                    .sp$pairs$median_spreading[.ok],
                    method = "spearman",
                    exact = FALSE
                ))
                log_msg(
                    "  expected (library hotspot) against observed spreading: ",
                    "Spearman rho ",
                    round(unname(.rho$estimate), 2),
                    " over ",
                    sum(.ok),
                    " ordered pair(s), p ",
                    signif(.rho$p.value, 2)
                )
            }
        }
        if (!is.null(.sp)) {
            write.csv(
                .sp$pairs,
                out_file(opt$outdir, "spreading_pairs.csv"),
                row.names = FALSE
            )
            write.csv(
                .sp$receivers,
                out_file(opt$outdir, "spreading_receivers.csv"),
                row.names = FALSE
            )
            spread_receivers <- .sp$receivers
            .nb <- sum(grepl(
                "^unresolved and heavily spread",
                .sp$receivers$verdict
            ))
            log_msg(
                "wrote spreading_pairs.csv and spreading_receivers.csv (",
                sum(.sp$pairs$substantial, na.rm = TRUE),
                " of ",
                nrow(.sp$pairs),
                " channel pair(s) widen the receiver's negative population by ",
                "25% or more)"
            )
            if (.nb) {
                log_msg(
                    "  NOTE ",
                    .nb,
                    " marker(s) both fail to resolve a density minimum in ",
                    "most samples AND receive substantial spreading. For ",
                    "those the cut is unresolved because of the panel, and no ",
                    "gating strategy recovers it. See spreading_receivers.csv"
                )
            }
        }
    }
    spread_receivers
}

# Spillover that is left after compensation or unmixing.
#
# CompensAID's Secondary Stain Index on this run's own cuts, and AutoSpectral's
# residual slope on the linear scale; see residual-spillover.R. Diagnostic
# only, under the same switch as the spreading report.
report_residual_spillover <- function(
    opt,
    smap,
    reads,
    comp_state,
    sepw,
    fpr,
    gates,
    verdicts,
    transforms,
    pops
) {
    if (!isTRUE(opt$no_spreading)) {
        .rs <- tryCatch(
            run_residual_spillover_report(
                pops,
                gates,
                transforms,
                fpr$assignment,
                cores = n_cores(opt$threads),
                exclude = c(
                    declared_controls(smap),
                    names(verdicts)[vapply(
                        verdicts,
                        function(v) {
                            !identical(v$qc_status %||% "pass", "pass")
                        },
                        logical(1)
                    )]
                )
            ),
            error = function(e) {
                log_msg(
                    "  WARNING residual spillover screen failed: ",
                    conditionMessage(e),
                    ", every other output is unaffected"
                )
                NULL
            }
        )
        if (!is.null(.rs)) {
            write.csv(
                .rs$pairs,
                out_file(opt$outdir, "residual_spillover_pairs.csv"),
                row.names = FALSE
            )
            # The same table read per sample: which sample carries residuals the
            # others do not. Every sample is screened, not a subset, because a
            # sample left out could not be named.
            .uq <- tryCatch(
                sample_unmixing_verdict(
                    .rs$per_sample,
                    dates = stats::setNames(
                        parse_fcs_date(acquisition_dates(reads)),
                        names(reads)
                    )
                ),
                error = function(e) {
                    log_msg(
                        "  WARNING per-sample unmixing check failed: ",
                        conditionMessage(e)
                    )
                    NULL
                }
            )
            write.csv(
                .uq$per_sample %||% .rs$per_sample,
                out_file(opt$outdir, "residual_spillover_samples.csv"),
                row.names = FALSE
            )
            if (!is.null(.uq)) {
                write.csv(
                    .uq$samples,
                    out_file(opt$outdir, "unmixing_qc.csv"),
                    row.names = FALSE
                )
                .uq_bad <- .uq$samples[
                    grepl("^check", .uq$samples$verdict),
                    ,
                    drop = FALSE
                ]
                log_msg(
                    "wrote unmixing_qc.csv (",
                    nrow(.uq$samples),
                    " sample(s) screened, ",
                    nrow(.uq_bad),
                    " to check)"
                )
                for (.i in seq_len(nrow(.uq_bad))) {
                    log_msg(
                        "  WARNING ",
                        .uq_bad$sample_id[.i],
                        ": ",
                        .uq_bad$verdict[.i],
                        " (",
                        .uq_bad$n_over_sample_specific[.i],
                        " with too much and ",
                        .uq_bad$n_under_sample_specific[.i],
                        " with too little subtracted that the other ",
                        "samples do not share: ",
                        paste(
                            Filter(
                                nzchar,
                                c(
                                    .uq_bad$worst_over[.i],
                                    .uq_bad$worst_under[.i]
                                )
                            ),
                            collapse = "; "
                        ),
                        "). Compare its matrix or reference controls with the ",
                        "other samples'; the sample is kept"
                    )
                }
                tryCatch(
                    fig_unmixing_qc(
                        .uq,
                        out_file(opt$outdir, "unmixing_qc.png"),
                        sep = sepw
                    ),
                    error = function(e) {
                        log_msg(
                            "  WARNING unmixing_qc.png not drawn: ",
                            conditionMessage(e)
                        )
                    }
                )
                # One figure per sample named here, or whose matrix was flagged
                # on reading. A folder from an earlier run may hold samples no
                # longer named.
                .uq_dir <- out_dir(opt$outdir, "unmixing_qc", format = "png")
                unlink(list.files(.uq_dir, "[.]png$", full.names = TRUE))
                .uq_why <- stats::setNames(.uq_bad$verdict, .uq_bad$sample_id)
                .cst_bad <- comp_state[nzchar(comp_state$flags), , drop = FALSE]
                for (s in setdiff(
                    intersect(.cst_bad$sample_id, .uq$samples$sample_id),
                    names(.uq_why)
                )) {
                    .uq_why[[s]] <- paste(
                        "Spillover matrix to check:",
                        .cst_bad$flags[.cst_bad$sample_id == s][1]
                    )
                }
                if (length(.uq_why) > 30L) {
                    log_msg(
                        "  NOTE ",
                        length(.uq_why),
                        " samples flagged; unmixing_qc/ holds a figure for ",
                        "the first 30"
                    )
                    .uq_why <- utils::head(.uq_why, 30L)
                }
                if (length(.uq_why)) {
                    dir.create(.uq_dir, showWarnings = FALSE, recursive = TRUE)
                }
                for (s in names(.uq_why)) {
                    tryCatch(
                        fig_unmixing_sample(
                            .uq,
                            s,
                            pops,
                            gates,
                            out_file(
                                .uq_dir,
                                paste0(gsub("[^A-Za-z0-9._-]+", "_", s), ".png")
                            ),
                            reason = .uq_why[[s]],
                            sep = sepw
                        ),
                        error = function(e) {
                            log_msg(
                                "  WARNING unmixing_qc/ figure for ",
                                s,
                                " not drawn: ",
                                conditionMessage(e)
                            )
                        }
                    )
                }
            }
            .vt <- table(factor(
                .rs$pairs$verdict,
                levels = c(
                    "too much subtracted",
                    "lower background without a trend: cell type, not an error",
                    "too little subtracted, or co-expression",
                    "not identifiable: co-expression",
                    "higher background without a trend: cell type, not an error"
                )
            ))
            log_msg(
                "wrote residual_spillover_pairs.csv (",
                nrow(.rs$pairs),
                " pair(s): ",
                .vt[[1]],
                " with too much subtracted (median SSI < -1 with a trend), ",
                .vt[[3]],
                " too little subtracted, or co-expression, ",
                .vt[[4]],
                " not identifiable, ",
                .vt[[2]] + .vt[[5]],
                " background offsets without a trend)"
            )
            .oc <- .rs$pairs[
                .rs$pairs$verdict == "too much subtracted",
                ,
                drop = FALSE
            ]
            for (.i in seq_len(min(5L, nrow(.oc)))) {
                log_msg(
                    "  NOTE ",
                    .oc$source[.i],
                    " -> ",
                    .oc$receiver[.i],
                    ": median SSI ",
                    .oc$median_ssi[.i],
                    ", slope among source-positives ",
                    .oc$median_slope_within_positives[.i],
                    " (",
                    .oc$n_samples_ssi_below_minus1[.i],
                    " of ",
                    .oc$n_samples[.i],
                    " samples below -1). Check this pair's spillover value or ",
                    "reference control"
                )
            }
        }
    }
    invisible(NULL)
}

# What the unmixing left unexplained in the raw files.
report_unmixing <- function(opt, reads) {
    if (!is.null(opt[["raw_files", exact = TRUE]])) {
        tryCatch(
            {
                .ur <- run_unmixing_residual(
                    vapply(
                        reads,
                        function(r) as.character(r$path %||% NA_character_),
                        ""
                    ),
                    opt$raw_files
                )
                .mk <- reads[[1]]
                .mk <- stats::setNames(
                    names(.mk$marker_cols),
                    .mk$channel_names[unname(.mk$marker_cols)]
                )
                .mk_of <- function(ch) unname(.mk[make.names(ch)])
                write.csv(
                    .ur$samples,
                    out_file(opt$outdir, "unmixing_residual.csv"),
                    row.names = FALSE
                )
                .ok <- .ur$samples$status == "computed"
                log_msg(
                    "wrote unmixing_residual.csv (",
                    sum(.ok),
                    " of ",
                    nrow(.ur$samples),
                    " sample(s) computed)"
                )
                for (.w in unique(.ur$samples$status[!.ok])) {
                    log_msg(
                        "  NOTE ",
                        sum(.ur$samples$status == .w),
                        " sample(s): ",
                        .w
                    )
                }
                if (
                    length(unique(stats::na.omit(.ur$samples$matrix_id))) > 1L
                ) {
                    log_msg(
                        "  NOTE the samples were unmixed with ",
                        length(unique(stats::na.omit(.ur$samples$matrix_id))),
                        " different sets of spectra (matrix_id)"
                    )
                }
                if (!is.null(.ur$dyes)) {
                    .ur$dyes <- cbind(
                        .ur$dyes[, 1:2],
                        marker = .mk_of(.ur$dyes$channel),
                        .ur$dyes[, -(1:2)]
                    )
                    write.csv(
                        .ur$dyes,
                        out_file(opt$outdir, "unmixing_residual_dyes.csv"),
                        row.names = FALSE
                    )
                    .chs <- unique(.ur$dyes$channel)
                    fig_unmixing_residual(
                        .ur,
                        out_file(opt$outdir, "unmixing_residual.png"),
                        labels = stats::setNames(.mk_of(.chs), .chs)
                    )
                    .rd <- .ur$dyes[.ur$dyes$readable %in% TRUE, , drop = FALSE]
                    .sh <- sort(
                        tapply(.rd$residual_share, .rd$channel, stats::median),
                        decreasing = TRUE
                    )
                    log_msg(
                        "wrote unmixing_residual_dyes.csv",
                        if (length(.sh)) {
                            paste0(
                                ". Largest misfit against the reference ",
                                "spectrum: ",
                                paste(
                                    sprintf(
                                        "%s %.1f%%",
                                        names(.sh),
                                        100 * .sh
                                    )[seq_len(min(3L, length(.sh)))],
                                    collapse = ", "
                                )
                            )
                        }
                    )
                }
            },
            error = function(e) {
                log_msg(
                    "  WARNING unmixing residual failed: ",
                    conditionMessage(e)
                )
            }
        )
    }
    invisible(NULL)
}

# The extracted autofluorescence.
#
# Files unmixed with autofluorescence extraction carry it as channels no gate
# reads. See R/autofluorescence-qc.R for what they can and cannot show.
report_autofluorescence <- function(
    opt,
    smap,
    reads,
    fpr,
    cofactors,
    gates,
    verdicts,
    transforms,
    pops
) {
    if (any(vapply(reads, function(r) !is.null(r[["af"]]), logical(1)))) {
        tryCatch(
            {
                .afl <- autofluorescence_levels(
                    reads,
                    gates,
                    pops,
                    dates = stats::setNames(
                        parse_fcs_date(acquisition_dates(reads)),
                        names(reads)
                    )
                )
                if (!is.null(.afl)) {
                    write.csv(
                        .afl,
                        out_file(opt$outdir, "autofluorescence_qc.csv"),
                        row.names = FALSE
                    )
                    log_msg(
                        "wrote autofluorescence_qc.csv (",
                        length(unique(.afl$sample_id)),
                        " sample(s), ",
                        length(unique(.afl$channel)),
                        " channel(s))"
                    )
                }
                .afi <- autofluorescence_index(reads, gates, pops)
                if (!is.null(.afi)) {
                    write.csv(
                        .afi,
                        out_file(opt$outdir, "autofluorescence_index.csv"),
                        row.names = FALSE
                    )
                    log_msg(
                        "wrote autofluorescence_index.csv (cells per ",
                        "autofluorescence spectrum)"
                    )
                }
                .afs <- if (!isTRUE(opt$no_spreading)) {
                    autofluorescence_spill(
                        reads,
                        gates,
                        pops,
                        transforms,
                        fpr$assignment,
                        cofactors,
                        exclude = c(
                            declared_controls(smap),
                            names(verdicts)[vapply(
                                verdicts,
                                function(v) {
                                    !identical(v$qc_status %||% "pass", "pass")
                                },
                                logical(1)
                            )]
                        ),
                        cores = n_cores(opt$threads)
                    )
                }
                if (!is.null(.afs)) {
                    write.csv(
                        .afs$pairs,
                        out_file(opt$outdir, "autofluorescence_spill.csv"),
                        row.names = FALSE
                    )
                    write.csv(
                        .afs$per_sample,
                        out_file(
                            opt$outdir,
                            "autofluorescence_spill_samples.csv"
                        ),
                        row.names = FALSE
                    )
                    .fall <- .afs$pairs[
                        grepl("^falls", .afs$pairs$verdict),
                        ,
                        drop = FALSE
                    ]
                    .rise <- .afs$pairs[
                        grepl("^rises", .afs$pairs$verdict),
                        ,
                        drop = FALSE
                    ]
                    log_msg(
                        "wrote autofluorescence_spill.csv (",
                        nrow(.afs$pairs),
                        " channel and marker pair(s): ",
                        nrow(.fall),
                        " falling and ",
                        nrow(.rise),
                        " rising with autofluorescence)"
                    )
                    for (.i in seq_len(min(5L, nrow(.fall)))) {
                        log_msg(
                            "  NOTE ",
                            .fall$marker[.i],
                            " falls below its negatives as ",
                            .fall$af_channel[.i],
                            " rises (median SSI ",
                            .fall$median_ssi[.i],
                            ", ",
                            .fall$n_samples_falling[.i],
                            " of ",
                            .fall$n_samples[.i],
                            " samples): autofluorescence was probably ",
                            "subtracted in excess. Check the unstained ",
                            "reference used for unmixing"
                        )
                    }
                }
            },
            error = function(e) {
                log_msg(
                    "  WARNING autofluorescence checks failed: ",
                    conditionMessage(e)
                )
            }
        )
    }
    invisible(NULL)
}

# Controls that could not be a reference.
#
# A refused control is a finding about the experiment, not an internal detail.
# Either the tube is brighter than the sample in a channel it is supposed to
# lack, or it holds too few events to place a cut on. Both mean the threshold
# came from the sample's own data after all, and a reader comparing this run
# against one without controls needs to know which channels that applies to.
report_refused_controls <- function(opt, ctrl_refused) {
    if (length(ctrl_refused)) {
        .cr <- do.call(rbind, ctrl_refused)
        write.csv(
            .cr,
            out_file(opt$outdir, "controls_refused.csv"),
            row.names = FALSE
        )
        log_msg(
            "wrote controls_refused.csv (",
            nrow(.cr),
            " channel(s) where the declared control could not anchor a cut)"
        )
        for (.r in unique(.cr$reason)) {
            .mk <- sort(unique(.cr$marker[.cr$reason == .r]))
            log_msg(
                "  NOTE ",
                .r,
                ": ",
                paste(.mk, collapse = ", "),
                ". The threshold came from the sample's own data instead."
            )
        }
    }
    invisible(NULL)
}

# Each cut beside its FMO control.
#
# The diagnostic the FMO feature exists for. Scaled by the threshold's own
# uncertainty where that is available, because a gap of 0.3 units means nothing
# until you know whether the cut moves by 0.05 or by 0.5 under resampling. Runs
# after thr_all is complete and after STEP 4b, so `unc` is populated.
report_fmo_agreement <- function(opt, fmo_used, unc, thr_all) {
    if (length(fmo_used)) {
        .fa <- tryCatch(
            fmo_agreement(
                thr_all,
                do.call(rbind, fmo_used),
                unc = unc$thresholds
            ),
            error = function(e) {
                log_msg(
                    "  WARNING FMO agreement failed: ",
                    conditionMessage(e),
                    ", every other output is unaffected"
                )
                NULL
            }
        )
        if (!is.null(.fa) && nrow(.fa)) {
            write.csv(
                .fa,
                out_file(opt$outdir, "fmo_agreement.csv"),
                row.names = FALSE
            )
            .nd <- sum(grepl("^derived cut well", .fa$verdict))
            log_msg(
                "wrote fmo_agreement.csv (",
                nrow(.fa),
                " comparison(s), ",
                .nd,
                " where the derived cut and the FMO disagree by more than ",
                "the cut's own uncertainty can explain)"
            )
            if (.nd) {
                log_msg(
                    "  NOTE a derived cut far ABOVE its FMO is discarding ",
                    "real signal; far BELOW, it is calling spillover ",
                    "positive. See the verdict column"
                )
            }
        }
    }
    invisible(NULL)
}

# Cells per microlitre from the white cell count.
#
# Concentrations from an external blood count
#
# `count` is a number of events. It depends on the acquisition time and on
# --max-events-per-file and cannot be compared between samples. A percentage
# can be compared but is compositional. A blood count gives the absolute
# scale:
#
#     cells/uL(population) = pct_of_cd45_pos/100 * wbc_per_ul
#
# CD45+ cells are the denominator and CD45 marks leukocytes, so the leukocyte
# concentration is the right factor.
#
# Built from `patients` and `smap` and not from `cells`, which holds only the
# last panel.
add_concentration <- function(smap, gates, patients, freq) {
    freq$cells_per_ul <- NA_real_
    wbc_lookup <- NULL
    if (
        !is.null(patients) &&
            "wbc_per_ul" %in% names(patients) &&
            !is.null(smap) &&
            "patient_id" %in% names(smap)
    ) {
        k <- smap[,
            intersect(c("sample_id", "well", "patient_id"), names(smap)),
            drop = FALSE
        ]
        k$sample_id <- k$sample_id %||% k$well
        pw <- patients[, c("patient_id", "wbc_per_ul")]
        pw <- pw[!is.na(pw$wbc_per_ul), , drop = FALSE]
        if (nrow(pw)) {
            # Same case/whitespace-insensitive matching the covariate join uses,
            # so a bench-typed sample map and a clinically-exported table still
            # line up.
            k$.j <- norm_id(k$patient_id)
            pw$.j <- norm_id(pw$patient_id)
            m <- merge(k, pw[, c(".j", "wbc_per_ul")], by = ".j", all.x = TRUE)
            m <- m[!is.na(m$wbc_per_ul) & !is.na(m$sample_id), , drop = FALSE]
            if (nrow(m)) {
                wbc_lookup <- setNames(
                    parse_sheet_number(m$wbc_per_ul),
                    m$sample_id
                )
            }
        }
    }
    # Blood counts are often reported in 10^3/uL (4 to 11 in health), and a
    # thousands separator can turn 6,500 into 6.500. Read as cells/uL these
    # would be too small by a factor of 1,000. Blood leukocytes lie between a
    # few hundred and about 100,000 per uL, and values outside this range are
    # named in the log.
    if (!is.null(wbc_lookup)) {
        .odd <- wbc_lookup[
            is.finite(wbc_lookup) & (wbc_lookup < 100 | wbc_lookup > 2e5)
        ]
        if (length(.odd)) {
            log_msg(
                "  WARNING wbc_per_ul outside 100-200,000 cells/uL for ",
                length(.odd),
                " sample(s) (",
                paste(
                    utils::head(sprintf("%s = %g", names(.odd), .odd), 4),
                    collapse = ", "
                ),
                "). A value like 6.5 is 10^3/uL; enter cells/uL (6500), or ",
                "every cells_per_ul is 1000x off"
            )
        }
    }
    # Dual-platform counting needs whole blood. The percentage and the blood
    # count must describe the same specimen (Brando et al. 2000). A PBMC
    # preparation has lost its granulocytes, so samples of that type get no
    # concentration.
    if (!is.null(wbc_lookup)) {
        .st <- sample_types(smap, patients)
        if (is.null(.st)) {
            log_msg(
                "NOTE cells_per_ul assumes whole blood (lysed, not ",
                "density-separated): it multiplies each population's share of ",
                "CD45+ cells by the blood's WBC. Add a sample_type column to ",
                "the sheet and PBMC samples are left out of it"
            )
        } else {
            .not_wb <- names(.st)[grepl(
                non_whole_blood_pattern(),
                .st,
                ignore.case = TRUE
            )]
            .not_wb <- intersect(.not_wb, names(wbc_lookup))
            if (length(.not_wb)) {
                wbc_lookup <- wbc_lookup[setdiff(names(wbc_lookup), .not_wb)]
                log_msg(
                    "NOTE ",
                    length(.not_wb),
                    " sample(s) are not whole blood by their sample_type (",
                    paste(
                        utils::head(unique(.st[.not_wb]), 3),
                        collapse = ", "
                    ),
                    "), so no cells_per_ul: a share of a PBMC preparation ",
                    "times a blood count is not a concentration"
                )
            }
            if (!length(wbc_lookup)) wbc_lookup <- NULL
        }
    }
    if (!is.null(wbc_lookup)) {
        hit <- freq$sample_id %in% names(wbc_lookup)
        # The denominator of the blood count. A blood count includes dead
        # leukocytes, and dual-platform protocols take the share of CD45+ events
        # without a viability gate (Brando et al. 2000). pct_of_cd45_pos is a
        # share of live CD45+ cells, so it is multiplied by the live fraction of
        # the CD45+ singlets first.
        .live_f <- vapply(
            unique(freq$sample_id[hit]),
            function(s) {
                live_share_of_cd45(gates[[s]])
            },
            numeric(1)
        )
        freq$cells_per_ul[hit] <- round(
            freq$pct_of_cd45_pos[hit] /
                100 *
                .live_f[freq$sample_id[hit]] *
                wbc_lookup[freq$sample_id[hit]],
            2
        )
        if (any(.live_f < 1, na.rm = TRUE)) {
            log_msg(
                "  cells_per_ul scaled by the live share of CD45+ singlets ",
                "(median ",
                signif(stats::median(.live_f, na.rm = TRUE), 3),
                "), since the WBC counts dead leukocytes too"
            )
        }
        n_s <- length(unique(freq$sample_id[hit]))
        log_msg(
            "absolute concentrations derived for ",
            n_s,
            "/",
            length(unique(freq$sample_id)),
            " sample(s) from wbc_per_ul"
        )
        if (n_s < length(unique(freq$sample_id))) {
            log_msg(
                "  NOTE samples without wbc_per_ul have cells_per_ul = NA; ",
                "absolute-count comparisons are restricted to the ",
                n_s,
                " sample(s) that have it"
            )
        }
    } else {
        # Logged, because percentages alone cannot show changes in cell numbers.
        log_msg(
            "NOTE no wbc_per_ul column in the patient table, so no absolute ",
            "cell counts. `count` is an EVENT count (acquisition-dependent, ",
            "capped by --max-events-per-file) and is NOT a cell number: ",
            "report pct_of_cd45_pos, not count. Add wbc_per_ul (cells/uL, ",
            "from a haemogram) to the patient table to obtain cells/uL."
        )
    }
    freq
}

# Adds the uncertainty and the detection limits.
#
# Uncertainty columns are APPENDED, never inserted, and only when the analysis
# ran. Every column this table has always had keeps its name, its meaning and
# its position, so a script reading it by name or by position is unaffected and
# the values themselves are bit-identical to a run with --no-uncertainty.
add_uncertainty <- function(unc, freq) {
    if (!is.null(freq) && !is.null(unc) && !is.null(unc$frequencies)) {
        .uf <- unc$frequencies
        .k <- match(
            paste(freq$sample_id, freq$population, sep = "\r"),
            paste(.uf$sample_id, .uf$population, sep = "\r")
        )
        freq$u_pct_points <- .uf$u_pct_points[.k]
        freq$pct_lo <- round(
            pmax(
                0,
                freq$pct_of_cd45_pos -
                    .uf$u_pct_points[.k]
            ),
            4
        )
        freq$pct_hi <- round(
            freq$pct_of_cd45_pos +
                .uf$u_pct_points[.k],
            4
        )
        freq$u_n_terms <- .uf$n_terms[.k]
        freq$u_n_terms_missing <- .uf$n_terms_missing[.k]
        # Counting uncertainty and the detection limits follow the same rule:
        # append only. u_pct_points above still means gate placement alone and
        # still holds the value it always did, and pct_lo/pct_hi are still built
        # from it.
        if ("u_total_pct_points" %in% names(.uf)) {
            freq$n_parent_events <- .uf$n_parent_events[.k]
            freq$u_counting_pct_points <- .uf$u_counting_pct_points[.k]
            freq$u_total_pct_points <- .uf$u_total_pct_points[.k]
            freq$pct_lo_total <- round(
                pmax(
                    0,
                    freq$pct_of_cd45_pos -
                        .uf$u_total_pct_points[.k]
                ),
                4
            )
            freq$pct_hi_total <- round(
                freq$pct_of_cd45_pos +
                    .uf$u_total_pct_points[.k],
                4
            )
            freq$lod_pct <- .uf$lod_pct[.k]
            freq$loq_pct <- .uf$loq_pct[.k]
            freq$detection <- .uf$detection[.k]
        }
    }
    freq
}

# The uncertainty of cells_per_ul.
#
# A concentration is a share times a blood count, so its relative
# uncertainty is the two relative uncertainties in quadrature: the share's
# (gate placement and counting, u_total_pct_points) and the WBC's own. The
# WBC's is not in the FCS data; a `wbc_cv` column in the patient table
# (relative, 0.05 or 5 for 5%) supplies it, and without one the column says
# the haemogram's error is not included.
add_concentration_uncertainty <- function(smap, patients, freq) {
    if (
        any(is.finite(freq$cells_per_ul)) &&
            "u_total_pct_points" %in% names(freq)
    ) {
        .cv <- sample_wbc_cv(patients, smap)
        .rel <- ifelse(
            freq$pct_of_cd45_pos > 0,
            freq$u_total_pct_points / freq$pct_of_cd45_pos,
            NA_real_
        )
        .cvs <- unname(.cv[freq$sample_id])
        .has <- is.finite(.cvs)
        freq$cells_per_ul_u <- round(
            freq$cells_per_ul *
                sqrt(.rel^2 + ifelse(.has, .cvs, 0)^2),
            2
        )
        freq$cells_per_ul_u_basis <- ifelse(
            !is.finite(freq$cells_per_ul),
            NA_character_,
            ifelse(
                .has,
                "share and WBC (wbc_cv)",
                "share only: the WBC's own error is not included (no wbc_cv)"
            )
        )
    }
    freq
}

# Cells per draw from an external total count.
#
# One yield per acquisition, joined on patient and
# timepoint. Loaded before the frequency table is written, because the numbers
# are added there. --absolute-counts holds a measured number per
# population that is not multiplied by a result of this run; see
# R/total-counts.R.
add_total_counts <- function(opt, smap, verdicts, freq) {
    total_counts <- NULL
    if (!is.null(opt[["total_counts", exact = TRUE]])) {
        log_step("STEP 6b - external total cell counts")
        total_counts <- tryCatch(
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
        if (!is.null(total_counts)) {
            total_counts <- total_counts[
                total_counts$sample_id %in% names(verdicts),
                ,
                drop = FALSE
            ]
            if (!nrow(total_counts)) {
                log_msg(
                    "  NOTE --total-counts: no matched acquisition is part of ",
                    "this run"
                )
                total_counts <- NULL
            } else {
                write.csv(
                    total_counts,
                    out_file(opt$outdir, "total_counts.csv"),
                    row.names = FALSE
                )
                log_msg(
                    "wrote total_counts.csv (",
                    nrow(total_counts),
                    " acquisition(s))"
                )
            }
        }
        # The share this multiplies is pct_of_cd45_pos, the declared run's own
        # abundance measure, not explore's pct_of_gated. Columns are appended,
        # so a reader who ignores them sees the table they have always seen.
        if (!is.null(total_counts) && !is.null(freq) && nrow(freq)) {
            freq <- attach_absolute_cells(
                freq,
                total_counts,
                share_col = "pct_of_cd45_pos"
            )
            .ncov <- sum(!is.na(freq$cells_absolute))
            log_msg(
                "  cells_absolute added to population_frequencies.csv (",
                .ncov,
                " of ",
                nrow(freq),
                " row(s); the rest are acquisitions with no external total)"
            )

            # Per millilitre of blood, where the sheet gives the volume drawn. A
            # yield is the number of cells from one draw, and the volume can
            # differ between timepoints (18 and 27 mL, for example). cells/mL
            # removes this. It has its own column, and the yield is kept as
            # measured.
            if (!is.null(smap) && "blood_volume_ml" %in% names(smap)) {
                vol <- suppressWarnings(as.numeric(smap$blood_volume_ml))
                names(vol) <- smap$sample_id
                v <- unname(vol[freq$sample_id])
                v[!is.finite(v) | v <= 0] <- NA_real_
                freq$blood_volume_ml <- v
                freq$cells_per_ml <- freq$cells_absolute / v
                log_msg(
                    "  cells_per_ml added (",
                    sum(!is.na(freq$cells_per_ml)),
                    " row(s)); draw volumes ",
                    paste(sort(unique(stats::na.omit(v))), collapse = "/"),
                    " mL. Yields are NOT comparable between timepoints ",
                    "without this."
                )
            }
        }
    }
    list(total_counts = total_counts, freq = freq)
}

# Notes on the cuts behind each frequency.
add_cut_notes <- function(
    spec,
    smap,
    gates,
    bmap,
    overlaps,
    unc,
    thr_all,
    parent_cuts,
    spread_receivers,
    freq
) {
    if (!is.null(freq) && nrow(freq)) {
        freq$cuts_without_minimum <- population_cuts_without_minimum(
            freq,
            spec,
            thr_all,
            parent_cuts
        )
        freq$cut_above_positive_peak <- population_cuts_above_positive_peak(
            freq,
            spec,
            thr_all,
            parent_cuts
        )
        # A skipped CD45 gate makes every live cell the parent (--auto-fix-gates
        # in tissue with few leukocytes, or a panel without CD45): the
        # percentages are then of live cells, not of leukocytes.
        freq$parent_is_all_live <- vapply(
            as.character(freq$sample_id),
            function(s) {
                isTRUE(startsWith(
                    as.character(gates[[s]]$cd45_source %||% ""),
                    "skipped"
                ))
            },
            logical(1)
        )
        if (
            any(freq$parent_is_all_live[
                !freq$sample_id %in% declared_controls(smap)
            ])
        ) {
            log_msg(
                "WARNING the CD45 gate was skipped in ",
                length(unique(freq$sample_id[freq$parent_is_all_live])),
                " sample(s): their percentages are of all live cells, not of ",
                "leukocytes (parent_is_all_live in population_frequencies.csv)"
            )
        }
        .po <- population_overlaps(freq, overlaps)
        freq$overlaps_with <- .po$text
        freq$cut_unstable <- population_unstable_cuts(
            freq,
            spec,
            if (!is.null(unc)) unc$thresholds else NULL
        )
        # Named per population, because a reader of the frequency table looks
        # for a population. "Most samples" counts the study samples only; many
        # FMO or background controls would otherwise decide the result.
        .in_most <- function(flag) {
            k <- !freq$sample_id %in% declared_controls(smap)
            if (!any(k)) {
                k <- rep(TRUE, nrow(freq))
            }
            m <- tapply(flag[k], freq$population[k], mean)
            names(m)[!is.na(m) & m >= 0.5]
        }
        .cun <- .in_most(nzchar(freq$cut_unstable))
        if (length(.cun)) {
            log_msg(
                "NOTE ",
                length(.cun),
                " population(s) rest on a cut found in fewer than 80% ",
                "of resamples in most samples: ",
                paste(utils::head(.cun, 12), collapse = ", "),
                if (length(.cun) > 12) ", ..." else "",
                ". The data barely determine where they start (see ",
                "cut_unstable in population_frequencies.csv)"
            )
        }
        # More than a third: in the open data sets whose definitions are clean
        # the median largest share per population was 2-4.5%, and the
        # populations above a third were real ambiguities (pDC against
        # non-classical monocytes 80-87%, lung CD11c+ Siglec F+ CD64+ cells
        # against B cells).
        .pov <- .in_most(.po$max_share > 1 / 3)
        if (length(.pov)) {
            log_msg(
                "WARNING ",
                length(.pov),
                " population(s) share more than a third of their events ",
                "with a definition of another lineage in most samples: ",
                paste(utils::head(.pov, 12), collapse = ", "),
                ". Their frequencies are not a count of one cell type (see ",
                "overlaps_with in population_frequencies.csv)"
            )
        }
        freq$cut_on_spread_receiver <- population_cuts_on_spread_receivers(
            freq,
            spec,
            spread_receivers
        )
        .csr <- .in_most(nzchar(freq$cut_on_spread_receiver))
        if (length(.csr)) {
            log_msg(
                "NOTE ",
                length(.csr),
                " population(s) are defined by a tail-gate cut on a ",
                "channel that receives substantial spillover spreading: ",
                paste(utils::head(.csr, 12), collapse = ", "),
                if (length(.csr) > 12) ", ..." else "",
                ". Spread negative cells land above such a cut, so for an ",
                "'above' condition the frequency is an upper bound (see ",
                "cut_on_spread_receiver in population_frequencies.csv and ",
                "spreading_receivers.csv)"
            )
        }
        if (length(bmap)) {
            freq <- background_frequencies(freq, bmap, parent_cuts, spec)
        }
        # Named in the log where most of a population's samples rest on such a
        # cut.
        .cwm <- .in_most(nzchar(freq$cuts_without_minimum))
        if (length(.cwm)) {
            log_msg(
                "NOTE ",
                length(.cwm),
                " population(s) rest on a cut with no density minimum ",
                "(a tail gate) in most samples: ",
                paste(utils::head(.cwm, 12), collapse = ", "),
                if (length(.cwm) > 12) ", ..." else "",
                ". Their frequencies depend on where that convention puts the ",
                "cut; for rare functional populations set the cut on a ",
                "control (see cuts_without_minimum in ",
                "population_frequencies.csv)"
            )
        }
        .cap <- nzchar(freq$cut_above_positive_peak) &
            !freq$sample_id %in% declared_controls(smap)
        if (any(.cap)) {
            log_msg(
                "WARNING ",
                length(unique(freq$population[.cap])),
                " population(s) in ",
                length(unique(freq$sample_id[.cap])),
                " sample(s) use a cut above a main peak that ",
                "lies far above zero signal: ",
                paste(
                    utils::head(unique(freq$population[.cap]), 12),
                    collapse = ", "
                ),
                if (length(unique(freq$population[.cap])) > 12) ", ..." else "",
                ". Most cells may carry the marker and be counted as ",
                "negative; on conventional flow cytometry it can also be ",
                "autofluorescence. Check the gating page, and use an FMO or a ",
                "thresholds: entry (cut_above_positive_peak in ",
                "population_frequencies.csv)"
            )
        }
    }
    freq
}

# The frequency table, and the populations a panel cannot score.
write_frequencies <- function(opt, smap, anchors, pops, freq) {
    write.csv(
        freq,
        out_file(opt$outdir, "population_frequencies.csv"),
        row.names = FALSE
    )
    unlink(out_file(opt$outdir, "population_frequencies.partial.csv"))
    # The anchors' own frequencies: the technical error of staining, measurement
    # and gating together.
    by_batch <- opt[["batch_column", exact = TRUE]]
    if (!is.null(anchors) && !is.null(by_batch) && by_batch %in% names(smap)) {
        .af <- anchor_frequency_qc(
            freq,
            anchors,
            stats::setNames(as.character(smap[[by_batch]]), smap$sample_id)
        )
        if (!is.null(.af)) {
            write.csv(
                .af,
                out_file(opt$outdir, "anchor_frequencies.csv"),
                row.names = FALSE
            )
            log_msg(
                "wrote anchor_frequencies.csv (technical spread over the ",
                "batches: median CV ",
                round(stats::median(.af$cv_pct, na.rm = TRUE), 1),
                "%)"
            )
        }
    }

    unav <- do.call(
        rbind,
        lapply(names(pops), function(s) {
            u <- pops[[s]]$scored$unavailable
            if (!length(u)) {
                return(NULL)
            }
            data.frame(
                sample_id = s,
                population = names(u),
                reason = unlist(u),
                row.names = NULL,
                stringsAsFactors = FALSE
            )
        })
    )
    if (!is.null(unav)) {
        write.csv(
            unav,
            out_file(opt$outdir, "populations_unavailable.csv"),
            row.names = FALSE
        )
    }
    unav
}

# Median intensity per population and marker.
write_marker_mfi <- function(
    opt,
    reads,
    fpr,
    verdicts,
    transforms,
    pops,
    within_cut
) {
    mfi <- do.call(
        rbind,
        lapply(names(pops), function(s) {
            P <- pops[[s]]
            m <- P$scored$masks
            if (!length(m)) {
                return(NULL)
            }
            # Markers only. Scatter channels used as gates (SSC-A) are in tmat
            # on a log10 scale; they are not stained markers.
            tm <- P$tmat[,
                intersect(colnames(P$tmat), names(reads[[s]]$marker_cols)),
                drop = FALSE
            ]
            if (!ncol(tm)) {
                return(NULL)
            }
            do.call(
                rbind,
                lapply(names(m), function(nm) {
                    sel <- m[[nm]]
                    if (sum(sel) < 10L) {
                        return(NULL)
                    }
                    wc <- lapply(colnames(tm), function(mk) {
                        within_cut(s, nm, mk)
                    })
                    # is_control / qc_status added here so qc_pass_rows() can do
                    # its job on this table too. Without them a control tube's
                    # marker medians, real numbers describing an unstained
                    # sample, enter the differential-state tests and the
                    # phenotype heatmap silently, because qc_pass_rows() passes
                    # a table through unchanged when the columns it filters on
                    # are absent. The functional_markers table already carried
                    # both; this brings the MFI table in line with it. Strictly
                    # additive: two new columns, no row or value changes.
                    data.frame(
                        sample_id = s,
                        panel = fpr$assignment[[s]],
                        population = nm,
                        n_cells = sum(sel),
                        marker = colnames(tm),
                        median_asinh = apply(
                            tm[sel, , drop = FALSE],
                            2,
                            median
                        ),
                        pct_positive = vapply(
                            seq_along(wc),
                            function(i) {
                                100 * mean(tm[sel, i] > wc[[i]]$threshold)
                            },
                            numeric(1)
                        ),
                        pct_positive_cd45_cut = vapply(
                            colnames(tm),
                            function(mk) {
                                100 * mean(tm[sel, mk] > P$thresholds[[mk]])
                            },
                            numeric(1)
                        ),
                        positive_cut = vapply(
                            wc,
                            `[[`,
                            numeric(1),
                            "threshold"
                        ),
                        cut_scope = vapply(wc, `[[`, character(1), "scope"),
                        cut_source = vapply(wc, `[[`, character(1), "source"),
                        cut_needs_review = vapply(
                            wc,
                            `[[`,
                            logical(1),
                            "needs_review"
                        ),
                        is_control = isTRUE(verdicts[[s]]$is_control),
                        qc_status = verdicts[[s]]$qc_status %||% "pass",
                        row.names = NULL,
                        stringsAsFactors = FALSE
                    )
                })
            )
        })
    )
    # The same median in instrument units. The transforms are monotone, so the
    # inverse of median_asinh is the median intensity on the linear scale.
    # Scatter channels are on a log10 scale in tmat and are inverted as such
    # (see step 4).
    mfi_scatter <- unique(unlist(lapply(names(pops), function(s) {
        setdiff(colnames(pops[[s]]$tmat), names(reads[[s]]$marker_cols))
    })))
    if (!is.null(mfi) && nrow(mfi)) {
        .mfi_lin <- rep(NA_real_, nrow(mfi))
        for (.pn in unique(mfi$panel)) {
            .i <- which(mfi$panel == .pn)
            .mfi_lin[.i] <- mfi_back_transform(
                mfi$median_asinh[.i],
                mfi$marker[.i],
                transforms[[.pn]],
                scatter = mfi_scatter
            )
        }
        .at <- match("median_asinh", names(mfi))
        mfi <- data.frame(
            mfi[seq_len(.at)],
            mfi = signif(.mfi_lin, 6),
            mfi[-seq_len(.at)],
            check.names = FALSE,
            stringsAsFactors = FALSE
        )
    }
    write.csv(
        mfi,
        out_file(opt$outdir, "population_marker_mfi.csv"),
        row.names = FALSE
    )
    list(mfi = mfi, mfi_scatter = mfi_scatter)
}

# Positive cells for the functional markers.
#
# Functional marker blocks. population_marker_mfi.csv holds every marker in
# every population. This table applies the scope of each block (exhaustion
# outside monocytes, homing and activation in CD3+ subsets, HLA-DR/BTN in the
# monocyte subsets).
write_functional_markers <- function(
    opt,
    spec,
    blocks,
    fpr,
    verdicts,
    pops,
    within_cut
) {
    fx <- do.call(
        rbind,
        lapply(names(pops), function(s) {
            P <- pops[[s]]
            tm <- P$tmat
            m <- P$scored$masks
            if (!length(m)) {
                return(NULL)
            }
            do.call(
                rbind,
                lapply(names(blocks), function(bn) {
                    b <- blocks[[bn]]
                    mk_use <- intersect(b$markers, colnames(tm))
                    pop_use <- resolve_block_populations(b, spec, names(m))
                    if (!length(mk_use) || !length(pop_use)) {
                        return(NULL)
                    }
                    do.call(
                        rbind,
                        lapply(pop_use, function(nm) {
                            sel <- m[[nm]]
                            if (sum(sel) < 10L) {
                                return(NULL)
                            }
                            wc <- lapply(mk_use, function(k) {
                                within_cut(s, nm, k)
                            })
                            data.frame(
                                sample_id = s,
                                panel = fpr$assignment[[s]],
                                block = bn,
                                population = nm,
                                n_cells = sum(sel),
                                marker = mk_use,
                                median_asinh = vapply(
                                    mk_use,
                                    function(k) {
                                        median(tm[sel, k])
                                    },
                                    numeric(1)
                                ),
                                pct_positive = vapply(
                                    seq_along(mk_use),
                                    function(i) {
                                        100 *
                                            mean(
                                                tm[sel, mk_use[i]] >
                                                    wc[[i]]$threshold
                                            )
                                    },
                                    numeric(1)
                                ),
                                pct_positive_cd45_cut = vapply(
                                    mk_use,
                                    function(k) {
                                        100 *
                                            mean(tm[sel, k] > P$thresholds[[k]])
                                    },
                                    numeric(1)
                                ),
                                positive_cut = vapply(
                                    wc,
                                    `[[`,
                                    numeric(1),
                                    "threshold"
                                ),
                                cut_scope = vapply(
                                    wc,
                                    `[[`,
                                    character(1),
                                    "scope"
                                ),
                                cut_source = vapply(
                                    wc,
                                    `[[`,
                                    character(1),
                                    "source"
                                ),
                                cut_needs_review = vapply(
                                    wc,
                                    `[[`,
                                    logical(1),
                                    "needs_review"
                                ),
                                is_control = isTRUE(verdicts[[s]]$is_control),
                                qc_status = verdicts[[s]]$qc_status %||% "pass",
                                row.names = NULL,
                                stringsAsFactors = FALSE
                            )
                        })
                    )
                })
            )
        })
    )
    if (!is.null(fx)) {
        write.csv(
            fx,
            out_file(opt$outdir, "functional_markers.csv"),
            row.names = FALSE
        )
        log_msg(
            "wrote functional_markers.csv (",
            nrow(fx),
            " rows across ",
            length(unique(fx$block)),
            " blocks)"
        )
        # Distinguish the two reasons a block marker has no rows. Reporting both
        # as "absent from all panels" blames the panel for a marker it contains,
        # and sends the reader to the acquisition template instead of to the
        # gate spec.
        want_b <- unique(unlist(lapply(blocks, `[[`, "markers")))
        in_panel <- unique(unlist(lapply(pops, function(P) colnames(P$tmat))))
        miss_b <- setdiff(want_b, in_panel)
        empty_b <- setdiff(intersect(want_b, in_panel), unique(fx$marker))
        if (length(miss_b)) {
            log_msg(
                "NOTE functional markers absent from all panels: ",
                paste(sort(miss_b), collapse = ", ")
            )
        }
        if (length(empty_b)) {
            log_msg(
                "NOTE functional markers present in the panel but with no ",
                "reportable population (fewer than 10 cells in every scoped ",
                "population): ",
                paste(sort(empty_b), collapse = ", ")
            )
        }
    }
    fx
}

# Ratios of two populations.
write_ratios <- function(opt, ratios, all_cells, freq) {
    rt <- compute_population_ratios(freq, ratios)
    if (!is.null(rt)) {
        write.csv(
            rt,
            out_file(opt$outdir, "population_ratios.csv"),
            row.names = FALSE
        )
        log_msg(
            "wrote population_ratios.csv (",
            length(unique(rt$ratio)),
            " ratio(s), ",
            length(unique(rt$sample_id)),
            " sample(s))"
        )
    }

    if (length(all_cells)) {
        cu <- data.table::rbindlist(all_cells, use.names = TRUE, fill = TRUE)
        # One thread, see export_single_cell().
        data.table::fwrite(
            cu,
            out_file(opt$outdir, "cells_umap.csv"),
            nThread = 1L
        )
        log_msg("wrote cells_umap.csv (", nrow(cu), " cells)")

        # ---- optional FlowJo hand-off ----------------------------------------
        # Strictly ADDITIVE: everything above has already been written, and the
        # run continues to the group comparison below either way.
        #
        # Sourced rather than duplicated, and called with `cu` already in
        # memory, so the exporter cannot drift from the schema that just
        # produced it and the 13 MB CSV is not written and re-read for no
        # reason.
        #
        # tryCatch, not a bare call: a failure here (unwritable --flowjo-outdir,
        # a flowCore complaint about one odd sample) must not discard a
        # 40-minute run whose real outputs are already on disk. It degrades to a
        # warning.
        if (isTRUE(opt$flowjo_export)) {
            fj_dir <- opt$flowjo_outdir %||% out_dir(opt$outdir, "flowjo")
            tryCatch(
                {
                    export_flowjo_fcs(
                        cu,
                        fj_dir,
                        concat = !isTRUE(opt$flowjo_no_concat),
                        groups = !isTRUE(opt$flowjo_no_groups),
                        log = log_msg
                    )
                },
                error = function(e) {
                    log_msg(
                        "WARNING FlowJo export failed: ",
                        conditionMessage(e)
                    )
                    log_msg("        every default output above is unaffected")
                }
            )
        }
    }
    rt
}
