# Steps from the transform to the CD45 gate, and the choice of the controls.
# They are called in the order that pipeline.R gives; see run-state.R.

# The transform of one panel, with its cofactor.
#
# The transform is estimated from the biological samples alone; declared
# controls are gated on it but do not set it. See transform_samples().
fit_panel_transform <- function(
    opt,
    cfg,
    smap,
    reads,
    cofactors,
    transforms,
    p,
    sids
) {
    tsids <- transform_samples(sids, smap)
    if (length(tsids) < length(sids)) {
        log_msg(
            p$name,
            ": transform estimated from ",
            length(tsids),
            " sample(s); ",
            length(sids) - length(tsids),
            " declared control(s) left out of the estimate"
        )
    }
    # Cofactor sources, in priority order: an explicit --cofactor, a value
    # recorded in the config, then derivation from the data. Derivation now
    # pools across samples by default (derive_cofactor_pooled) instead of
    # trusting whichever file sorted first, see that function for why, and
    # pass --cofactor-from-first-sample to restore the previous behaviour
    # exactly. opt[["cofactor", exact = TRUE]], never opt$cofactor, see the dest
    # comment on --cofactor-from-first-sample for what partial matching did
    # here.
    .cf_opt <- opt[["cofactor", exact = TRUE]]
    .cells <- !isTRUE(opt$all_events_cofactor)
    cf <- .cf_opt %||%
        cfg$transform$cofactor$derived_from_batch[[p$name]] %||%
        (if (isTRUE(opt$first_sample_cofactor)) {
            derive_cofactor(
                reads[[tsids[1]]]$exprs,
                reads[[tsids[1]]]$marker_cols,
                rows = if (.cells) cofactor_rows(reads[[tsids[1]]])
            )
        } else {
            derive_cofactor_pooled(reads, tsids, cells = .cells)
        })
    # A cofactor of zero or less is not a setting, it is a bug upstream: the
    # transform is asinh(x / cofactor), so it yields Inf for every marker and
    # every downstream threshold. Fail here, naming the value, rather than let
    # it propagate into 25 identical "no separable CD45+ mode" verdicts.
    if (!is.finite(cf) || cf <= 0) {
        stop(
            "cofactor for panel '",
            p$name,
            "' resolved to ",
            format(cf),
            ", which cannot be used: the arcsinh transform divides by it. ",
            "Pass a positive --cofactor, or omit it to derive one from the ",
            "data."
        )
    }
    cofactors[[p$name]] <- cf
    if (is.null(.cf_opt) && !is.null(.cab <- cofactor_at_bound(cf))) {
        log_msg("  WARNING ", p$name, ": ", .cab)
    }

    # The transform every later step applies. Built once per panel and threaded
    # through, so gating, scoring, embedding and the figures all use the same
    # one and none of them has to know which it is. Logicle parameters are
    # pooled over the panel for the reason given in transform-methods.R: a
    # per-file fit puts every sample on its own ruler and makes the
    # cross-sample comparisons this package exists for meaningless.
    tmethod <- opt$transform %||% "arcsinh"
    transforms[[p$name]] <- if (identical(tmethod, "logicle")) {
        lp <- derive_logicle_pooled(
            reads,
            tsids,
            m = opt$logicle_m %||% 4.5,
            seed = opt$seed %||% 42L
        )
        if (is.null(lp)) {
            stop("panel '", p$name, "': no logicle parameters could be derived")
        }
        log_msg(sprintf(
            "%s: logicle transform, %d marker(s), pooled over %d sample(s)",
            p$name,
            length(lp),
            attr(lp, "n_samples_pooled") %||% NA
        ))
        make_transform("logicle", logicle = lp)
    } else {
        # Per-marker cofactors where asked for and derivable; a supplied
        # --cofactor is a decision to use one value, and is respected as one.
        .pm <- if (isTRUE(opt$per_marker_cofactor) && is.null(.cf_opt)) {
            attr(cf, "per_marker_negative")
        } else {
            NULL
        }
        make_transform(tmethod, cofactor = cf, per_marker = .pm)
    }
    .pmu <- transforms[[p$name]]$params$per_marker
    if (length(.pmu)) {
        log_msg(
            p$name,
            ": per-marker cofactors for ",
            length(.pmu),
            " marker(s), ",
            round(min(.pmu)),
            " to ",
            round(max(.pmu)),
            " (median ",
            round(stats::median(.pmu)),
            "); the panel value below is used for any marker without one"
        )
    }
    log_msg(
        p$name,
        ": cofactor ",
        round(cf, 1),
        if (!is.null(.cf_opt)) {
            " (supplied)"
        } else if (isTRUE(opt$first_sample_cofactor)) {
            paste0(" (derived from ", tsids[1], " only)")
        } else {
            paste0(
                " (median of ",
                attr(cf, "n_samples") %||% 1L,
                " per-sample derivations). To rerun only some of these ",
                "samples on the same scale, pass --cofactor ",
                format(as.numeric(cf), digits = 15)
            )
        }
    )
    list(cf = cf, cofactors = cofactors, transforms = transforms)
}

# The scatter, singlet, viability and CD45 gates of one sample.
gate_sample <- function(
    opt,
    spec,
    cfg_thr,
    cfg_ovr,
    fmo_map,
    fmo_group,
    min_cd45,
    min_live,
    mad_k,
    smap,
    reads,
    gates,
    verdicts,
    transforms,
    p,
    cf,
    s
) {
    log_msg("gating ", s)
    rd <- reads[[s]]
    .dead_side <- viability_dead_side(
        opt$viability_dead_side,
        opt$viability_marker
    )
    declared <- if (!is.null(smap) && "is_control" %in% names(smap)) {
        isTRUE(smap$is_control[smap$file == rd$file][1])
    } else {
        NA
    }
    # A declared FMO of the viability dye, as the reference for its cut.
    .vmk <- suppressWarnings(detect_viability_marker(
        names(rd$marker_cols),
        opt$viability_marker
    ))
    .vfs <- if (!is.null(.vmk) && length(.vmk) == 1L) {
        fmo_for_sample(fmo_map, s, .vmk, fmo_group)
    } else {
        NA_character_
    }
    .vfmo <- if (
        !is.na(.vfs) &&
            !is.null(reads[[.vfs]]$exprs) &&
            .vmk %in% names(reads[[.vfs]]$marker_cols)
    ) {
        tryCatch(
            {
                .fsb <- cell_and_singlet_gates(
                    reads[[.vfs]],
                    k = mad_k
                )$singlet$mask
                reads[[.vfs]]$exprs[.fsb, reads[[.vfs]]$marker_cols[[.vmk]]]
            },
            error = function(e) NULL
        )
    }
    if (!is.null(.vfmo)) {
        log_msg(
            "  viability FMO ",
            .vfs,
            " (",
            length(.vfmo),
            " singlets) is the reference for ",
            .vmk
        )
    }
    g <- apply_gate_hierarchy(
        rd,
        cf,
        cfg_thr,
        control_ref = NULL,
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
            detect_viability_marker(names(rd$marker_cols), opt$viability_marker)
        )
    )
    v <- staining_verdict(
        g,
        declared,
        min_cd45 * 1,
        force_include = isTRUE(opt$include_qc_failed),
        min_live_pct = min_live
    )
    log_msg("  ", v$verdict)
    gates[[s]] <- g
    verdicts[[s]] <- v
    list(gates = gates, verdicts = verdicts)
}

# Adds the test behind the scatter gate to scatter_core.csv.
#
# The debris test behind the FSC-A cut of each file, beside its scatter core;
# see scatter_debris_test().
add_debris_test <- function(opt, core, gates) {
    if (!is.null(core) && nrow(core)) {
        .dtc <- function(s, f) {
            v <- gates[[s]]$scatter_gate$debris_test[[f]]
            if (is.null(v) || !length(v)) NA else v[[1]]
        }
        core$fsc_cut_source <- vapply(
            core$sample_id,
            function(s) {
                as.character(
                    gates[[s]]$scatter_gate$fsc_source %||% NA_character_
                )
            },
            character(1)
        )
        core$debris_test_signal <- vapply(
            core$sample_id,
            function(s) {
                as.character(.dtc(s, "signal"))
            },
            character(1)
        )
        core$debris_test_share <- round(
            vapply(
                core$sample_id,
                function(s) {
                    as.numeric(.dtc(s, "share"))
                },
                numeric(1)
            ),
            4
        )
        core$stained_below <- round(
            vapply(
                core$sample_id,
                function(s) {
                    as.numeric(.dtc(s, "below"))
                },
                numeric(1)
            ),
            4
        )
        core$stained_above <- round(
            vapply(
                core$sample_id,
                function(s) {
                    as.numeric(.dtc(s, "above"))
                },
                numeric(1)
            ),
            4
        )
        try(
            write.csv(
                core,
                out_file(opt$outdir, "scatter_core.csv"),
                row.names = FALSE
            ),
            silent = TRUE
        )
    }
    core
}

# Names the samples that failed the staining check.
report_failed_samples <- function(opt, verdicts) {
    n_failed <- sum(vapply(
        verdicts,
        function(v) {
            identical(v$qc_status, "failed")
        },
        logical(1)
    ))
    if (n_failed) {
        log_msg(
            n_failed,
            " sample(s) failed staining QC and were EXCLUDED but not ",
            "used as reference (declared samples, not controls)"
        )
    }
    if (isTRUE(opt$include_qc_failed)) {
        n_forced <- sum(vapply(
            verdicts,
            function(v) {
                grepl("included anyway", v$verdict %||% "", fixed = TRUE)
            },
            logical(1)
        ))
        if (n_forced) {
            log_msg(
                "NOTE --include-qc-failed forced ",
                n_forced,
                " sample(s) that would otherwise have failed staining QC into ",
                "gating/UMAP/frequencies, see staining_qc.csv for which, and ",
                "treat their numbers as unreliable"
            )
        }
    }
    invisible(NULL)
}

# The controls that can be the unstained reference of a panel.
#
# A control is used only when the sheet declares it.
#
# staining_verdict() reads a missing is_control column as "may be a control".
# Without this rule, a sample whose CD45 gate found no density minimum could
# become the unstained reference of its panel, and every threshold would be
# the 99.5th percentile of a stained sample. In one cohort this gave T cells
# at 0.034% of CD45+, less than a hundredth of the correct value, without an
# error.
#
# --discover-controls infers controls for cohorts with unlabelled unstained
# tubes.
choose_references <- function(opt, fmo_map, min_cd45, smap, gates, verdicts) {
    declared_control <- !is.null(smap) &&
        "is_control" %in% names(smap) &&
        any(vapply(smap$is_control, isTRUE, logical(1)))
    discovered <- names(verdicts)[vapply(
        verdicts,
        function(v) {
            isTRUE(v$is_reference)
        },
        logical(1)
    )]
    trust_discovered <- declared_control || isTRUE(opt$discover_controls)

    if (length(discovered) && !trust_discovered) {
        log_msg(
            "NOTE ",
            length(discovered),
            " sample(s) failed staining QC and would ",
            "have been used as the unstained reference for every threshold: ",
            paste(discovered, collapse = ", ")
        )
        log_msg(
            "  the sheet declares no control, so they are treated as FAILED ",
            "samples instead and each threshold is derived from its own ",
            "sample."
        )
        log_msg(
            "  if one of them IS an unstained tube, declare it with ",
            "is_control=TRUE in the sheet, or pass --discover-controls."
        )
        for (s in discovered) {
            verdicts[[s]]$is_reference <- FALSE
            verdicts[[s]]$is_control <- FALSE
            verdicts[[s]]$qc_status <- if (isTRUE(opt$include_qc_failed)) {
                "pass"
            } else {
                "failed"
            }
            verdicts[[s]]$include <- isTRUE(opt$include_qc_failed)
            verdicts[[s]]$verdict <- paste0(
                verdicts[[s]]$verdict,
                " [no control declared in the sheet, so NOT used as a ",
                "reference]"
            )
        }
        discovered <- character(0)
    }

    # A declared control is the reference only if it is unstained. An FMO or a
    # full stain is declared a control to keep it out of the statistics, but it
    # is stained and would place the cuts too high. See reference_controls().
    if (length(discovered)) {
        .rc <- reference_controls(
            discovered,
            gates,
            fmo_tubes = if (!is.null(fmo_map)) {
                unique(fmo_map$sample_id)
            } else {
                character(0)
            },
            min_cd45_pct = min_cd45 * 1
        )
        for (s in names(.rc$refused)) {
            verdicts[[s]]$is_reference <- FALSE
            verdicts[[s]]$verdict <- paste0(
                verdicts[[s]]$verdict,
                " [not the unstained reference: ",
                .rc$refused[[s]],
                "]"
            )
            log_msg(
                "NOTE declared control ",
                s,
                " is not used as the unstained reference: ",
                .rc$refused[[s]]
            )
        }
        discovered <- .rc$keep
    }
    list(discovered = discovered, verdicts = verdicts)
}

# Batch anchors are gated and embedded, and kept out of every statistic.
#
# An anchor is one donor measured again in every batch. It is gated, scored and
# embedded like a sample and belongs in no statistic, where it would count as
# one subject per batch.
mark_anchors <- function(smap, verdicts) {
    anchors <- anchor_samples(smap)
    if (!is.null(anchors)) {
        for (s in intersect(anchors$sample_id, names(verdicts))) {
            if (identical(verdicts[[s]]$qc_status %||% "pass", "pass")) {
                verdicts[[s]]$qc_status <- "anchor"
                verdicts[[s]]$verdict <- paste0(
                    verdicts[[s]]$verdict,
                    " [anchor, kept out of statistics]"
                )
            }
        }
        log_msg(
            nrow(anchors),
            " anchor sample(s), kept out of every statistic: ",
            paste(
                sprintf(
                    "set %s (%s) x%d",
                    names(table(anchors$set)),
                    anchors$role[match(names(table(anchors$set)), anchors$set)],
                    as.integer(table(anchors$set))
                ),
                collapse = ", "
            )
        )
    }
    list(anchors = anchors, verdicts = verdicts)
}

# The unstained reference of each panel.
reference_per_panel <- function(fpr, bead_controls, ctrl_by_panel, discovered) {
    discovered <- setdiff(discovered, bead_controls)
    for (s in discovered) {
        pn <- fpr$assignment[[s]]
        if (is.null(ctrl_by_panel[[pn]])) ctrl_by_panel[[pn]] <- s
    }
    if (length(ctrl_by_panel)) {
        log_msg(
            "control reference per panel: ",
            paste(
                names(ctrl_by_panel),
                unlist(ctrl_by_panel),
                sep = "=",
                collapse = ", "
            )
        )
        log_msg(
            "  every threshold in these panel(s) is the 99.5th percentile of ",
            "that sample. Check thresholds_used.csv: a 'source' of ",
            "control_q995 on most markers, with frequencies far below what ",
            "the panel should yield, means the reference is not an unstained ",
            "tube."
        )
        log_msg(
            "  an unstained tube carries no spreading from the panel's other ",
            "fluorochromes, so a control_q995 cut is PERMISSIVE on any ",
            "channel that receives spreading, as an fmm_q995 cut is. An FMO ",
            "is the reference for those channels (see ",
            "spreading_receivers.csv)."
        )
    }
    ctrl_by_panel
}

# Writes what --auto-fix-gates changed.
#
# Written whenever any gate was adjusted, so the change is stated in a file
# rather than left to be inferred from a count that moved. A run without the
# flag collects nothing here and writes no file.
report_gate_changes <- function(opt, gates) {
    gadj <- do.call(
        rbind,
        lapply(names(gates), function(s) gates[[s]]$gate_adjustments)
    )
    if (!is.null(gadj) && nrow(gadj)) {
        write.csv(
            gadj,
            out_file(opt$outdir, "gate_adjustments.csv"),
            row.names = FALSE
        )
        .bygate <- table(gadj$gate)
        log_msg(
            "wrote gate_adjustments.csv (",
            nrow(gadj),
            " gate(s) skipped across ",
            length(unique(gadj$sample_id)),
            " sample(s): ",
            paste(
                sprintf("%s x%d", names(.bygate), as.integer(.bygate)),
                collapse = ", "
            ),
            ")"
        )
        log_msg(
            "  --auto-fix-gates is ON: every count below differs from a run ",
            "without it. The gates listed rested on a quantile fallback, ",
            "which fixes retention by construction rather than measuring it."
        )
    } else if (isTRUE(opt$auto_fix_gates)) {
        log_msg(
            "--auto-fix-gates: every hierarchy gate rested on a density ",
            "minimum; nothing to adjust"
        )
    }
    gadj
}

# The scatter gate and the marker densities of each sample.
#
# The scale every intensity figure is drawn on; under logicle the values are
# not arcsinh values, and the axes have to say so.
draw_gate_diagnostics <- function(
    opt,
    reads,
    fpr,
    gates,
    verdicts,
    recon,
    transforms
) {
    scale_lab <- local({
        l <- unique(vapply(
            transforms,
            function(t) t$label %||% "transformed intensity",
            ""
        ))
        if (length(l) == 1L) l else "transformed intensity"
    })
    for (s in names(gates)) {
        g <- gates[[s]]
        rd <- reads[[s]]
        lin <- intersect(
            c("CD3", "CD4", "CD8", "CD14", "CD19", "CD56", "HLA-DR"),
            names(rd$marker_cols)
        )
        .tr <- transforms[[fpr$assignment[[s]]]] %||%
            make_transform("arcsinh", cofactor = g$cofactor)
        dens <- lapply(lin, function(m) {
            .tr$fn(rd$exprs[g$masks$cd45_pos, rd$marker_cols[[m]]], m)
        })
        names(dens) <- lin
        recon[[s]] <- list(
            sample_id = s,
            panel = fpr$assignment[[s]],
            verdict = verdicts[[s]]$verdict,
            is_control = isTRUE(verdicts[[s]]$is_control),
            qc_status = verdicts[[s]]$qc_status %||% "pass",
            cd45_source = g$cd45_source %||% NA_character_,
            fsc_log10 = g$scatter_gate$fsc_log10,
            ssc_log10 = g$scatter_gate$ssc_log10,
            cd45 = g$cd45_x,
            axis_labels = g$scatter_gate$axis_labels,
            gate = g$scatter_gate[c("fsc_lo", "fsc_hi", "ssc_lo", "ssc_hi")],
            cd45_threshold = g$cd45_threshold,
            marker_densities = dens
        )
    }
    fig_recon_diagnostics(
        recon,
        out_file(opt$outdir, "recon_diagnostics.png"),
        scale_label = scale_lab
    )
    list(scale_lab = scale_lab, recon = recon)
}

# What the cleanup of mass cytometry files kept.
report_mass_cleanup <- function(opt, reads, gates) {
    if (is_mass_run(opt)) {
        .me <- mass_event_tables(reads, gates)
        write.csv(
            .me$samples,
            out_file(opt$outdir, "mass_events.csv"),
            row.names = FALSE
        )
        if (!is.null(.me$cuts)) {
            write.csv(
                .me$cuts,
                out_file(opt$outdir, "mass_cuts.csv"),
                row.names = FALSE
            )
        }
        log_msg(
            "wrote mass_events.csv and mass_cuts.csv (median of samples: ",
            stats::median(.me$samples$pct_bead),
            "% bead events, ",
            stats::median(.me$samples$pct_cells),
            "% cells, ",
            stats::median(.me$samples$pct_singlets_of_cells),
            "% of them singlets)"
        )
        .nn <- .me$samples$sample_id[!startsWith(.me$samples$normalised, "yes")]
        if (length(.nn)) {
            log_msg(
                "  WARNING ",
                length(.nn),
                " file(s) do not say they were bead-normalised: ",
                paste(utils::head(.nn, 5), collapse = ", "),
                ". Intensities are not comparable between files that were not"
            )
        }
        .bd <- .me$samples[which(.me$samples$bead_drift > 1.3), , drop = FALSE]
        if (nrow(.bd)) {
            log_msg(
                "  WARNING the beads' signal changed by more than 1.3-fold ",
                "within ",
                nrow(.bd),
                " acquisition(s) (bead_drift): ",
                paste(.bd$sample_id, collapse = ", "),
                ". Normalise these files again"
            )
        }
    }
    invisible(NULL)
}
