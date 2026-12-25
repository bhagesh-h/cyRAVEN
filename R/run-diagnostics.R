# Steps that compare batches, days, repeated samples and manual gates.
# They are called in the order that pipeline.R gives; see run-state.R.

# Frequencies per batch.
#
# Separate from the batch diagnostics, which ask whether the EMBEDDING
# separates by batch. This asks whether the reported numbers do.
draw_batches <- function(opt, smap, freq) {
    by_batch <- opt[["batch_column", exact = TRUE]]
    if (!is.null(by_batch) && !is.null(smap) && by_batch %in% names(smap)) {
        ext_ok("populations by batch", {
            .sidb <- as.character(smap$sample_id %||% smap$file)
            fig_populations_by_batch(
                freq,
                stats::setNames(as.character(smap[[by_batch]]), .sidb),
                out_file(opt$outdir, "populations_by_batch.png")
            )
        })
    }
    by_batch
}

# Agreement with manual gates, cell by cell.
compare_manual_cells <- function(opt, reads, gates, pops) {
    if (!is.null(opt[["manual_membership", exact = TRUE]])) {
        ext_ok("cell by cell agreement with manual gating", {
            .mm <- read_manual_membership(opt$manual_membership)
            .me <- manual_membership_tables(
                .mm,
                reads,
                gates,
                pops,
                opt[["manual_map", exact = TRUE]]
            )
            if (length(.me$missing)) {
                log_msg(
                    "  NOTE ",
                    length(.me$missing),
                    " manual membership file(s) match no FCS file: ",
                    paste(utils::head(.me$missing, 5), collapse = ", ")
                )
            }
            if (is.null(.me$events)) {
                log_msg(
                    "  WARNING no manual population could be compared; check ",
                    "the names in --manual-map"
                )
            } else {
                write.csv(
                    .me$events,
                    out_file(opt$outdir, "manual_agreement_events.csv"),
                    row.names = FALSE
                )
                .nr <- sum(.me$events$status != "compared")
                if (.nr) {
                    log_msg(
                        "  NOTE ",
                        .nr,
                        " gate(s) not compared: their counts differ from the ",
                        "workspace's own by more than 0.5% of the parent"
                    )
                }
                .f <- sort(tapply(
                    .me$events$f1,
                    .me$events$cyraven_population,
                    stats::median,
                    na.rm = TRUE
                ))
                log_msg(
                    "wrote manual_agreement_events.csv (",
                    nrow(.me$events),
                    " comparisons). Median F1, lowest first: ",
                    paste(
                        sprintf("%s %.2f", names(.f), .f)[seq_len(min(
                            6L,
                            length(.f)
                        ))],
                        collapse = ", "
                    )
                )
            }
        })
    }
    invisible(NULL)
}

# Agreement with manual frequencies.
compare_manual_frequencies <- function(opt, freq) {
    if (!is.null(opt$manual_frequencies) && !is.null(freq)) {
        ext_ok("agreement with manual gating", {
            .man <- read_manual_frequencies(
                opt$manual_frequencies,
                opt$manual_map
            )
            .ag <- manual_agreement(qc_pass_rows(freq), .man)
            if (!is.null(.ag$populations)) {
                write.csv(
                    .ag$populations,
                    out_file(opt$outdir, "manual_agreement.csv"),
                    row.names = FALSE
                )
                write.csv(
                    .ag$samples,
                    out_file(opt$outdir, "manual_agreement_samples.csv"),
                    row.names = FALSE
                )
                log_msg(
                    "wrote manual_agreement.csv (",
                    nrow(.ag$populations),
                    " population(s); median absolute error ",
                    signif(stats::median(.ag$populations$median_abs_error), 3),
                    " points)"
                )
            }
            if (nrow(.ag$unmatched)) {
                write.csv(
                    .ag$unmatched,
                    out_file(opt$outdir, "manual_agreement_unmatched.csv"),
                    row.names = FALSE
                )
                log_msg(
                    "  NOTE ",
                    nrow(.ag$unmatched),
                    " manual population(s) not compared; ",
                    "see manual_agreement_unmatched.csv"
                )
            }
        })
    }
    invisible(NULL)
}

# The samples relative to one another.
draw_sample_similarity <- function(
    opt,
    smap,
    fpr,
    gates,
    verdicts,
    pops,
    mfi,
    group_of,
    by_batch
) {
    ext_ok("sample ordination", {
        .clr <- tryCatch(
            clr_frequencies(qc_pass_rows(exclusive_label_frequencies(
                pops,
                gates,
                verdicts,
                fpr$assignment
            ))),
            error = function(e) NULL
        )
        .ord <- sample_ordination(.clr, mfi)
        if (!is.null(.ord)) {
            write.csv(
                .ord,
                out_file(opt$outdir, "sample_ordination.csv"),
                row.names = FALSE
            )
            .sidb <- if (!is.null(smap)) {
                as.character(smap$sample_id %||% smap$file)
            } else {
                NULL
            }
            .bo <- if (
                !is.null(by_batch) &&
                    !is.null(smap) &&
                    by_batch %in% names(smap)
            ) {
                stats::setNames(as.character(smap[[by_batch]]), .sidb)
            } else {
                NULL
            }
            fig_sample_ordination(
                .ord,
                out_file(opt$outdir, "sample_ordination.png"),
                group_of = group_of,
                batch_of = .bo
            )
        }
    })
    invisible(NULL)
}

# The paired comparison of repeated samples.
compare_paired <- function(opt, smap, patients, freq, clin_opt) {
    if (!is.null(opt$paired_column) && !is.null(freq) && TRUE) {
        ext_ok("paired comparison", {
            # The pairing and condition columns may live in either metadata
            # table; look in both rather than making the user remember which.
            .col_of <- function(cn) {
                if (
                    !is.null(smap) &&
                        cn %in% names(smap) &&
                        "sample_id" %in% names(smap)
                ) {
                    return(setNames(as.character(smap[[cn]]), smap$sample_id))
                }
                if (
                    !is.null(patients) &&
                        cn %in% names(patients) &&
                        !is.null(smap) &&
                        all(c("sample_id", "patient_id") %in% names(smap))
                ) {
                    r <- match(
                        norm_id(smap$patient_id),
                        norm_id(patients$patient_id)
                    )
                    return(setNames(
                        as.character(patients[[cn]][r]),
                        smap$sample_id
                    ))
                }
                NULL
            }
            pr <- .col_of(opt$paired_column)
            cd <- if (!is.null(opt$condition_column)) {
                .col_of(opt$condition_column)
            } else {
                NULL
            }
            if (is.null(pr)) {
                log_msg(
                    "  NOTE --paired-column '",
                    opt$paired_column,
                    "' not found in the sample map or patient table; paired ",
                    "test skipped"
                )
            } else if (is.null(cd)) {
                log_msg(
                    "  NOTE --paired-column needs --condition-column (which ",
                    "condition each member of a pair is); paired test skipped"
                )
            } else {
                ps <- stats_paired_comparison(freq, pr, cd)
                if (!is.null(ps)) {
                    write.csv(
                        ps,
                        out_file(opt$outdir, "paired_comparison_stats.csv"),
                        row.names = FALSE
                    )
                    np <- tapply(ps$n_pairs, ps$comparison_condition, max)
                    log_msg(
                        "wrote paired_comparison_stats.csv (",
                        nrow(ps),
                        " tests; pairs: ",
                        paste0(
                            names(np),
                            " vs ",
                            ps$reference_condition[1],
                            " ",
                            np,
                            collapse = ", "
                        ),
                        "; ",
                        sum(ps$n_incomplete_pairs_dropped),
                        " incomplete pair-slots dropped)"
                    )
                } else {
                    log_msg(
                        "  NOTE paired test produced nothing, check that ",
                        "every pairing unit has at least two conditions and ",
                        "at least 3 complete pairs exist"
                    )
                }
                # Trajectories, one line per patient across the conditions. They
                # are drawn also when the test above gave no result for lack of
                # complete pairs. The colour is the first clinical column with
                # two levels, such as an outcome. A numeric score has too many
                # values for colours.
                .oc <- NULL
                .ocn <- "outcome"
                .clin_names <- if (!is.null(clin_opt) && nzchar(clin_opt)) {
                    trimws(strsplit(clin_opt, ",")[[1]])
                } else {
                    character(0)
                }
                for (cn in .clin_names) {
                    v <- .col_of(cn)
                    if (is.null(v)) {
                        next
                    }
                    u <- unique(stats::na.omit(trimws(as.character(v))))
                    if (length(u) == 2L) {
                        .oc <- v
                        .ocn <- cn
                        break
                    }
                }
                fig_clinical_trajectory(
                    freq,
                    cd,
                    pr,
                    out_file(opt$outdir, "population_trajectories.png"),
                    outcome_of = .oc,
                    outcome_name = .ocn
                )
            }
        })
    }
    invisible(NULL)
}

# Cuts that differ between the groups.
report_threshold_drift <- function(
    opt,
    spec,
    scale_lab,
    thr_all,
    group_of,
    grouped
) {
    if (
        !isTRUE(opt$no_threshold_drift) && grouped && !is.null(thr_all) && TRUE
    ) {
        ext_ok("threshold drift", {
            td <- stats_threshold_drift(thr_all, group_of, spec = spec)
            if (!is.null(td)) {
                write.csv(
                    td,
                    out_file(opt$outdir, "threshold_drift_stats.csv"),
                    row.names = FALSE
                )
                nfl <- sum(grepl("^FLAGGED", td$drift_flag))
                log_msg(
                    "wrote threshold_drift_stats.csv (",
                    nrow(td),
                    " markers; ",
                    nfl,
                    " flagged)"
                )
                if (nfl > 0) {
                    log_msg(
                        "  NOTE ",
                        nfl,
                        " marker(s) have per-sample thresholds that differ ",
                        "systematically by cohort. For the populations they ",
                        "define, part of any abundance difference is a ",
                        "difference in the DEFINITION, not in the biology."
                    )
                }
            }
            # The cuts are on each panel's transform; under logicle they are not
            # arcsinh values.
            fig_threshold_drift(
                thr_all,
                out_file(opt$outdir, "threshold_drift.png"),
                group_of = group_of,
                stats = td,
                reference = opt$reference_group,
                y_label = paste0("derived threshold (", scale_lab, ")")
            )
        })
    }
    invisible(NULL)
}

# The days on which the samples were measured.
#
# Which groups, visits and controls were acquired on which day. Read from the
# headers, so it runs with or without an embedding and with or without a
# declared batch column; it changes no cut and no test. See
# acquisition-design.R for why the day, not Cramer's V alone, is reported.
describe_acquisition_days <- function(opt, smap, reads, verdicts, group_of) {
    acq_dates <- NULL
    acq_design <- NULL
    if (length(reads)) {
        ext_ok("acquisition design", {
            acq_dates <- acquisition_dates(reads)
            .smap_col <- function(cn) {
                if (
                    !is.null(cn) &&
                        !is.null(smap) &&
                        cn %in% names(smap) &&
                        "sample_id" %in% names(smap)
                ) {
                    setNames(as.character(smap[[cn]]), smap$sample_id)
                } else {
                    NULL
                }
            }
            acq_design <- acquisition_design(
                acq_dates,
                is_control = vapply(
                    names(reads),
                    function(s) {
                        isTRUE(verdicts[[s]]$is_control)
                    },
                    logical(1)
                ),
                group_of = group_of,
                timepoint_of = .smap_col("timepoint"),
                batch_of = .smap_col(opt$batch_column),
                batch_name = opt$batch_column %||% "batch",
                reference = opt$reference_group
            )
            if (!is.null(acq_design)) {
                write.csv(
                    acq_design$table,
                    out_file(opt$outdir, "acquisition_design.csv"),
                    row.names = FALSE
                )
                write.csv(
                    acq_design$checks,
                    out_file(opt$outdir, "acquisition_design_checks.csv"),
                    row.names = FALSE
                )
                log_msg(
                    "wrote acquisition_design.csv (",
                    nrow(acq_design$table),
                    " acquisition date(s)) and acquisition_design_checks.csv"
                )
                .ck <- acq_design$checks
                for (.i in seq_len(nrow(.ck))) {
                    .warn <- (.ck$check[.i] == "shared_dates" &&
                        .ck$value[.i] == 0) ||
                        .ck$check[.i] %in%
                            c(
                                "outside_reference_dates",
                                "declared_batch_spans_dates",
                                "dates_unparsed"
                            )
                    log_msg("  ", if (.warn) "NOTE " else "", .ck$statement[.i])
                }
            }
        })
    }
    list(acq_dates = acq_dates, acq_design = acq_design)
}

# Drift over time inside the reference group.
#
# Batches compare everyone; inside one group a trend with date is the
# instrument or the reagents. Descriptive: never gated on. See
# drift-over-time.R.
report_calendar_drift <- function(
    opt,
    smap,
    scale_lab,
    thr_all,
    freq,
    mfi,
    group_of,
    gcol,
    acq_dates
) {
    if (!is.null(acq_dates)) {
        ext_ok("drift over time", {
            .dts <- parse_fcs_date(acq_dates)
            names(.dts) <- names(acq_dates)
            tp_of <- if (
                !is.null(smap) &&
                    all(c("sample_id", "timepoint") %in% names(smap))
            ) {
                setNames(as.character(smap$timepoint), smap$sample_id)
            } else {
                NULL
            }
            dot <- drift_over_time(
                .dts,
                thr = thr_all,
                freq = freq,
                mfi = mfi,
                group_of = group_of,
                reference = opt$reference_group,
                timepoint_of = tp_of,
                group_is_timepoint = identical(gcol, "timepoint"),
                seed = opt$seed %||% 42L
            )
            if (is.null(dot$table)) {
                log_msg("  drift over time not described: ", dot$reason)
            } else {
                write.csv(
                    dot$table,
                    out_file(opt$outdir, "drift_over_time.csv"),
                    row.names = FALSE
                )
                if (nrow(dot$outside)) {
                    write.csv(
                        dot$outside,
                        out_file(opt$outdir, "drift_over_time_outside.csv"),
                        row.names = FALSE
                    )
                }
                .top <- dot$table[
                    dot$table$interval_excludes_zero,
                    ,
                    drop = FALSE
                ]
                log_msg(
                    "wrote drift_over_time.csv (",
                    dot$rule,
                    ", ",
                    length(dot$samples),
                    " samples, ",
                    dot$date_range[1],
                    " to ",
                    dot$date_range[2],
                    "; ",
                    nrow(.top),
                    " of ",
                    nrow(dot$table),
                    " features with a slope interval excluding zero)"
                )
                for (.i in seq_len(min(3L, nrow(.top)))) {
                    log_msg(
                        "  ",
                        .top$feature_type[.i],
                        " ",
                        paste(
                            stats::na.omit(c(
                                .top$population[.i],
                                .top$marker[.i]
                            )),
                            collapse = " / "
                        ),
                        ": rho ",
                        .top$spearman_rho[.i],
                        ", ",
                        .top$change_over_span_sd[.i],
                        " SD over ",
                        .top$span_days[.i],
                        " days"
                    )
                }
                if (nrow(dot$outside)) {
                    log_msg(
                        "  NOTE ",
                        nrow(dot$outside),
                        " sample(s) of other groups were acquired outside ",
                        "these dates (drift_over_time_outside.csv); the trend ",
                        "cannot be carried over to them"
                    )
                }
                if (!is.null(thr_all)) {
                    fig_drift_over_time(
                        thr_all,
                        .dts,
                        dot$samples,
                        out_file(opt$outdir, "drift_over_time.png"),
                        stats = dot$table,
                        rule = dot$rule,
                        y_label = paste0("cut (", scale_lab, ")")
                    )
                }
            }
        })
    }
    invisible(NULL)
}

# The comparison restricted to days with both groups.
#
# Each group against the reference on the acquisition days holding both. A
# sensitivity analysis beside the main tests; not run on repeated measures,
# where samples within a day are not independent. See
# shared-day-sensitivity.R.
test_shared_days <- function(opt, freq, group_of, gcol, grouped, acq_dates) {
    if (
        !is.null(acq_dates) &&
            grouped &&
            !is.null(opt$reference_group) &&
            !is.null(freq)
    ) {
        ext_ok("shared-day sensitivity", {
            .repeated <- !is.null(opt$paired_column) ||
                identical(gcol, "timepoint")
            .day <- parse_fcs_date(acq_dates)
            .day <- setNames(
                ifelse(is.na(.day), acq_dates, format(.day, "%Y-%m-%d")),
                names(acq_dates)
            )
            if (.repeated) {
                log_msg(
                    "  shared-day sensitivity not run: repeated measures ",
                    "(--paired-column or a timepoint group), where samples ",
                    "within a day are not independent"
                )
            } else if (
                length(unique(stats::na.omit(.day[names(group_of)]))) > 1L
            ) {
                sds <- stats_shared_day_sensitivity(
                    freq,
                    .day,
                    group_of,
                    opt$reference_group,
                    seed = opt$seed %||% 42L
                )
                if (!is.null(sds)) {
                    write.csv(
                        sds,
                        out_file(opt$outdir, "shared_day_sensitivity.csv"),
                        row.names = FALSE
                    )
                    .ns <- unique(sds$comparison[sds$n_days == 0L])
                    log_msg(
                        "wrote shared_day_sensitivity.csv (",
                        length(unique(sds$comparison)),
                        " comparison(s); a sensitivity analysis on same-day ",
                        "samples only)"
                    )
                    for (.c in .ns) {
                        log_msg(
                            "  NOTE ",
                            .c,
                            ": not separable from acquisition date, no shared ",
                            "day"
                        )
                    }
                    for (.c in setdiff(unique(sds$comparison), .ns)) {
                        .r <- sds[sds$comparison == .c, , drop = FALSE]
                        log_msg(
                            "  ",
                            .c,
                            ": ",
                            .r$n_days[1],
                            " shared day(s), ",
                            max(.r$n_group),
                            " + ",
                            max(.r$n_reference),
                            " samples of ",
                            max(.r$n_group_all),
                            " + ",
                            max(.r$n_reference_all),
                            "; ",
                            sum(.r$p_adj < 0.05, na.rm = TRUE),
                            " of ",
                            nrow(.r),
                            " population(s) at BH p < 0.05 within days; ",
                            "smallest attainable p ",
                            signif(min(.r$min_attainable_p, na.rm = TRUE), 3)
                        )
                    }
                }
            }
        })
    }
    invisible(NULL)
}

# The mixed model for repeated samples (--mixed-model).
#
# Every sample, incomplete donors included; beside the paired tests, never
# instead of them. See stats-mixed-abundance.R.
test_mixed_model <- function(
    opt,
    smap,
    fpr,
    gates,
    verdicts,
    pops,
    patients,
    group_of,
    gcol,
    acq_dates
) {
    if (isTRUE(opt$mixed_model)) {
        ext_ok("mixed-effects abundance model", {
            .mcol <- function(cn) {
                if (is.null(cn)) {
                    return(NULL)
                }
                if (
                    !is.null(smap) &&
                        cn %in% names(smap) &&
                        "sample_id" %in% names(smap)
                ) {
                    return(setNames(as.character(smap[[cn]]), smap$sample_id))
                }
                if (
                    !is.null(patients) &&
                        cn %in% names(patients) &&
                        !is.null(smap) &&
                        all(c("sample_id", "patient_id") %in% names(smap))
                ) {
                    r <- match(
                        norm_id(smap$patient_id),
                        norm_id(patients$patient_id)
                    )
                    return(setNames(
                        as.character(patients[[cn]][r]),
                        smap$sample_id
                    ))
                }
                NULL
            }
            .donor <- .mcol(opt$paired_column)
            .time <- .mcol(opt$condition_column)
            if (is.null(pops) || is.null(.donor) || is.null(.time)) {
                log_msg(
                    "  NOTE --mixed-model needs --paired-column (the donor) ",
                    "and --condition-column (the visit), both found in the ",
                    "sample map or patient table; not run"
                )
            } else if (!requireNamespace("lme4", quietly = TRUE)) {
                log_msg(
                    "  NOTE --mixed-model needs the package lme4, which is ",
                    "not installed; not run"
                )
            } else {
                # A between-donor group only when it is constant within every
                # donor and is not the visit itself.
                .grp <- NULL
                if (
                    !is.null(group_of) && !identical(gcol, opt$condition_column)
                ) {
                    .g <- group_of[intersect(names(group_of), names(.donor))]
                    .per <- tapply(.g, .donor[names(.g)], function(v) {
                        length(unique(stats::na.omit(v)))
                    })
                    if (
                        length(unique(stats::na.omit(.g))) >= 2L &&
                            all(.per <= 1L)
                    ) {
                        .grp <- .g
                    } else if (length(unique(stats::na.omit(.g))) >= 2L) {
                        log_msg(
                            "  NOTE --mixed-model: '",
                            gcol,
                            "' varies within a donor, so it is ",
                            "not fitted as a between-donor group"
                        )
                    }
                }
                .day <- NULL
                if (!is.null(opt$mixed_random)) {
                    if (identical(opt$mixed_random, "acquisition_date")) {
                        if (!is.null(acq_dates)) {
                            .d <- parse_fcs_date(acq_dates)
                            .day <- setNames(
                                ifelse(
                                    is.na(.d),
                                    acq_dates,
                                    format(.d, "%Y-%m-%d")
                                ),
                                names(acq_dates)
                            )
                        }
                    } else {
                        .day <- .mcol(opt$mixed_random)
                    }
                    if (is.null(.day)) {
                        log_msg(
                            "  NOTE --mixed-random '",
                            opt$mixed_random,
                            "' not found; fitted with the donor intercept only"
                        )
                    }
                }
                .cnt <- exclusive_label_frequencies(
                    pops,
                    gates,
                    verdicts,
                    fpr$assignment
                )
                .panels <- unique(stats::na.omit(.cnt$panel %||% NA_character_))
                .res <- list()
                for (.pn in if (length(.panels)) .panels else NA_character_) {
                    .c <- if (is.na(.pn)) {
                        .cnt
                    } else {
                        .cnt[.cnt$panel == .pn, , drop = FALSE]
                    }
                    .r <- stats_mixed_abundance(
                        .c,
                        .donor,
                        .time,
                        group_of = .grp,
                        day_of = .day,
                        reference_time = opt$reference_group,
                        reference_group = opt$reference_group,
                        n_boot = opt$mixed_bootstrap %||% 199L,
                        seed = opt$seed %||% 42L
                    )
                    if (!is.null(.r)) {
                        .r$panel <- .pn
                        .res[[length(.res) + 1L]] <- .r
                    }
                }
                if (length(.res)) {
                    .mm <- do.call(rbind, .res)
                    write.csv(
                        .mm,
                        out_file(opt$outdir, "mixed_abundance_stats.csv"),
                        row.names = FALSE
                    )
                    .tt <- .mm[.mm$row == "term", , drop = FALSE]
                    log_msg(
                        "wrote mixed_abundance_stats.csv (",
                        length(unique(.mm$population)),
                        " population(s), ",
                        max(.mm$n_samples),
                        " samples from ",
                        max(.mm$n_donors),
                        " donors; random: ",
                        paste(
                            names(table(.mm$random[
                                !duplicated(.mm$population)
                            ])),
                            table(.mm$random[!duplicated(.mm$population)]),
                            sep = " x",
                            collapse = ", "
                        ),
                        "; p from ",
                        if ((opt$mixed_bootstrap %||% 199L) > 0L) {
                            paste(
                                opt$mixed_bootstrap %||% 199L,
                                "parametric-bootstrap draws"
                            )
                        } else {
                            "the chi-squared reference, anti-conservative at this size"
                        },
                        "; ",
                        paste0(
                            tapply(
                                .tt$p_adj < 0.05,
                                .tt$term,
                                sum,
                                na.rm = TRUE
                            ),
                            " at BH p < 0.05 for ",
                            names(tapply(.tt$p_adj, .tt$term, length)),
                            collapse = ", "
                        ),
                        "; ",
                        sum(.mm$singular[!duplicated(.mm$population)]),
                        " singular fit(s))"
                    )
                } else {
                    log_msg(
                        "  NOTE --mixed-model: no population had enough ",
                        "samples with cells to fit"
                    )
                }
            }
        })
    }
    invisible(NULL)
}

# Mixing of the batches in the embedding.
#
# The timepoint is attached before the report, not just before the
# figure: it is now one of the variables batch is tested against, and on
# a repeated-measures design it is the primary comparison. Whether the
# embedded cell table already carries it depends on which covariates
# resolved, so a missing column is filled from the sample sheet rather
# than assumed.
report_batch_mixing <- function(
    opt,
    spec,
    smap,
    embeddings,
    thr_all,
    gcol,
    acq_dates,
    acq_design,
    bcol,
    bcells
) {
    if (
        !"timepoint" %in% names(bcells) &&
            !is.null(smap) &&
            all(c("sample_id", "timepoint") %in% names(smap))
    ) {
        bcells$timepoint <- unname(setNames(
            as.character(smap$timepoint),
            smap$sample_id
        )[bcells$sample_id])
    }
    br <- batch_mixing_report(
        bcells,
        bcol,
        group_col = c(gcol, "timepoint"),
        seed = opt$seed
    )
    # A declared column that is not an acquisition batch. If one of its
    # levels spans several acquisition dates, the dates are examined too and
    # their rows are added (`batch_column` names the column). The figure and
    # the drift tables use the declared column.
    .br_summary <- br$summary
    .br_conf <- br$confounding
    if (
        !is.null(br) &&
            !identical(bcol, "acquisition_date") &&
            !is.null(acq_design) &&
            "declared_batch_spans_dates" %in% acq_design$checks$check &&
            length(unique(stats::na.omit(acq_dates[unique(
                bcells$sample_id
            )]))) >
                1L
    ) {
        .bc2 <- bcells
        .bc2$acquisition_date <- unname(acq_dates[.bc2$sample_id])
        br_d <- batch_mixing_report(
            .bc2,
            "acquisition_date",
            group_col = c(gcol, "timepoint"),
            seed = opt$seed
        )
        if (!is.null(br_d)) {
            .br_summary <- rbind(.br_summary, br_d$summary)
            if (!is.null(br_d$confounding)) {
                .br_conf <- rbind(.br_conf, br_d$confounding)
                .br_conf <- .br_conf[order(-.br_conf$cramers_v), , drop = FALSE]
            }
            log_msg(
                "  batch variable also examined: FCS $DATE (",
                length(unique(stats::na.omit(.bc2$acquisition_date))),
                " distinct dates), because '",
                bcol,
                "' spans several"
            )
        }
    }
    if (!is.null(br)) {
        write.csv(
            .br_summary,
            out_file(opt$outdir, "batch_mixing_stats.csv"),
            row.names = FALSE
        )
        if (!is.null(.br_conf)) {
            write.csv(
                .br_conf,
                out_file(opt$outdir, "batch_group_confounding.csv"),
                row.names = FALSE
            )
        }
        log_msg(
            "wrote batch_mixing_stats.csv, ",
            paste0(
                .br_summary$batch_column,
                ": ",
                .br_summary$verdict,
                collapse = "; "
            )
        )
        # Every variable that is at least moderately entangled with batch, not
        # only the one that crosses the "no correction is safe" line. A
        # moderate association still means a difference along that variable is
        # partly an acquisition difference, and the reader has to be told
        # which variable it is.
        if (!is.null(.br_conf)) {
            .cf <- .br_conf[
                !grepl("^(low|not estimable)", .br_conf$verdict),
                ,
                drop = FALSE
            ]
            for (.i in seq_len(nrow(.cf))) {
                log_msg(
                    "  NOTE ",
                    .cf$batch_column[.i],
                    " overlaps ",
                    .cf$group_column[.i],
                    " (Cramer's V = ",
                    .cf$cramers_v[.i],
                    ", ",
                    .cf$verdict[.i],
                    "). A difference along ",
                    .cf$group_column[.i],
                    " is partly an acquisition difference; this pipeline ",
                    "reports the overlap rather than correcting it away."
                )
            }
        }
        # Split by visit: a batch effect repeats inside every facet, whereas a
        # visit effect is one facet differing from its neighbours. Pooled,
        # the two are the same picture.
        fig_batch_diagnostic(
            bcells,
            br,
            out_file(opt$outdir, "batch_diagnostic.png"),
            bcol,
            facet_col = "timepoint"
        )
    }

    # which channel moved, not merely whether the batches mix. iLISI above is
    # a property of the embedding and names nothing anyone can act on; a
    # flagged marker names a reagent lot or a detector.
    #
    # Two views, because they fail differently. The threshold test reuses
    # stats_threshold_drift() with batch as the grouping variable, it was
    # always generic in that argument, and sees drift that moves the cut.
    # The distributional test sees a marker that changed its spread or lost
    # its separation while the density minimum between the modes stayed put,
    # which the first cannot detect at all.
    # The embedding's own features: the cell table also carries columns
    # joined on from the sample sheet (age, BMI), which are not markers.
    .mbd_feats <- unique(unlist(lapply(embeddings, `[[`, "features")))
    mbd <- marker_batch_drift(
        bcells,
        bcol,
        markers = if (length(.mbd_feats)) .mbd_feats,
        seed = opt$seed %||% 42L
    )
    if (!is.null(mbd)) {
        write.csv(
            mbd,
            out_file(opt$outdir, "marker_batch_drift.csv"),
            row.names = FALSE
        )
        nfl <- sum(mbd$verdict == "differs between batches")
        log_msg(
            "wrote marker_batch_drift.csv (",
            nfl,
            " of ",
            nrow(mbd),
            " marker(s) differ between batches by at least half their own ",
            "spread",
            if (nfl) {
                paste0(
                    "; worst: ",
                    mbd$marker[1],
                    ", ",
                    mbd$emd_over_mad[1],
                    " MAD"
                )
            } else {
                ""
            },
            ")"
        )
    }
    bmap <- setNames(as.character(bcells[[bcol]]), bcells$sample_id)
    bmap <- bmap[!duplicated(names(bmap))]
    btd <- stats_threshold_drift(thr_all, bmap, spec)
    if (!is.null(btd)) {
        write.csv(
            btd,
            out_file(opt$outdir, "threshold_batch_drift.csv"),
            row.names = FALSE
        )
        log_msg(
            "wrote threshold_batch_drift.csv (the same test as ",
            "threshold_drift_stats.csv, grouped by ",
            bcol,
            " instead of by study group)"
        )
    }
    invisible(NULL)
}

# Whether the batches separate in the embedding.
diagnose_batches <- function(
    opt,
    spec,
    smap,
    reads,
    patients,
    embeddings,
    thr_all,
    gcol,
    cells_all,
    acq_dates,
    acq_design
) {
    if (!is.null(cells_all) && TRUE) {
        ext_ok("batch diagnostic", {
            bcol <- opt$batch_column
            bcells <- cells_all
            if (!is.null(bcol) && !bcol %in% names(bcells)) {
                # Not already merged onto the cells table, pull it from the
                # metadata.
                v <- NULL
                if (
                    !is.null(smap) &&
                        bcol %in% names(smap) &&
                        "sample_id" %in% names(smap)
                ) {
                    v <- setNames(as.character(smap[[bcol]]), smap$sample_id)
                } else if (
                    !is.null(patients) &&
                        bcol %in% names(patients) &&
                        !is.null(smap) &&
                        all(c("sample_id", "patient_id") %in% names(smap))
                ) {
                    v <- setNames(
                        as.character(patients[[bcol]][
                            match(
                                norm_id(smap$patient_id),
                                norm_id(patients$patient_id)
                            )
                        ]),
                        smap$sample_id
                    )
                }
                if (!is.null(v)) {
                    bcells[[bcol]] <- unname(v[bcells$sample_id])
                } else {
                    log_msg(
                        "  NOTE --batch-column '",
                        bcol,
                        "' not found anywhere; ",
                        "falling back to the FCS acquisition date"
                    )
                    bcol <- NULL
                }
            }
            if (is.null(bcol)) {
                # Free batch variable: the $DATE keyword every acquisition
                # writes. Used only when it actually varies, one date is one
                # batch, and a diagnostic of a single batch is a figure that can
                # only say "yes, they match".
                ad <- vapply(
                    names(reads),
                    function(s) {
                        k <- reads[[s]]$keywords
                        v <- k[["$DATE"]] %||% k[["DATE"]] %||% NA_character_
                        as.character(v)[1]
                    },
                    character(1)
                )
                if (length(unique(stats::na.omit(ad))) > 1L) {
                    bcells$acquisition_date <- unname(ad[bcells$sample_id])
                    bcol <- "acquisition_date"
                    log_msg(
                        "  batch variable: FCS $DATE keyword (",
                        length(unique(stats::na.omit(ad))),
                        " distinct dates)"
                    )
                }
            }
            if (!is.null(bcol)) {
                report_batch_mixing(
                    opt,
                    spec,
                    smap,
                    embeddings,
                    thr_all,
                    gcol,
                    acq_dates,
                    acq_design,
                    bcol,
                    bcells
                )
            }
        })
    }
    invisible(NULL)
}
