# Steps that compare the study groups, and the exports that need them.
# They are called in the order that pipeline.R gives; see run-state.R.

# The function that reduces a table to one value per donor and group.
donor_values <- function(grouped, group_of, donor_of) {
    force(grouped)
    force(group_of)
    force(donor_of)
    function(d, ...) if (grouped) donor_level(d, group_of, donor_of, ...) else d
}

# The study group of each sample.
#
# Groups come from the patient table via the sample map, so the grouping is
# declared in the study metadata rather than parsed out of filenames. Absent a
# group column the same figure still renders with all samples pooled, which is
# the frequency overview.
#
# The groups do not depend on a frequency table, because --absolute-counts uses
# them too.
groups_of_samples <- function(opt, smap, patients) {
    group_of <- NULL
    gcol <- opt$group_column %||% "cohort"
    if (
        !is.null(patients) &&
            gcol %in% names(patients) &&
            !is.null(smap) &&
            "patient_id" %in% names(smap)
    ) {
        group_of <- resolve_group_of(patients, smap, gcol)
    } else if (
        !is.null(smap) && gcol %in% names(smap) && "sample_id" %in% names(smap)
    ) {
        # Fall back to the sample map. The patient table is optional, and a
        # group column in the sample map is sufficient. sample_groups() uses the
        # same order for the batch correction above.
        g <- as.character(smap[[gcol]])
        keep <- !is.na(g) & nzchar(g) & !is.na(smap$sample_id)
        if (any(keep)) {
            group_of <- setNames(g[keep], smap$sample_id[keep])
            log_msg(
                "  group column '",
                gcol,
                "' taken from the sample map (",
                length(unique(group_of)),
                " group(s))"
            )
        }
    }
    if (is.null(group_of) && !is.null(opt$group_column)) {
        log_msg(
            "NOTE --group-column '",
            gcol,
            "' found in neither the patient table nor the sample map; grouped ",
            "comparison skipped. Available in the sample map: ",
            paste(
                setdiff(names(smap), c("file", "sample_id")),
                collapse = ", "
            ),
            if (!is.null(patients)) {
                paste0(
                    "; in the patient table: ",
                    paste(
                        setdiff(names(patients), "patient_id"),
                        collapse = ", "
                    )
                )
            }
        )
    }
    list(group_of = group_of, gcol = gcol)
}

# The gates of each sample as Gating-ML.
export_declared_gates <- function(
    opt,
    spec,
    ext_spill,
    reads,
    fpr,
    gates,
    transforms,
    pops
) {
    .dg <- out_dir(opt$outdir, "declared_gates", format = "xml")
    dir.create(.dg, showWarnings = FALSE, recursive = TRUE)
    .n_dg <- 0L
    for (s in names(pops)) {
        ext_ok(paste0("declared gate export (", s, ")"), {
            .rs <- reads[[s]]
            .pn <- fpr$assignment[[s]]
            .tr <- transforms[[.pn]] %||%
                make_transform("arcsinh", cofactor = gates[[s]]$cofactor)
            .sm <- stats::setNames(
                read_pnn(.rs)[unlist(.rs$scatter_cols)],
                names(.rs$scatter_cols)
            )
            .ok <- write_declared_gating_ml(
                s,
                gates[[s]],
                pops[[s]],
                spec,
                out_file(
                    .dg,
                    paste0(gsub("[^A-Za-z0-9_.-]", "_", s), ".gatingml.xml")
                ),
                transform = .tr,
                scatter_map = .sm,
                technical_map = if (length(.rs$technical)) {
                    stats::setNames(
                        read_pnn(.rs)[unname(.rs$technical)],
                        names(.rs$technical)
                    )
                },
                channel_map = gating_ml_markers(list(.rs)),
                compensation_ref = gating_ml_compensation(list(.rs)),
                spillover = gating_ml_spillover(list(.rs), ext_spill)
            )
            if (!is.null(.ok)) .n_dg <- .n_dg + 1L
        })
    }
    log_msg(
        "wrote declared_gates/ (",
        .n_dg,
        " of ",
        length(pops),
        " sample(s), Gating-ML 2.0: ",
        if (is_mass_run(opt)) "cell" else "scatter",
        ", singlet, live and CD45 gates, then each declared ",
        "population with that sample's cuts)"
    )
    invisible(NULL)
}

# The cells left after each gate, as FCS files.
#
# --export-filtered-fcs: the events left after each step.
write_filtered_files <- function(opt, ext_spill, reads, removal, gates, pops) {
    .fst <- parse_filter_steps(opt[["export_filtered_fcs", exact = TRUE]])
    if (!is.null(.fst) && length(pops)) {
        ext_ok("filtered FCS export", {
            .fdir <- file.path(opt$outdir, "filtered_fcs")
            .mb <- filtered_fcs_size(
                reads,
                gates,
                pops,
                .fst,
                !is.null(removal)
            )
            log_msg(
                "--export-filtered-fcs ",
                opt[["export_filtered_fcs", exact = TRUE]],
                ": writing about ",
                format(round(.mb), big.mark = ","),
                " MB to filtered_fcs/ (none: write no files)"
            )
            if (
                any(vapply(
                    reads[names(pops)],
                    function(r) isTRUE(r$subsampled),
                    logical(1)
                ))
            ) {
                log_msg(
                    "  NOTE --max-events-per-file was given: the files hold ",
                    "the events this ",
                    "run read, not every event of the originals"
                )
            }
            .fix <- export_filtered_fcs(
                reads,
                gates,
                pops,
                paths = vapply(
                    reads[names(pops)],
                    function(r) as.character(r$path %||% NA_character_),
                    ""
                ),
                outdir = .fdir,
                steps = .fst,
                values = opt$filtered_values %||% "stored",
                external = ext_spill,
                acquisition = !is.null(removal),
                cap = isTRUE(opt$keep_margin_events)
            )
            log_msg(
                "wrote filtered_fcs/ (",
                sum(!is.na(.fix$file)),
                " file(s) of ",
                length(unique(.fix$sample_id)),
                " sample(s), ",
                opt$filtered_values %||% "stored",
                " values; filtered_fcs_index.csv, event_filter.csv.gz)"
            )
            if (any(grepl("^no events", .fix$note))) {
                log_msg(
                    "  NOTE ",
                    sum(grepl("^no events", .fix$note)),
                    " step(s) left no events and ",
                    "were not written; see the note column of the index"
                )
            }
        })
    }
    invisible(NULL)
}

# The gated cells for CATALYST, Spectre and cyCONDOR.
#
# --export-catalyst, -spectre, -cycondor: gated cells for other tools.
export_cells <- function(
    opt,
    spec,
    blocks,
    smap,
    ext_spill,
    reads,
    fpr,
    gates,
    transforms,
    pops,
    all_cells,
    group_of
) {
    if (
        (isTRUE(opt$export_catalyst) ||
            isTRUE(opt$export_spectre) ||
            isTRUE(opt$export_cycondor)) &&
            length(pops)
    ) {
        ext_ok("single-cell export", {
            .ids <- setdiff(names(pops), declared_controls(smap))
            .sm_col <- function(k) {
                if (
                    !is.null(smap) &&
                        !is.null(k) &&
                        all(c("sample_id", k) %in% names(smap))
                ) {
                    as.character(smap[[k]])[match(
                        .ids,
                        as.character(smap$sample_id)
                    )]
                }
            }
            .or <- function(v, alt) {
                v <- v %||% alt
                ifelse(is.na(v) | !nzchar(v), alt, v)
            }
            .smp <- data.frame(
                sample_id = .ids,
                condition = .or(
                    if (!is.null(group_of)) unname(group_of[.ids]),
                    if (is.null(group_of)) "all" else "not given"
                ),
                patient_id = .or(
                    .sm_col("patient_id") %||% .sm_col(opt$paired_column),
                    .ids
                ),
                stringsAsFactors = FALSE
            )
            # The reference first: model-based tests take the first level as
            # baseline.
            .smp$condition <- factor(
                .smp$condition,
                levels = unique(c(
                    intersect(opt$reference_group, .smp$condition),
                    sort(.smp$condition)
                ))
            )
            .smp$batch <- .sm_col(opt[["batch_column", exact = TRUE]])
            .smp$timepoint <- .sm_col("timepoint")
            .xc <- export_single_cell(
                reads,
                gates,
                pops,
                transforms,
                fpr$assignment,
                opt$outdir,
                catalyst = isTRUE(opt$export_catalyst),
                spectre = isTRUE(opt$export_spectre),
                cycondor = isTRUE(opt$export_cycondor),
                spec = spec,
                blocks = blocks,
                samples = .smp,
                umap = lapply(all_cells, function(d) {
                    d[, intersect(
                        c("sample_id", "file_event", "umap_1", "umap_2"),
                        names(d)
                    )]
                }),
                external = ext_spill,
                cap = isTRUE(opt$keep_margin_events)
            )
            for (.i in seq_len(NROW(.xc))) {
                log_msg(
                    "wrote ",
                    .xc$output[.i],
                    "/",
                    basename(.xc$folder[.i]),
                    "/ (",
                    .xc$samples[.i],
                    " sample(s), ",
                    format(.xc$cells[.i], big.mark = ","),
                    " CD45+ cells, ",
                    .xc$markers[.i],
                    " markers, ",
                    switch(
                        .xc$output[.i],
                        catalyst = "compensated linear values",
                        spectre = "linear and transformed values",
                        "transformed values"
                    ),
                    if (isTRUE(.xc$sce[.i])) "; cyraven_sce.rds",
                    ")"
                )
            }
            if (any(.xc$output == "catalyst" & !.xc$sce)) {
                log_msg(
                    "  NOTE cyraven_sce.rds not written: the Bioconductor ",
                    "package SingleCellExperiment is not installed. The FCS ",
                    "files, panel.csv and md.csv are complete without it"
                )
            }
            if (
                !is.null(opt$calibration_beads) && any(.xc$output != "cycondor")
            ) {
                log_msg(
                    "  NOTE the linear values are the instrument's, not ",
                    "bead-calibrated"
                )
            }
        })
    }
    invisible(NULL)
}

# Which groups are compared, and with which values.
study_design <- function(opt, smap, fpr, pops, group_of, gcol) {
    p_src <- if (identical(opt$p_adjust_display, "BH")) "BH" else "raw"
    grouped <- !is.null(group_of) && length(unique(group_of)) > 1L

    # Grouping and testing are separate. `grouped` says that a group column was
    # found and controls the colours and facets. `group_tests` says whether the
    # groups are tested. With one donor in a group there is nothing to test, but
    # the figures per group are still useful; --no-group-tests turns off the
    # tests only. Confounding, threshold drift and batch mixing have their
    # own --no-* options.
    min_group_n <- suppressWarnings(as.integer(opt$min_group_n %||% 3L))
    if (is.na(min_group_n) || min_group_n < 2L) {
        min_group_n <- 3L
    }
    group_tests <- grouped && !isTRUE(opt$no_group_tests)
    if (grouped) {
        .donor_of <- donors_of(smap)
        ext_ok("design feasibility", {
            write_design_feasibility(
                group_of,
                gcol,
                min_group_n,
                opt$reference_group,
                opt$outdir,
                donor_of = .donor_of,
                tested = group_tests
            )
        })
    }
    # Between-group tests take one value per donor and group; see donor_level().
    per_donor <- donor_values(grouped, group_of, if (grouped) .donor_of)
    if (group_tests && !is.null(.donor_of)) {
        .gs <- names(group_of)[
            !is.na(group_of) & names(group_of) %in% names(pops)
        ]
        .dn <- .donor_of[.gs]
        .dn <- .dn[!is.na(.dn) & nzchar(.dn)]
        peer_cuts <- sum(duplicated(paste(
            .dn,
            group_of[names(.dn)],
            unlist(fpr$assignment[names(.dn)]),
            sep = "\r"
        )))
        if (peer_cuts > 0) {
            log_msg(
                "NOTE ",
                peer_cuts,
                " sample(s) are repeats of a donor within one '",
                gcol,
                "' group. The between-group tests use one value per donor and ",
                "group (the median of its samples); n_samples_reference and ",
                "n_samples_comparison give the samples behind them"
            )
        }
    }
    if (grouped && !group_tests) {
        log_msg(
            "--no-group-tests: figures stay grouped by '",
            gcol,
            "', and no between-group test is run. Diagnostics are unaffected."
        )
    }
    list(
        p_src = p_src,
        grouped = grouped,
        min_group_n = min_group_n,
        group_tests = group_tests,
        per_donor = per_donor
    )
}

# Writes the group tests with the uncertainty of the cuts.
annotate_group_tests <- function(
    opt,
    unc,
    group_of,
    min_group_n,
    per_donor,
    sfx,
    freq_p,
    gstats
) {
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
        if (!is.null(unc)) {
            gstats <- tryCatch(
                annotate_gate_uncertainty(
                    gstats,
                    unc$frequencies,
                    freq = freq_p
                ),
                error = function(e) gstats
            )
        }
        gstats <- annotate_cut_support(gstats, freq_p, group_of)
        write.csv(
            gstats,
            out_file(opt$outdir, paste0("group_comparison_stats", sfx, ".csv")),
            row.names = FALSE
        )
        if (!is.null(unc)) {
            .nres <- sum(
                is.finite(gstats$difference_over_gate_u) &
                    gstats$difference_over_gate_u < 1 &
                    gstats$significant_raw,
                na.rm = TRUE
            )
            if (.nres > 0) {
                log_msg(
                    "  NOTE ",
                    .nres,
                    " nominally significant result(s) differ ",
                    "by LESS than the gate placement uncertainty behind them. ",
                    "See difference_over_gate_u and threshold_uncertainty.csv."
                )
            }
        }
        nsig <- sum(gstats$significant_raw, na.rm = TRUE)
        nbh <- sum(gstats$significant_BH, na.rm = TRUE)
        log_msg(
            "wrote group_comparison_stats",
            sfx,
            ".csv (",
            nrow(gstats),
            " tests; ",
            nsig,
            " with raw p<0.05, ",
            nbh,
            " surviving BH correction)"
        )
        if (nsig > 0 && nbh == 0) {
            log_msg(
                "NOTE no comparison survives multiple-testing correction, ",
                "treat the raw-p hits as hypotheses to confirm, not findings."
            )
        }

        # The same comparison for cell numbers, in a file of its own. A
        # population that changes on cells_absolute and not on pct_of_cd45_pos
        # belongs to a compartment that changed in size. The reverse is a
        # shift within a compartment of the same size.
        if (
            "cells_absolute" %in%
                names(freq_p) &&
                any(is.finite(freq_p$cells_absolute))
        ) {
            astats <- tryCatch(
                stats_group_comparison(
                    per_donor(freq_p),
                    group_of,
                    reference = opt$reference_group,
                    min_n = min_group_n,
                    value_col = "cells_absolute"
                ),
                error = function(e) {
                    log_msg(
                        "  WARNING group tests on cells_absolute failed: ",
                        conditionMessage(e),
                        ", every other output is unaffected"
                    )
                    NULL
                }
            )
            if (!is.null(astats) && nrow(astats)) {
                astats <- annotate_cut_support(astats, freq_p, group_of)
                astats$count_basis <- "dual-platform: share x external total"
                write.csv(
                    astats,
                    out_file(
                        opt$outdir,
                        paste0("group_comparison_stats_absolute", sfx, ".csv")
                    ),
                    row.names = FALSE
                )
                log_msg(
                    "wrote group_comparison_stats_absolute",
                    sfx,
                    ".csv (",
                    nrow(astats),
                    " tests; ",
                    sum(astats$significant_BH, na.rm = TRUE),
                    " surviving BH). These are dual-platform numbers and ",
                    "carry the external instrument's error as well as this ",
                    "run's."
                )
            }
        }
    }
    gstats
}

# The t-test or ANOVA beside the rank tests.
#
# The parametric equivalents, in their own files. Written beside the
# rank tests rather than in place of them, so the primary result does
# not change and the t-test or ANOVA a journal asks for exists with its
# assumption checks attached.
write_parametric_tests <- function(
    opt,
    group_of,
    min_group_n,
    per_donor,
    sfx,
    freq_p
) {
    if (!isTRUE(opt$no_parametric)) {
        ext_ok("parametric tests", {
            pt <- parametric_group_tests(
                per_donor(freq_p),
                group_of,
                reference = opt$reference_group,
                min_n = min_group_n
            )
            if (!is.null(pt)) {
                write.csv(
                    pt,
                    out_file(
                        opt$outdir,
                        paste0("parametric_tests", sfx, ".csv")
                    ),
                    row.names = FALSE
                )
                nok <- sum(pt$assumptions_met, na.rm = TRUE)
                log_msg(
                    "wrote parametric_tests",
                    sfx,
                    ".csv (",
                    nrow(pt),
                    " test(s); ",
                    nok,
                    " of ",
                    nrow(pt),
                    " met both normality and equal-variance assumptions)"
                )
                if (nok < nrow(pt)) {
                    log_msg(
                        "  where assumptions_met is FALSE the rank test in ",
                        "group_comparison_stats",
                        sfx,
                        ".csv is the defensible one"
                    )
                }
            }
            ph <- posthoc_group_tests(
                per_donor(freq_p),
                group_of,
                min_n = min_group_n
            )
            if (!is.null(ph)) {
                write.csv(
                    ph,
                    out_file(opt$outdir, paste0("posthoc_tests", sfx, ".csv")),
                    row.names = FALSE
                )
                log_msg(
                    "wrote posthoc_tests",
                    sfx,
                    ".csv (",
                    nrow(ph),
                    " pairwise comparison(s) across ",
                    length(unique(ph$test)),
                    " method(s); read the one the ",
                    "assumption columns of parametric_tests",
                    sfx,
                    ".csv point to)"
                )
            }
        })
    }
    invisible(NULL)
}

# The group tests of one panel.
compare_panel_groups <- function(
    opt,
    unc,
    group_of,
    p_src,
    min_group_n,
    per_donor,
    sfx,
    plabel,
    freq_p
) {
    gstats <- stats_group_comparison(
        per_donor(freq_p),
        group_of,
        reference = opt$reference_group,
        min_n = min_group_n
    )
    gstats <- annotate_group_tests(
        opt,
        unc,
        group_of,
        min_group_n,
        per_donor,
        sfx,
        freq_p,
        gstats
    )

    write_parametric_tests(opt, group_of, min_group_n, per_donor, sfx, freq_p)
    fig_group_comparison(
        freq_p,
        out_file(opt$outdir, paste0("group_comparison", sfx, ".png")),
        group_of = group_of,
        stats = gstats,
        reference = opt$reference_group,
        p_source = p_src,
        panel_label = plabel
    )

    # The same tests as one figure: effect against evidence, every population
    # at once. group_comparison.png is for reading one population, this is for
    # finding which one to read.
    if (!is.null(gstats)) {
        ext_ok("group volcano", {
            fig_group_volcano(
                gstats,
                out_file(opt$outdir, paste0("group_differences", sfx, ".png")),
                title_noun = if (nzchar(plabel)) {
                    paste0("Population abundance, ", plabel)
                } else {
                    "Population abundance"
                }
            )
        })
    }
    gstats
}

# Population shares per visit.
#
# Every population per timepoint, as a share of the CD45+ leukocytes, with
# the visits on the x axis. population_ratios_by_timepoint.png draws only
# the ratios that the config declares. No tests, because the visits are of
# the same patients, and therefore outside `if (group_tests)`. The paired
# view is timepoint_trajectories_*.png.
draw_ratios_by_timepoint <- function(opt, p_src, sfx, plabel, tp_of, freq_p) {
    if (!is.null(tp_of)) {
        ext_ok("population ratios by cell type by timepoint", {
            .tp_lev <- levels(natural_cluster_factor(unique(tp_of)))
            fig_group_comparison(
                freq_p,
                out_file(
                    opt$outdir,
                    paste0(
                        "population_ratios_by_cell_type",
                        sfx,
                        "_by_timepoint.png"
                    )
                ),
                group_of = tp_of,
                stats = NULL,
                reference = .tp_lev[1],
                p_source = p_src,
                panel_label = plabel,
                value_col = "pct_of_cd45_pos",
                value_label = "% of CD45+ (cell type / CD45+ x 100)",
                # Two short lines, not one long one: the long form ran off the
                # right edge of the figure.
                value_caveat = paste0(
                    "Same patients at each timepoint, so no test is shown; ",
                    "lines per patient are in timepoint_trajectories_*.png.\n",
                    "Cell numbers are in absolute_vs_share_by_timepoint.png."
                ),
                title_noun = "Percent of CD45+ cells",
                group_noun = "timepoint"
            )
        })
    }
    invisible(NULL)
}

# The functional markers, compared like the populations.
compare_functional_markers <- function(
    opt,
    group_of,
    p_src,
    grouped,
    min_group_n,
    group_tests,
    per_donor,
    sfx,
    plabel,
    tp_of,
    fx_p
) {
    if (!is.null(fx_p) && nrow(fx_p)) {
        fxstats <- NULL
        if (group_tests) {
            fxstats <- stats_group_comparison(
                per_donor(fx_panel_key(fx_p)),
                group_of,
                reference = opt$reference_group,
                value_col = "pct_positive",
                min_n = min_group_n
            )
            if (!is.null(fxstats)) {
                write.csv(
                    fxstats,
                    out_file(
                        opt$outdir,
                        paste0("functional_markers_stats", sfx, ".csv")
                    ),
                    row.names = FALSE
                )
                log_msg(
                    "wrote functional_markers_stats",
                    sfx,
                    ".csv (",
                    nrow(fxstats),
                    " tests)"
                )
            }
        }
        fig_functional_markers(
            fx_p,
            out_file(opt$outdir, paste0("functional_markers", sfx, ".png")),
            group_of = if (grouped) group_of else NULL,
            stats = fxstats,
            reference = opt$reference_group,
            p_source = p_src,
            panel_label = plabel
        )
        # The same panels with the timepoint on the x axis instead of the study
        # group. No stats passed: the visits are the same patients, so the
        # between-group test these figures normally annotate does not apply to
        # them, and drawing its brackets here would assert independence the
        # design does not have.
        if (!is.null(tp_of)) {
            ext_ok(
                "functional markers by timepoint",
                fig_functional_markers(
                    fx_p,
                    out_file(
                        opt$outdir,
                        paste0("functional_markers", sfx, "_by_timepoint.png")
                    ),
                    group_of = tp_of,
                    stats = NULL,
                    reference = NULL,
                    p_source = p_src,
                    panel_label = plabel,
                    group_noun = "timepoint"
                )
            )
        }
    }
    invisible(NULL)
}

# The ratios, compared like the populations.
compare_ratios <- function(
    opt,
    group_of,
    p_src,
    grouped,
    min_group_n,
    group_tests,
    per_donor,
    sfx,
    plabel,
    tp_of,
    rt_p
) {
    if (!is.null(rt_p) && nrow(rt_p)) {
        rtstats <- NULL
        if (group_tests) {
            rtstats <- stats_group_comparison(
                per_donor(rt_p),
                group_of,
                reference = opt$reference_group,
                value_col = "value",
                min_n = min_group_n
            )
            if (!is.null(rtstats)) {
                write.csv(
                    rtstats,
                    out_file(
                        opt$outdir,
                        paste0("population_ratios_stats", sfx, ".csv")
                    ),
                    row.names = FALSE
                )
                log_msg(
                    "wrote population_ratios_stats",
                    sfx,
                    ".csv (",
                    nrow(rtstats),
                    " tests)"
                )
            }
        }
        fig_population_ratios(
            rt_p,
            out_file(opt$outdir, paste0("population_ratios", sfx, ".png")),
            group_of = if (grouped) group_of else NULL,
            stats = rtstats,
            reference = opt$reference_group,
            p_source = p_src,
            panel_label = plabel
        )
        if (!is.null(tp_of)) {
            ext_ok(
                "population ratios by timepoint",
                fig_population_ratios(
                    rt_p,
                    out_file(
                        opt$outdir,
                        paste0("population_ratios", sfx, "_by_timepoint.png")
                    ),
                    group_of = tp_of,
                    stats = NULL,
                    reference = NULL,
                    p_source = p_src,
                    panel_label = plabel,
                    group_noun = "timepoint"
                )
            )
        }
    }
    invisible(NULL)
}

# Compares the groups in one panel and draws the figures.
compare_panel <- function(
    opt,
    smap,
    unc,
    freq,
    fx,
    rt,
    group_of,
    p_src,
    grouped,
    min_group_n,
    group_tests,
    per_donor,
    multi_panel,
    pn
) {
    sfx <- if (multi_panel) paste0("_", pn) else ""
    plabel <- if (multi_panel) pn else ""
    # sample_id -> timepoint, for the by-timepoint twin of each figure below.
    # NULL when the sheet has no timepoint or only one level, and every
    # caller is guarded on that, so a cross-sectional study writes exactly
    # the files it wrote before.
    tp_of <- if (!is.null(smap) && "timepoint" %in% names(smap)) {
        .tv <- as.character(smap$timepoint)
        .ok <- !is.na(.tv) & nzchar(.tv) & !is.na(smap$sample_id)
        if (sum(.ok) && length(unique(.tv[.ok])) > 1L) {
            stats::setNames(.tv[.ok], smap$sample_id[.ok])
        } else {
            NULL
        }
    } else {
        NULL
    }
    freq_p <- if (multi_panel) freq[freq$panel == pn, , drop = FALSE] else freq
    fx_p <- if (multi_panel && !is.null(fx)) {
        fx[fx$panel == pn, , drop = FALSE]
    } else {
        fx
    }
    rt_p <- if (multi_panel && !is.null(rt)) {
        rt[!is.na(rt$panel) & rt$panel == pn, , drop = FALSE]
    } else {
        rt
    }

    gstats <- NULL
    if (group_tests) {
        gstats <- compare_panel_groups(
            opt,
            unc,
            group_of,
            p_src,
            min_group_n,
            per_donor,
            sfx,
            plabel,
            freq_p
        )
    }
    # Always rendered, pooled and in per-cent, the cohort-composition view.
    fig_population_frequencies(
        freq_p,
        out_file(opt$outdir, paste0("population_frequencies", sfx, ".png")),
        panel_label = plabel
    )

    draw_ratios_by_timepoint(opt, p_src, sfx, plabel, tp_of, freq_p)

    compare_functional_markers(
        opt,
        group_of,
        p_src,
        grouped,
        min_group_n,
        group_tests,
        per_donor,
        sfx,
        plabel,
        tp_of,
        fx_p
    )

    compare_ratios(
        opt,
        group_of,
        p_src,
        grouped,
        min_group_n,
        group_tests,
        per_donor,
        sfx,
        plabel,
        tp_of,
        rt_p
    )
    gstats
}

# Compares the groups in every panel.
compare_groups <- function(
    opt,
    smap,
    fpr,
    unc,
    freq,
    fx,
    rt,
    group_of,
    p_src,
    grouped,
    min_group_n,
    group_tests,
    per_donor
) {
    gstats <- NULL
    if (!is.null(freq)) {
        # One pass per marker panel when more than one is present, the same
        # split fig_umap_overview()/fig_umap_markers() already use for the
        # embedding (sfx). Pooling populations scored under DIFFERENT marker
        # sets and thresholds into one bar chart, with no indication in the
        # figure of which panel a given point came from, is misleading in
        # exactly the way this pipeline's per-sample gating is careful to avoid
        # everywhere else. With a single panel, the common case, this is one
        # iteration and every filename below is unchanged from before.
        multi_panel <- length(fpr$panels) > 1L
        panel_names <- if (multi_panel) {
            vapply(fpr$panels, `[[`, "", "name")
        } else {
            NA_character_
        }
        for (pn in panel_names) {
            gstats <- compare_panel(
                opt,
                smap,
                unc,
                freq,
                fx,
                rt,
                group_of,
                p_src,
                grouped,
                min_group_n,
                group_tests,
                per_donor,
                multi_panel,
                pn
            )
        }
    }
    gstats
}

# The figures of a study with several visits.
#
# Written whenever the sheet carries a timepoint and more than one level of
# it. These are the PAIRED views: the samples at d0, d3 and d7 are the same
# patients, so the between-group figures elsewhere in this run, which treat
# their groups as independent, cannot represent them. See
# R/figures-timepoint.R for why a per-subject trajectory rather than a
# boxplot per visit.
draw_timepoint_figures <- function(opt, smap, scale_lab, freq, mfi) {
    if (
        !is.null(smap) &&
            "timepoint" %in% names(smap) &&
            !is.null(freq) &&
            length(unique(stats::na.omit(smap$timepoint))) > 1L
    ) {
        log_step("STEP 7d - timepoint figures")
        without_spending_draws({
            # Share first, then the absolute measures where a yield was
            # supplied. cells_per_ml is the one to read across timepoints: the
            # draws differ in size, so a raw yield confounds the biology with
            # the phlebotomy.
            for (.vc in intersect(
                c("pct_of_cd45_pos", "cells_absolute", "cells_per_ml"),
                names(freq)
            )) {
                ext_ok(
                    paste0("timepoint trajectories (", .vc, ")"),
                    fig_timepoint_trajectories(
                        freq,
                        smap,
                        out_file(
                            opt$outdir,
                            paste0("timepoint_trajectories_", .vc, ".png")
                        ),
                        value_col = .vc
                    )
                )
            }
            ext_ok(
                "subset balance by timepoint",
                fig_subset_balance(
                    freq,
                    smap,
                    out_file(opt$outdir, "timepoint_subset_balance.png")
                )
            )
            # absolute_vs_share with the timepoint on the x axis. The figure
            # takes whatever grouping it is handed, so this is the same panels
            # read by day rather than by infection focus.
            if (
                "cells_absolute" %in%
                    names(freq) &&
                    any(is.finite(freq$cells_absolute))
            ) {
                .tpmap <- stats::setNames(
                    as.character(smap$timepoint),
                    smap$sample_id
                )
                .tpmap <- .tpmap[!is.na(.tpmap) & nzchar(.tpmap)]
                ext_ok(
                    "absolute vs share by timepoint",
                    fig_absolute_vs_share(
                        freq,
                        out_file(
                            opt$outdir,
                            "absolute_vs_share_by_timepoint.png"
                        ),
                        group_of = .tpmap,
                        panel_label = "by timepoint"
                    )
                )
            }
            if (!is.null(mfi)) {
                ext_ok(
                    "marker intensity by timepoint",
                    fig_marker_by_timepoint(
                        mfi,
                        smap,
                        out_file(opt$outdir, "timepoint_marker_intensity.png"),
                        scale_label = scale_lab
                    )
                )
            }
        })
        log_msg(
            "wrote timepoint figures: trajectories per population, subset ",
            "balance, marker intensity. These are the PAIRED views -- the ",
            "same patients at each visit -- and carry no p-value by design."
        )
    }
    invisible(NULL)
}

# The figures of the external total counts.
#
# Drawn without `group_tests`, as for --absolute-counts: the QC figure is
# unconditional, because it is about whether the externally measured input is
# sane, and that question does not depend on wanting a between-group test.
#
# The share-vs-absolute figure is descriptive, in the same class as
# umap_density_by_group.png, which --no-group-tests also keeps. The absolute
# TEST stays suppressed by that flag, as it should.
#
# without_spending_draws(): a figure that spends RNG draws shifts every later
# embedding. See its definition in R/figures-total-counts.R.
draw_total_counts <- function(opt, freq, total_counts, group_of) {
    if (!is.null(total_counts) && nrow(total_counts) && !is.null(freq)) {
        without_spending_draws({
            .pans <- if (!is.null(freq$panel)) {
                unique(freq$panel)
            } else {
                NA_character_
            }
            for (.pn in .pans) {
                .fp <- if (is.na(.pn)) {
                    freq
                } else {
                    freq[freq$panel == .pn, , drop = FALSE]
                }
                .sfx <- if (length(.pans) > 1L && !is.na(.pn)) {
                    paste0("_", .pn)
                } else {
                    ""
                }
                .tcp <- total_counts[
                    total_counts$sample_id %in% .fp$sample_id,
                    ,
                    drop = FALSE
                ]
                # The panel name reaches the image, not just the filename: on a
                # multi-panel run these are otherwise the same picture twice.
                .plab <- if (length(.pans) > 1L && !is.na(.pn)) .pn else ""
                if (nrow(.tcp)) {
                    ext_ok(
                        "total counts QC figure",
                        fig_total_counts_qc(
                            .tcp,
                            out_file(
                                opt$outdir,
                                paste0("total_counts_qc", .sfx, ".png")
                            ),
                            group_of = group_of,
                            all_samples = unique(.fp$sample_id),
                            panel_label = .plab
                        )
                    )
                }
                if (
                    "cells_absolute" %in%
                        names(.fp) &&
                        any(is.finite(.fp$cells_absolute))
                ) {
                    ext_ok(
                        "absolute vs share figure",
                        fig_absolute_vs_share(
                            .fp,
                            out_file(
                                opt$outdir,
                                paste0("absolute_vs_share", .sfx, ".png")
                            ),
                            group_of = group_of,
                            panel_label = .plab
                        )
                    )
                }
            }
        })
    }
    invisible(NULL)
}

# The absolute counts, compared like the populations.
compare_absolute_counts <- function(
    opt,
    verdicts,
    group_of,
    p_src,
    grouped,
    min_group_n,
    group_tests,
    per_donor,
    ac
) {
    if (!nrow(ac)) {
        log_msg(
            "NOTE --absolute-counts: no matched rows overlap this run's ",
            "samples; skipped"
        )
    } else {
        ac$is_control <- vapply(
            ac$sample_id,
            function(s) isTRUE(verdicts[[s]]$is_control),
            logical(1)
        )
        ac$qc_status <- vapply(
            ac$sample_id,
            function(s) verdicts[[s]]$qc_status %||% "pass",
            character(1)
        )

        write.csv(
            ac[, c(
                "sample_id",
                "population",
                "cells_per_ul",
                "is_control",
                "qc_status"
            )],
            out_file(opt$outdir, "absolute_counts.csv"),
            row.names = FALSE
        )
        log_msg(
            "wrote absolute_counts.csv (",
            length(unique(ac$sample_id)),
            " sample(s), ",
            length(unique(ac$population)),
            " population(s))"
        )

        # QC figure first and unconditionally: this data was measured outside
        # this pipeline, so a mismatch or a unit error needs to be visible
        # before the (much more inviting) group-comparison figure gets read as a
        # finding.
        fig_absolute_counts_qc(
            ac,
            out_file(opt$outdir, "absolute_counts_qc.png"),
            group_of = group_of
        )

        acstats <- NULL
        if (group_tests) {
            acstats <- stats_group_comparison(
                per_donor(ac),
                group_of,
                reference = opt$reference_group,
                value_col = "cells_per_ul",
                min_n = min_group_n
            )
            if (!is.null(acstats)) {
                write.csv(
                    acstats,
                    out_file(opt$outdir, "absolute_counts_stats.csv"),
                    row.names = FALSE
                )
                log_msg(
                    "wrote absolute_counts_stats.csv (",
                    nrow(acstats),
                    " tests)"
                )
            }
        }
        fig_group_comparison(
            ac,
            out_file(opt$outdir, "absolute_counts.png"),
            group_of = if (grouped) group_of else NULL,
            stats = acstats,
            reference = opt$reference_group,
            p_source = p_src,
            value_col = "cells_per_ul",
            value_label = "cells / \u00b5L",
            value_caveat = paste(
                "Counts from --absolute-counts, not from this run.",
                "Check absolute_counts_qc.png first."
            ),
            title_noun = "Absolute cell count (supplied)"
        )
    }
    invisible(NULL)
}

# The absolute counts of the sheet.
#
# Either from --absolute-counts, or from the sheet's count.<population>
# columns. Both are read into the same long table.
report_absolute_counts <- function(
    opt,
    sheet,
    smap,
    verdicts,
    group_of,
    p_src,
    grouped,
    min_group_n,
    group_tests,
    per_donor
) {
    ac_path <- opt[["absolute_counts", exact = TRUE]]
    if (!is.null(ac_path) || !is.null(sheet$counts)) {
        log_step("STEP 7b - absolute cell counts")
        ac <- if (!is.null(sheet$counts)) {
            sheet$counts
        } else {
            load_absolute_counts(ac_path, smap, opt$outdir)
        }
        if (!is.null(ac)) {
            run_samples <- names(verdicts)
            not_in_run <- setdiff(unique(ac$sample_id), run_samples)
            if (length(not_in_run)) {
                log_msg(
                    "  NOTE --absolute-counts: ",
                    length(not_in_run),
                    " matched sample(s) are not part of this run (different ",
                    "--dir/--files subset?), dropped: ",
                    paste(not_in_run, collapse = ", ")
                )
                ac <- ac[ac$sample_id %in% run_samples, , drop = FALSE]
            }
            missing_from_ac <- setdiff(run_samples, unique(ac$sample_id))
            if (length(missing_from_ac)) {
                log_msg(
                    "  NOTE --absolute-counts: ",
                    length(missing_from_ac),
                    " sample(s) in this",
                    " run have no matching row in the counts file: ",
                    paste(missing_from_ac, collapse = ", ")
                )
            }

            compare_absolute_counts(
                opt,
                verdicts,
                group_of,
                p_src,
                grouped,
                min_group_n,
                group_tests,
                per_donor,
                ac
            )
        }
    }
    invisible(NULL)
}

# The figures of the uncertainty and of the signal over time.
#
# Drawn here and not at STEP 4b, because the first of them needs the study
# groups.
draw_uncertainty <- function(opt, acq_qc, unc, group_of, grouped) {
    if (!is.null(unc)) {
        ext_ok("gate uncertainty figures", {
            fig_frequency_uncertainty(
                unc$frequencies,
                out_file(opt$outdir, "frequency_uncertainty.png"),
                group_of = if (grouped) group_of else NULL
            )
            fig_uncertainty_budget(
                unc$budget,
                out_file(opt$outdir, "uncertainty_budget.png")
            )
            fig_detection_limits(
                unc$frequencies,
                out_file(opt$outdir, "detection_limits.png")
            )
        })
    }
    # Drawn here rather than at STEP 1b, where it is computed, so that adding
    # this diagnostic leaves every pre-existing figure byte-identical. See the
    # note at STEP 1b.
    if (!is.null(acq_qc) && !is.null(acq_qc$bins)) {
        ext_ok("acquisition QC figure", {
            fig_acquisition_qc(
                acq_qc$bins,
                out_file(opt$outdir, "acquisition_qc.png"),
                summary = acq_qc$summary
            )
        })
    }
    invisible(NULL)
}

# Marker intensity within populations, tested on samples.
test_marker_state <- function(
    opt,
    spec,
    smap,
    scale_lab,
    mfi,
    group_of,
    p_src,
    grouped,
    min_group_n,
    group_tests,
    per_donor
) {
    if (!isTRUE(opt$no_differential_state) && !is.null(mfi) && TRUE) {
        ext_ok("differential state", {
            ms <- if (group_tests) {
                stats_marker_state(
                    per_donor(mfi, min_cells = 20L),
                    group_of,
                    reference = opt$reference_group,
                    min_n = min_group_n,
                    spec = spec
                )
            } else {
                NULL
            }
            if (
                group_tests &&
                    identical(tolower(opt$state_test %||% "rank"), "limma")
            ) {
                .blk <- if (
                    !is.null(opt$paired_column) &&
                        !is.null(smap) &&
                        all(c("sample_id", opt$paired_column) %in% names(smap))
                ) {
                    setNames(
                        as.character(smap[[opt$paired_column]]),
                        as.character(smap$sample_id)
                    )
                } else {
                    NULL
                }
                .ml <- stats_marker_state_limma(
                    per_donor(mfi, min_cells = 20L),
                    group_of,
                    reference = opt$reference_group,
                    spec = spec,
                    block = .blk
                )
                if (!is.null(.ml)) {
                    write.csv(
                        .ml,
                        out_file(opt$outdir, "marker_state_stats_limma.csv"),
                        row.names = FALSE
                    )
                    log_msg(
                        "wrote marker_state_stats_limma.csv (",
                        nrow(.ml),
                        " moderated test(s); ",
                        sum(.ml$significant_BH),
                        " with BH p < 0.05; the rank test stays primary)"
                    )
                }
            }
            if (!is.null(ms)) {
                write.csv(
                    ms,
                    out_file(opt$outdir, "marker_state_stats.csv"),
                    row.names = FALSE
                )
                log_msg(
                    "wrote marker_state_stats.csv (",
                    nrow(ms),
                    " tests; ",
                    sum(ms$significant_raw, na.rm = TRUE),
                    " with raw p<0.05, ",
                    sum(ms$significant_BH, na.rm = TRUE),
                    " surviving BH)"
                )
                log_msg(
                    "  NOTE these are SAMPLE-level tests (n = donors). ",
                    "subcluster_marker_shifts.csv ranks the same kind of ",
                    "shift over POOLED CELLS and carries no p-value, the two ",
                    "answer different questions and should not be read as one."
                )
            }
            fig_marker_state(
                mfi,
                out_file(opt$outdir, "marker_state.png"),
                group_of = if (grouped) group_of else NULL,
                stats = ms,
                reference = opt$reference_group,
                p_source = p_src,
                scale_label = scale_lab
            )
        })
    }
    invisible(NULL)
}

# The heatmaps of phenotype and composition.
draw_heatmaps <- function(opt, spec, scale_lab, mfi, gcol, grouped, cells_all) {
    if (!isTRUE(opt$no_heatmaps) && TRUE) {
        ext_ok("phenotype heatmap", {
            if (!is.null(mfi)) {
                fig_population_marker_heatmap(
                    mfi,
                    out_file(opt$outdir, "population_marker_heatmap.png"),
                    annotate_expected = expected_positive_markers(spec),
                    scale_label = scale_lab
                )
            }
        })
        ext_ok("cohort composition heatmap", {
            if (!is.null(cells_all) && grouped) {
                fig_cohort_confusion(
                    cells_all,
                    out_file(opt$outdir, "cohort_composition_heatmap.png"),
                    group_col = gcol
                )
            }
        })
    }
    invisible(NULL)
}

# The marker intensity table per group, with its figures.
#
# Written on every run, grouped or not, and not under --no-heatmaps: the
# table is the deliverable and the figures only make it readable. One heatmap
# with the value in every tile and one dot plot per panel; a faceted heatmap
# per study group where there are groups. See R/figures-mfi.R.
summarise_marker_intensity <- function(
    opt,
    transforms,
    freq,
    mfi,
    mfi_scatter,
    group_of,
    gcol,
    grouped
) {
    ext_ok("MFI summary", {
        if (!is.null(mfi) && nrow(mfi)) {
            .ms <- summarise_mfi(
                mfi,
                transforms = transforms,
                group_of = if (grouped) group_of else NULL,
                scatter = mfi_scatter
            )
            if (!is.null(.ms) && nrow(.ms)) {
                write.csv(
                    .ms,
                    out_file(opt$outdir, "population_mfi_summary.csv"),
                    row.names = FALSE
                )
                log_msg(
                    "wrote population_mfi_summary.csv (",
                    nrow(.ms),
                    " rows: ",
                    length(unique(.ms$population)),
                    " population(s) x ",
                    length(unique(.ms$marker)),
                    " marker(s)",
                    if (grouped) ", overall and per group" else "",
                    ")"
                )
                .fq <- if (!is.null(freq)) qc_pass_rows(freq) else NULL
                for (.pn in unique(.ms$panel)) {
                    .sfx <- if (length(unique(.ms$panel)) > 1L) {
                        paste0("_", .pn)
                    } else {
                        ""
                    }
                    .plab <- if (nzchar(.sfx)) paste0(", ", .pn) else ""
                    .sub <- .ms[.ms$panel == .pn, , drop = FALSE]
                    .share <- if (!is.null(.fq) && nrow(.fq)) {
                        .f <- if ("panel" %in% names(.fq)) {
                            .fq[
                                is.na(.fq$panel) | .fq$panel == .pn,
                                ,
                                drop = FALSE
                            ]
                        } else {
                            .fq
                        }
                        tapply(
                            .f$pct_of_cd45_pos,
                            .f$population,
                            stats::median,
                            na.rm = TRUE
                        )
                    } else {
                        NULL
                    }
                    .tr_lab <- transforms[[.pn]]$method %||% "transformed"
                    fig_mfi_heatmap(
                        .sub,
                        out_file(
                            opt$outdir,
                            paste0("population_mfi_heatmap", .sfx, ".png")
                        ),
                        freq = .share,
                        freq_label = "median % of CD45+",
                        title = paste0(
                            "Median fluorescence intensity per population",
                            .plab
                        ),
                        subtitle = paste0(
                            "Number: median of the sample medians, in ",
                            "instrument units. Colour: ",
                            .tr_lab,
                            " value, scaled per ",
                            "marker (1st to 99th percentile)"
                        )
                    )
                    fig_mfi_dotplot(
                        .sub,
                        out_file(
                            opt$outdir,
                            paste0("population_mfi_dotplot", .sfx, ".png")
                        ),
                        title = paste0(
                            "Percent positive and intensity per population",
                            .plab
                        ),
                        subtitle = paste0(
                            "Dot size: median percent of cells above the cut ",
                            "of their own sample. Colour: median intensity, ",
                            "scaled per marker"
                        )
                    )
                    if (grouped) {
                        fig_mfi_heatmap(
                            .sub,
                            out_file(
                                opt$outdir,
                                paste0(
                                    "population_mfi_heatmap_by_group",
                                    .sfx,
                                    ".png"
                                )
                            ),
                            by_group = TRUE,
                            title = paste0(
                                "Median fluorescence intensity per ",
                                gcol,
                                .plab
                            ),
                            subtitle = paste0(
                                "Same colour scale in every panel; darker ",
                                "means dimmer. Values in instrument units"
                            )
                        )
                    }
                }
            }
        }
    })
    invisible(NULL)
}

# The compositional test beside the rank tests.
test_composition <- function(
    opt,
    fpr,
    gates,
    verdicts,
    pops,
    freq,
    group_of,
    group_tests,
    per_donor
) {
    if (
        !isTRUE(opt$no_compositional) && group_tests && !is.null(freq) && TRUE
    ) {
        ext_ok("compositional analysis", {
            # The CLR is computed per sample, and a sample belongs to one panel,
            # so the geometric mean is not taken across panels. The table of the
            # tests holds all panels, as population_frequencies.csv does.
            if (length(fpr$panels) > 1L) {
                log_msg(
                    "  NOTE multi-panel run: CLR is computed within each ",
                    "sample (so never across panels), but the stats table ",
                    "below pools panels, as population_frequencies.csv does."
                )
            }
            # The parts are the exclusive labels and not the declared
            # populations. The gates of the populations are nested and overlap,
            # so their percentages are no parts of one whole. Every CD45+ cell
            # has one label, with the remainder included, so the counts of the
            # labels are a composition. Only the samples of the cohort are used,
            # because the zero replacement depends on the smallest share in the
            # table.
            fexcl <- qc_pass_rows(exclusive_label_frequencies(
                pops,
                gates,
                verdicts,
                fpr$assignment
            ))
            fclr <- clr_frequencies(fexcl)
            if (!is.null(fclr)) {
                cstats <- stats_group_comparison(
                    per_donor(fclr),
                    group_of,
                    reference = opt$reference_group,
                    value_col = "clr"
                )
                if (!is.null(cstats)) {
                    write.csv(
                        cstats,
                        out_file(opt$outdir, "compositional_clr_stats.csv"),
                        row.names = FALSE
                    )
                    log_msg(
                        "wrote compositional_clr_stats.csv (",
                        nrow(cstats),
                        " tests on centred log-ratios; ",
                        attr(fclr, "clr_n_zeros"),
                        " zero value(s) replaced at ",
                        if (is.finite(attr(fclr, "clr_delta") %||% NA_real_)) {
                            paste0(
                                "delta = ",
                                signif(attr(fclr, "clr_delta"), 3)
                            )
                        } else {
                            "65% of each sample's one-event detection limit"
                        },
                        ")"
                    )
                    raw <- try(
                        stats_group_comparison(
                            per_donor(fexcl),
                            group_of,
                            reference = opt$reference_group,
                            value_col = "pct_of_cd45_pos"
                        ),
                        silent = TRUE
                    )
                    if (inherits(raw, "try-error")) {
                        log_msg(
                            "  WARNING compositional concordance not written: ",
                            conditionMessage(attr(raw, "condition"))
                        )
                    }
                    if (!inherits(raw, "try-error")) {
                        conc <- compositional_concordance(raw, cstats)
                        if (!is.null(conc)) {
                            write.csv(
                                conc,
                                out_file(
                                    opt$outdir,
                                    "compositional_concordance.csv"
                                ),
                                row.names = FALSE
                            )
                            n_art <- sum(grepl("^raw_only", conc$verdict))
                            n_msk <- sum(grepl("^clr_only", conc$verdict))
                            log_msg(
                                "wrote compositional_concordance.csv (",
                                sum(conc$verdict == "robust_to_composition"),
                                " robust, ",
                                n_art,
                                " raw-only, ",
                                n_msk,
                                " CLR-only)"
                            )
                            if (n_art > 0) {
                                log_msg(
                                    "  NOTE ",
                                    n_art,
                                    " comparison(s) are significant on raw ",
                                    "percentages but NOT on CLR. Percentages ",
                                    "are forced to sum to 100, so those may ",
                                    "be a consequence of another population ",
                                    "moving rather than their own change."
                                )
                            }
                        }
                    }
                }
            }
        })
    }
    invisible(NULL)
}

# The count model beside the rank tests (--edger).
#
# diffcyt-DA-edgeR on each panel's exclusive-label counts; beside the rank
# tests, never instead of them. See stats_edger_abundance().
test_with_edger <- function(
    opt,
    spec,
    smap,
    fpr,
    gates,
    verdicts,
    pops,
    freq,
    group_of,
    min_group_n,
    group_tests,
    per_donor
) {
    if (isTRUE(opt$edger) && group_tests && !is.null(pops)) {
        .edger_test <- match.arg(
            tolower(opt$edger_test %||% "lrt"),
            c("lrt", "ql")
        )
        .edger_norm <- if (
            identical(toupper(opt$edger_norm %||% "none"), "TMM")
        ) {
            "TMM"
        } else {
            "none"
        }
        # Paired designs are blocked by donor; see stats_edger_abundance().
        .edger_block <- if (
            !is.null(opt$paired_column) &&
                !is.null(smap) &&
                all(c("sample_id", opt$paired_column) %in% names(smap))
        ) {
            setNames(
                as.character(smap[[opt$paired_column]]),
                as.character(smap$sample_id)
            )
        } else {
            NULL
        }
        ext_ok("edgeR count-model abundance", {
            .cnt <- per_donor(exclusive_label_frequencies(
                pops,
                gates,
                verdicts,
                fpr$assignment
            ))
            .res <- list()
            for (.pn in unique(stats::na.omit(.cnt$panel %||% NA_character_))) {
                .r <- stats_edger_abundance(
                    .cnt[.cnt$panel == .pn, , drop = FALSE],
                    group_of,
                    reference = opt$reference_group,
                    min_n = min_group_n,
                    test = .edger_test,
                    norm = .edger_norm,
                    block = .edger_block
                )
                if (!is.null(.r)) {
                    .r$panel <- .pn
                    .res[[.pn]] <- .r
                }
            }
            if (all(is.na(.cnt$panel))) {
                .r <- stats_edger_abundance(
                    .cnt,
                    group_of,
                    reference = opt$reference_group,
                    min_n = min_group_n,
                    test = .edger_test,
                    norm = .edger_norm,
                    block = .edger_block
                )
                if (!is.null(.r)) .res[["all"]] <- .r
            }
            if (length(.res)) {
                .er <- do.call(rbind, .res)
                write.csv(
                    .er,
                    out_file(opt$outdir, "edger_abundance_stats.csv"),
                    row.names = FALSE
                )
                log_msg(
                    "wrote edger_abundance_stats.csv (",
                    nrow(.er),
                    " test(s), ",
                    sum(.er$significant_BH),
                    " with BH-adjusted p < 0.05). A count model of exclusive ",
                    "labels, beside the rank tests on percentages"
                )
            } else {
                log_msg(
                    "  NOTE --edger: no comparison had enough samples per ",
                    "group or populations with enough cells to test"
                )
            }
        })
        if (
            isTRUE(opt$edger_nested) &&
                !is.null(freq) &&
                all(c("count", "n_parent_events") %in% names(freq))
        ) {
            ext_ok("edgeR nested populations", {
                .fq <- per_donor(freq[!is.na(freq$count), , drop = FALSE])
                .den <- nested_parent_denominators(.fq, attr(spec, "parents"))
                .Pm <- stats::xtabs(
                    .den ~ population + sample_id,
                    data = cbind(.fq, .den = .den)
                )
                .Pm <- matrix(
                    as.numeric(.Pm),
                    nrow(.Pm),
                    dimnames = dimnames(.Pm)
                )
                .rn <- stats_edger_abundance(
                    .fq,
                    group_of,
                    reference = opt$reference_group,
                    min_n = min_group_n,
                    test = .edger_test,
                    norm = "none",
                    block = .edger_block,
                    offset_counts = .Pm
                )
                if (!is.null(.rn)) {
                    write.csv(
                        .rn,
                        out_file(opt$outdir, "edger_nested_stats.csv"),
                        row.names = FALSE
                    )
                    log_msg(
                        "wrote edger_nested_stats.csv (",
                        nrow(.rn),
                        " test(s), each population as a share of its parent, ",
                        "count model with a parent-count offset)"
                    )
                }
            })
        }
    } else if (isTRUE(opt$edger)) {
        log_msg(
            "  NOTE --edger: no between-group test runs on this cohort (",
            if (isTRUE(opt$no_group_tests)) {
                "--no-group-tests"
            } else {
                "no grouping"
            },
            "), so no edgeR test either"
        )
    }
    invisible(NULL)
}

# Subject attributes that differ between the groups.
report_confounding <- function(
    opt,
    smap,
    patients,
    freq,
    group_of,
    grouped,
    per_donor
) {
    if (!isTRUE(opt$no_confounding) && grouped && !is.null(freq) && TRUE) {
        ext_ok("confounding diagnostic", {
            cvs <- trimws(strsplit(opt$covariates %||% "age,sex", ",")[[1]])
            cvs <- cvs[nzchar(cvs)]
            cf <- stats_confounding(
                per_donor(freq),
                patients,
                smap,
                group_of,
                covariates = cvs
            )
            if (!is.null(cf)) {
                write.csv(
                    cf,
                    out_file(opt$outdir, "confounding_diagnostics.csv"),
                    row.names = FALSE
                )
                hi <- sum(grepl("^HIGH", cf$confounder_risk))
                log_msg(
                    "wrote confounding_diagnostics.csv (",
                    nrow(cf),
                    " checks; ",
                    hi,
                    " flagged HIGH)"
                )
                if (hi > 0) {
                    log_msg(
                        "  NOTE ",
                        hi,
                        " population(s) have a covariate that is BOTH ",
                        "unbalanced across cohorts AND associated with ",
                        "abundance within cohorts. For those, a cohort ",
                        "difference and a covariate difference are not ",
                        "separable by this design."
                    )
                }
            }
        })
    }
    invisible(NULL)
}

# The rank test adjusted for covariates (--rank-ancova).
#
# A between-group test, so it follows group_tests; its own block, so neither
# --no-confounding nor a failed diagnostic takes it down.
test_with_covariates <- function(
    opt,
    smap,
    patients,
    freq,
    group_of,
    group_tests,
    per_donor
) {
    if (isTRUE(opt$rank_ancova) && group_tests && !is.null(freq)) {
        ext_ok("rank ANCOVA", {
            cvs <- trimws(strsplit(opt$covariates %||% "age,sex", ",")[[1]])
            cvs <- cvs[nzchar(cvs)]
            ra <- stats_rank_ancova(
                per_donor(freq),
                patients,
                smap,
                group_of,
                covariates = cvs
            )
            if (!is.null(ra)) {
                write.csv(
                    ra,
                    out_file(opt$outdir, "covariate_adjusted_stats.csv"),
                    row.names = FALSE
                )
                log_msg(
                    "wrote covariate_adjusted_stats.csv (",
                    nrow(ra),
                    " EXPLORATORY rank-ANCOVA fits; ",
                    sum(grepl("^NOT FITTED", ra$status)),
                    " refused for too few residual df)"
                )
            }
        })
    } else if (isTRUE(opt$rank_ancova)) {
        log_msg(
            "  NOTE --rank-ancova: no between-group test runs on this cohort (",
            if (isTRUE(opt$no_group_tests)) {
                "--no-group-tests"
            } else {
                "no grouping"
            },
            "), so no rank ANCOVA either"
        )
    }
    invisible(NULL)
}

# Writes and draws the clinical associations.
report_clinical_tests <- function(opt, freq, have, clin, ca) {
    if (!is.null(ca)) {
        if (!is.null(ca$populations)) {
            write.csv(
                ca$populations,
                out_file(opt$outdir, "clinical_association.csv"),
                row.names = FALSE
            )
            if (!is.null(attr(ca$populations, "skipped"))) {
                write.csv(
                    attr(ca$populations, "skipped"),
                    out_file(opt$outdir, "clinical_variables_not_tested.csv"),
                    row.names = FALSE
                )
            }
            log_msg(
                "wrote clinical_association.csv (",
                nrow(ca$populations),
                " population x variable test(s), ",
                sum(ca$populations$significant_BH, na.rm = TRUE),
                " significant after BH within variable; ",
                sum(ca$populations$underpowered, na.rm = TRUE),
                " on fewer than 10 samples)"
            )
            fig_clinical_heatmap(
                ca$populations,
                "population",
                out_file(opt$outdir, "clinical_association.png"),
                title = "Clinical variables and population abundance"
            )
            for (cv in have) {
                .cvsafe <- gsub("[^A-Za-z0-9]+", "_", cv)
                fig_clinical_detail(
                    freq,
                    clin[[cv]],
                    cv,
                    out_file(opt$outdir, paste0("clinical_", .cvsafe, ".png"))
                )
                # The scatter shows the data, the forest shows how well the
                # effect is pinned down. Both per variable, because an interval
                # is only readable against one axis at a time.
                fig_clinical_forest(
                    ca$populations,
                    "population",
                    cv,
                    out_file(
                        opt$outdir,
                        paste0("clinical_effects_", .cvsafe, ".png")
                    )
                )
            }
            # One picture of the whole cohort: severity, outcome, timepoint and
            # infection focus as strips over the population matrix.
            # Visit first, then the study group inside it: the two design
            # variables, so each timepoint is a contiguous block of columns and
            # the groups line up the same way within every block. Ordering by a
            # severity score instead scattered the visits and made the gradient
            # it produces look like a result.
            fig_clinical_landscape(
                freq,
                clin,
                out_file(opt$outdir, "clinical_landscape.png"),
                order_by = intersect(
                    c("timepoint", opt$group_column),
                    names(clin)
                )
            )
        }
        if (!is.null(ca$markers)) {
            write.csv(
                ca$markers,
                out_file(opt$outdir, "clinical_association_markers.csv"),
                row.names = FALSE
            )
            log_msg(
                "wrote clinical_association_markers.csv (",
                nrow(ca$markers),
                " population x marker x variable test(s))"
            )
            fig_clinical_heatmap(
                ca$markers,
                "population_marker",
                out_file(opt$outdir, "clinical_association_markers.png"),
                title = "Clinical variables and marker intensity per population"
            )
        }
    } else {
        log_msg(
            "  NOTE clinical association produced no testable pair; every ",
            "variable was constant, all-missing, or below the minimum sample ",
            "count"
        )
    }
    invisible(NULL)
}

# Clinical variables against populations and markers.
#
# Clinical variables against populations and markers. Read from the sheet,
# because `patients` holds only a fixed set of attributes and other columns,
# such as a severity score, stay in the sheet.
test_clinical <- function(opt, smap, patients, freq, mfi, fx) {
    clin <- NULL
    pat_of <- NULL
    clin_opt <- opt[["clinical_columns", exact = TRUE]]
    if (!is.null(clin_opt) && nzchar(clin_opt) && !is.null(smap)) {
        ext_ok("clinical association", {
            cl <- trimws(strsplit(clin_opt, ",")[[1]])
            cl <- cl[nzchar(cl)]
            .sid <- as.character(smap$sample_id %||% smap$file)
            # A clinical column can be in either table, so both are searched.
            # read_samplesheet() moves the attributes it recognises (age_years,
            # sex, infection_focus, cohort and others) into `patients`, keyed by
            # patient_id. The others stay in the map.
            .clin_lookup <- function(cv) {
                if (cv %in% names(smap)) {
                    return(stats::setNames(smap[[cv]], .sid))
                }
                if (
                    !is.null(patients) &&
                        cv %in% names(patients) &&
                        "patient_id" %in% names(smap)
                ) {
                    row <- match(
                        norm_id(smap$patient_id),
                        norm_id(patients$patient_id)
                    )
                    return(stats::setNames(patients[[cv]][row], .sid))
                }
                NULL
            }
            found <- stats::setNames(lapply(cl, .clin_lookup), cl)
            have <- cl[!vapply(found, is.null, logical(1))]
            miss <- setdiff(cl, have)
            if (length(miss)) {
                log_msg(
                    "  NOTE --clinical-columns in neither the sample map nor ",
                    "the patient attributes, skipped: ",
                    paste(miss, collapse = ", ")
                )
            }
            if (length(have)) {
                clin <- found[have]
                # before the association, and outside the branch that needs it
                # to have produced something. This figure is about the sheet's
                # own columns: it needs no frequency table and no estimable
                # test, and on a cohort too small for the association it is the
                # one thing still worth drawing, whether the variables the study
                # collected say the same thing twice.
                fig_clinical_correlogram(
                    clin,
                    out_file(opt$outdir, "clinical_variables_correlation.png")
                )
                # The patient of each sample is needed for the tests. A column
                # that is constant within a patient is tested on one value per
                # patient; see clin_variable_unit().
                pat_of <- if ("patient_id" %in% names(smap)) {
                    stats::setNames(as.character(smap$patient_id), .sid)
                } else {
                    NULL
                }
                # Marker intensity within populations: the pairs
                # functional_markers.csv scopes as interpretable, every pair
                # only where no block resolved.
                ca <- stats_clinical_association(
                    freq,
                    if (!is.null(fx) && nrow(fx)) fx else mfi,
                    clin,
                    patient_of = pat_of
                )
                report_clinical_tests(opt, freq, have, clin, ca)
            }
        })
    }
    list(clin_opt = clin_opt, clin = clin, pat_of = pat_of)
}
