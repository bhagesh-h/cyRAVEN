# Steps that explain clusters and labels, and write the last reports.
# They are called in the order that pipeline.R gives; see run-state.R.

# The samples whose detector names the exported gates of one embedding use:
# those of its panel, or all where the embedding is not the one of a single
# panel.
in_panel <- function(pn, fpr, reads) {
    s <- names(fpr$assignment)[fpr$assignment %in% pn]
    if (length(s)) s else names(reads)
}

# Gates for the clusters that match no population.
#
# Learned gating strategies for undescribed clusters, only on request.
# A gate is fitted to each cluster that matches no population. The
# results are not used by the analysis.
explain_clusters <- function(
    opt,
    ext_spill,
    reads,
    fpr,
    transforms,
    embeddings,
    pn,
    sfx2,
    ec,
    uc,
    ag
) {
    if (isTRUE(opt$explain_clusters) && !is.null(ag)) {
        ext_ok(paste0("learned gate proposals (", pn, ")"), {
            ex <- explain_unmatched_clusters(
                ec,
                uc$cluster,
                embeddings[[pn]]$features,
                ag,
                max_clusters = opt$explain_max_clusters %||% 4L,
                max_depth = opt$explain_max_depth %||% 4L
            )
            if (!is.null(ex)) {
                write.csv(
                    ex$summary,
                    out_file(
                        opt$outdir,
                        paste0("cluster_gate_proposals", sfx2, ".csv")
                    ),
                    row.names = FALSE
                )
                write.csv(
                    ex$polygons,
                    out_file(
                        opt$outdir,
                        paste0("cluster_gate_polygons", sfx2, ".csv")
                    ),
                    row.names = FALSE
                )
                if (isTRUE(opt$export_gates)) {
                    ext_ok(paste0("gate export (", pn, ")"), {
                        .tr <- transforms[[pn]]
                        write_gating_ml(
                            ex$polygons,
                            out_file(
                                opt$outdir,
                                paste0("cluster_gates", sfx2, ".gatingml.xml")
                            ),
                            transform = .tr,
                            id_col = "cluster",
                            x_col = "x_asinh",
                            y_col = "y_asinh",
                            channel_map = gating_ml_markers(reads[in_panel(
                                pn,
                                fpr,
                                reads
                            )]),
                            compensation_ref = gating_ml_compensation(reads),
                            spillover = gating_ml_spillover(
                                reads[in_panel(pn, fpr, reads)],
                                ext_spill
                            )
                        )
                        .lin <- polygons_linear_table(
                            ex$polygons,
                            .tr,
                            id_col = "cluster",
                            x_col = "x_asinh",
                            y_col = "y_asinh"
                        )
                        if (!is.null(.lin)) {
                            write.csv(
                                .lin,
                                out_file(
                                    opt$outdir,
                                    paste0(
                                        "cluster_gate_polygons_linear",
                                        sfx2,
                                        ".csv"
                                    )
                                ),
                                row.names = FALSE
                            )
                        }
                    })
                }
                log_msg(
                    "wrote cluster_gate_proposals",
                    sfx2,
                    ".csv and cluster_gate_polygons",
                    sfx2,
                    ".csv (",
                    length(ex$strategies),
                    " strategy/strategies)"
                )
                log_msg(
                    "  NOTE a proposed gate is DESCRIPTIVE. It says where ",
                    "these cells sit in marker space, not that they are a ",
                    "real population. Metrics are held-out, but the cluster ",
                    "itself came from the same cells."
                )
                # Not `fx`: ext_ok() evaluates in this function's frame, so the
                # name would overwrite the functional-marker table that the
                # timepoint split reads later.
                .fxm <- as.matrix(ec[,
                    intersect(embeddings[[pn]]$features, names(ec)),
                    drop = FALSE
                ])
                for (kk in names(ex$strategies)) {
                    fig_gate_strategy(
                        .fxm,
                        as.integer(uc$cluster == as.integer(kk)),
                        ex$strategies[[kk]],
                        out_file(
                            opt$outdir,
                            paste0("cluster_gate_strategy_", kk, sfx2, ".png")
                        ),
                        label = paste0("cluster ", kk)
                    )
                }
            }
        })
    }
    invisible(NULL)
}

# Clusters the cells of one panel and compares the clusters with the gates.
cluster_panel <- function(
    opt,
    spec,
    ext_spill,
    reads,
    fpr,
    transforms,
    embeddings,
    all_cells,
    pn
) {
    sfx2 <- if (length(embeddings) > 1L) paste0("_", pn) else ""
    # Every embedded cell, the unlabelled remainder included: hiding it
    # (the figure copy, without --other) left the agreement nothing to call
    # an undescribed population, which is what the check is for.
    ec <- all_cells[[pn]] %||% embeddings[[pn]]$cells
    uc <- run_unsupervised_clusters(
        ec,
        embeddings[[pn]]$features,
        n_clusters = opt$cluster_k,
        grid = opt$cluster_grid,
        seed = opt$seed,
        scale_method = umap_scale_method(opt)
    )
    if (!is.null(uc)) {
        out <- data.frame(
            sample_id = ec$sample_id,
            event_index = ec$event_index,
            population_label = ec$population_label,
            cluster = uc$cluster,
            som_node = uc$node,
            stringsAsFactors = FALSE
        )
        write.csv(
            out,
            out_file(opt$outdir, paste0("unsupervised_clusters", sfx2, ".csv")),
            row.names = FALSE
        )
        ag <- cluster_gate_agreement(
            ec,
            uc$cluster,
            spec = spec,
            cluster_markers = uc$markers
        )
        if (!is.null(ag)) {
            write.csv(
                ag$per_cluster,
                out_file(
                    opt$outdir,
                    paste0("cluster_gate_agreement_clusters", sfx2, ".csv")
                ),
                row.names = FALSE
            )
            write.csv(
                ag$per_population,
                out_file(
                    opt$outdir,
                    paste0("cluster_gate_agreement_populations", sfx2, ".csv")
                ),
                row.names = FALSE
            )
            nun <- sum(grepl("^UNDESCRIBED", ag$per_cluster$interpretation))
            nsus <- sum(grepl("^SUSPECT", ag$per_population$interpretation))
            log_msg(
                "wrote cluster_gate_agreement_*",
                sfx2,
                ".csv (",
                nun,
                " undescribed cluster(s), ",
                nsus,
                " population(s) with a suspect threshold)"
            )
            if (nsus > 0) {
                log_msg(
                    "  NOTE a population flagged SUSPECT THRESHOLD has cells ",
                    "that cluster together phenotypically but fail its ",
                    "Boolean gate. That is a gating problem, not a biological ",
                    "result."
                )
            }
        }
        fig_unsupervised_clusters(
            ec,
            uc$cluster,
            out_file(opt$outdir, paste0("unsupervised_clusters", sfx2, ".png")),
            agreement = ag,
            panel_label = pn
        )

        explain_clusters(
            opt,
            ext_spill,
            reads,
            fpr,
            transforms,
            embeddings,
            pn,
            sfx2,
            ec,
            uc,
            ag
        )
    }
    invisible(NULL)
}

# Unsupervised clusters beside the gates (--cluster).
cluster_cells <- function(
    opt,
    spec,
    ext_spill,
    reads,
    fpr,
    transforms,
    embeddings,
    all_cells
) {
    if (isTRUE(opt$unsupervised) && TRUE) {
        for (pn in names(embeddings)) {
            ext_ok(paste0("unsupervised clustering (", pn, ")"), {
                cluster_panel(
                    opt,
                    spec,
                    ext_spill,
                    reads,
                    fpr,
                    transforms,
                    embeddings,
                    all_cells,
                    pn
                )
            })
        }
    }
    invisible(NULL)
}

# Gates that reproduce the external labels in one panel.
explain_panel_labels <- function(
    opt,
    smap,
    ext_spill,
    reads,
    fpr,
    transforms,
    embeddings,
    all_cells,
    cell_lab,
    pn
) {
    sfx3 <- if (length(embeddings) > 1L) paste0("_", pn) else ""
    # Every gated cell is joined; explain_external_labels() fits on the
    # labelled ones only, since an unlabelled cell's type is unknown.
    .ec <- join_external_labels(
        all_cells[[pn]] %||% embeddings[[pn]]$cells,
        cell_lab
    )
    if (is.null(.ec)) {
        return(invisible(NULL))
    }
    # The person, where the sample map names one: with several samples per
    # person, leaving out one sample keeps the same person in training.
    .ec$.donor <- as.character(.ec$sample_id)
    if (!is.null(smap) && all(c("sample_id", "patient_id") %in% names(smap))) {
        .who <- as.character(smap$patient_id)[match(
            .ec$.donor,
            as.character(smap$sample_id)
        )]
        .ec$.donor[!is.na(.who)] <- .who[!is.na(.who)]
    }
    .ld <- label_disagreement(
        .ec,
        embeddings[[pn]]$features,
        .ec$.donor,
        max_cells = opt$transfer_max_cells %||% 20000L,
        cores = n_cores(opt$threads),
        seed = opt$seed %||% 42L
    )
    if (!is.null(.ld)) {
        write.csv(
            .ld$summary,
            out_file(opt$outdir, paste0("label_disagreement", sfx3, ".csv")),
            row.names = FALSE
        )
        write.csv(
            .ld$per_donor,
            out_file(
                opt$outdir,
                paste0("label_disagreement_donors", sfx3, ".csv")
            ),
            row.names = FALSE
        )
        .top <- .ld$summary[
            is.finite(.ld$summary$share_disagree_worst) &
                .ld$summary$share_disagree_worst > 0.1,
            ,
            drop = FALSE
        ]
        log_msg(
            "  wrote label_disagreement",
            sfx3,
            ".csv (",
            nrow(.ld$summary),
            " label(s))",
            if (nrow(.top)) {
                paste0(
                    "; more than 10% of a donor's cells look like ",
                    "another label in the other donors: ",
                    paste(.top$label, collapse = ", ")
                )
            }
        )
    }
    .xl <- explain_external_labels(
        .ec,
        embeddings[[pn]]$features,
        donor_col = ".donor",
        seed = opt$seed %||% 42L,
        max_labels = opt$external_max_labels %||% 6L,
        max_donors = opt$transfer_max_donors %||% 8L,
        transfer_max_cells = opt$transfer_max_cells %||% 20000L,
        max_depth = opt$explain_max_depth %||% 4L
    )
    if (is.null(.xl)) {
        return(invisible(NULL))
    }
    write.csv(
        .xl$summary,
        out_file(opt$outdir, paste0("external_label_gates", sfx3, ".csv")),
        row.names = FALSE
    )
    if (!is.null(.xl$polygons)) {
        write.csv(
            .xl$polygons,
            out_file(
                opt$outdir,
                paste0("external_label_polygons", sfx3, ".csv")
            ),
            row.names = FALSE
        )
    }
    if (!is.null(.xl$transfer)) {
        write.csv(
            .xl$transfer,
            out_file(opt$outdir, paste0("gate_transferability", sfx3, ".csv")),
            row.names = FALSE
        )
        write.csv(
            .xl$transfer_summary,
            out_file(
                opt$outdir,
                paste0("gate_transferability_summary", sfx3, ".csv")
            ),
            row.names = FALSE
        )
        .weak <- .xl$transfer_summary[
            is.finite(.xl$transfer_summary$f1_min) &
                .xl$transfer_summary$f1_min < 0.5,
            ,
            drop = FALSE
        ]
        if (nrow(.weak)) {
            log_msg(
                "  NOTE ",
                nrow(.weak),
                " gate(s) score below F1 0.5 on at ",
                "least one held-out donor, so they describe the donors they ",
                "were fitted to rather than the population: ",
                paste(.weak$label, collapse = ", ")
            )
        }
    }
    for (kk in names(.xl$strategies)) {
        fig_gate_strategy(
            as.matrix(.ec[,
                intersect(embeddings[[pn]]$features, names(.ec)),
                drop = FALSE
            ]),
            as.integer(!is.na(.ec$external_label) & .ec$external_label == kk),
            .xl$strategies[[kk]],
            out_file(
                opt$outdir,
                paste0(
                    "external_label_strategy_",
                    gsub("[^A-Za-z0-9_.-]", "_", kk),
                    sfx3,
                    ".png"
                )
            ),
            label = kk
        )
    }
    if (isTRUE(opt$export_gates) && !is.null(.xl$polygons)) {
        ext_ok(paste0("gate export (", pn, ", external labels)"), {
            .tr <- transforms[[pn]]
            write_gating_ml(
                .xl$polygons,
                out_file(
                    opt$outdir,
                    paste0("external_label_gates", sfx3, ".gatingml.xml")
                ),
                transform = .tr,
                channel_map = gating_ml_markers(reads[in_panel(
                    pn,
                    fpr,
                    reads
                )]),
                compensation_ref = gating_ml_compensation(reads),
                spillover = gating_ml_spillover(
                    reads[in_panel(pn, fpr, reads)],
                    ext_spill
                )
            )
            .lin <- polygons_linear_table(.xl$polygons, .tr)
            if (!is.null(.lin)) {
                write.csv(
                    .lin,
                    out_file(
                        opt$outdir,
                        paste0("external_label_polygons_linear", sfx3, ".csv")
                    ),
                    row.names = FALSE
                )
            }
        })
    }
    invisible(NULL)
}

# Gates for the labels of another tool (--external-labels).
#
# Runs on the embedded cells, so it sits after the clustering block and needs
# nothing from it. What it produces is a gate for a population this package did
# not define, measured on donors it was not fitted to. Descriptive throughout:
# no scored population, frequency or test is touched.
explain_labels <- function(
    opt,
    smap,
    ext_spill,
    reads,
    fpr,
    transforms,
    embeddings,
    all_cells
) {
    if (!is.null(opt$external_labels)) {
        ext_ok("external label gates", {
            cell_lab <- read_external_labels(opt$external_labels)
            for (pn in names(embeddings)) {
                explain_panel_labels(
                    opt,
                    smap,
                    ext_spill,
                    reads,
                    fpr,
                    transforms,
                    embeddings,
                    all_cells,
                    cell_lab,
                    pn
                )
            }
        })
    }
    invisible(NULL)
}

# The run beside an accepted earlier run (--baseline).
#
# The second reference. thresholds_used.csv compares each sample against its
# peers in this run and catches one bad tube; this compares the run against a
# run that was accepted earlier and catches the case where everything moved
# together, which the peer check cannot see because the peers moved with it.
compare_with_baseline <- function(opt, spec, transforms, thr_all, freq) {
    drift_failed <- FALSE
    if (!is.null(opt$baseline)) {
        # The verdict is taken from what the block RETURNS rather than assigned
        # from inside it, so it does not depend on which environment .ext_ok's
        # promise happens to evaluate in.
        drift_failed <- isTRUE(ext_ok("specification conformance", {
            .bl <- read_spec_baseline(opt$baseline)
            .cf <- specification_conformance(
                thr_all,
                freq,
                spec,
                .bl,
                transform = opt$transform %||% "arcsinh",
                transforms = transforms
            )
            if (!is.null(.cf$markers)) {
                write.csv(
                    .cf$markers,
                    out_file(opt$outdir, "specification_conformance.csv"),
                    row.names = FALSE
                )
            }
            if (!is.null(.cf$populations)) {
                write.csv(
                    .cf$populations,
                    out_file(
                        opt$outdir,
                        "specification_conformance_populations.csv"
                    ),
                    row.names = FALSE
                )
            }
            if (!is.null(.cf$spec_changes)) {
                write.csv(
                    .cf$spec_changes,
                    out_file(opt$outdir, "specification_changes.csv"),
                    row.names = FALSE
                )
            }
            log_msg(
                "conformance against baseline of ",
                .cf$summary$baseline_created,
                ": ",
                .cf$summary$n_fail,
                " failure(s), ",
                .cf$summary$n_qualify,
                " qualified, ",
                .cf$summary$n_method_changed %||% 0L,
                " placed by a different method"
            )
            if ((.cf$summary$n_method_changed %||% 0L) > 0) {
                log_msg(
                    "  NOTE for some markers the baseline's cuts came from a ",
                    "control tube and this run's from the samples (or the ",
                    "reverse); their verdict is 'method changed', not a pass ",
                    "or a fail. Acquire the same control with the new batch, ",
                    "or re-baseline."
                )
            }
            if (isTRUE(.cf$summary$transform_changed)) {
                log_msg(
                    "  NOTE the transform differs from the baseline's, so ",
                    "thresholds are on a different scale and no marker ",
                    "comparison is meaningful. Re-baseline, or re-run with ",
                    "the baseline's transform."
                )
            }
            if (isTRUE(.cf$summary$spec_changed)) {
                log_msg(
                    "  NOTE the population specification changed since the ",
                    "baseline; see specification_changes.csv. A redefined ",
                    "population is a different measurement, not a drifting ",
                    "one."
                )
            }
            if (.cf$summary$n_fail > 0) {
                log_msg(
                    "  WARNING this run no longer places its cuts where the ",
                    "baseline did. Frequencies from the two runs are not the ",
                    "same measurement and should not be pooled until someone ",
                    "has looked."
                )
            }
            .cf$summary$n_fail > 0
        }))
    }
    drift_failed
}

# The accepted values of this run for a later comparison (--write-baseline).
write_run_baseline <- function(
    opt,
    spec,
    cofactors,
    transforms,
    thr_all,
    freq
) {
    if (!is.null(opt$write_baseline)) {
        ext_ok("baseline", {
            write_spec_baseline(
                opt$write_baseline,
                thr_all,
                freq,
                spec,
                opt,
                cofactors,
                transforms
            )
            log_msg(
                "wrote baseline ",
                opt$write_baseline,
                " (compare a later run against it with --baseline)"
            )
        })
    }
    invisible(NULL)
}

# The MIFlowCyt report.
#
# Written by default, from keywords and settings the run already has.
write_miflowcyt_report <- function(
    opt,
    spec,
    reads,
    fpr,
    removal,
    transforms,
    thr_all
) {
    if (!isTRUE(opt$no_miflowcyt)) {
        ext_ok("MIFlowCyt report", {
            write_miflowcyt(
                out_file(opt$outdir, "miflowcyt.md"),
                reads,
                opt = opt,
                spec = spec,
                transforms = transforms,
                fpr = fpr,
                thresholds = thr_all,
                removal = removal
            )
        })
    }
    invisible(NULL)
}

# The statistical methods used, and their assumptions.
#
# Immunophenotyping papers report t-tests and ANOVA; this run reports rank
# tests. statistical_methods.csv states every commonly reported method and
# what was done about it, and normality_tests.csv carries the Shapiro-Wilk
# and Brown-Forsythe results that justify the choice, so a reader can check
# it rather than take it on trust. Both are written on every run, including
# ungrouped ones, where the catalogue records why no test ran at all.
write_method_tables <- function(
    opt,
    unc,
    freq,
    group_of,
    group_tests,
    per_donor,
    gstats
) {
    ext_ok("statistical methods catalogue", {
        ngrp <- if (!is.null(group_of)) {
            length(unique(stats::na.omit(unname(group_of))))
        } else {
            NA_integer_
        }
        ntest <- if (!is.null(gstats)) {
            nrow(gstats)
        } else {
            NA_integer_
        }
        # What ran is read from what was written, so the catalogue cannot list a
        # test this run did not compute, or omit one it did.
        .wrote <- function(pat) length(output_list(opt$outdir, pat)) > 0L
        smt <- statistical_methods_table(
            n_groups = ngrp,
            paired = .wrote("^paired_comparison_stats\\.csv$"),
            n_tests = ntest,
            ran = list(
                group_tests = group_tests,
                parametric = .wrote("^parametric_tests.*\\.csv$"),
                compositional = .wrote("^compositional_clr_stats\\.csv$"),
                uncertainty = !is.null(unc),
                normality = !is.null(freq) && !is.null(group_of),
                batch = .wrote("^batch_mixing_stats\\.csv$"),
                confounding = .wrote("^confounding_diagnostics\\.csv$"),
                rank_ancova = .wrote("^covariate_adjusted_stats\\.csv$"),
                edger = .wrote("^edger_abundance_stats\\.csv$"),
                shared_day = .wrote("^shared_day_sensitivity\\.csv$"),
                mixed = .wrote("^mixed_abundance_stats\\.csv$")
            )
        )
        write.csv(
            smt,
            out_file(opt$outdir, "statistical_methods.csv"),
            row.names = FALSE
        )
        log_msg(
            "wrote statistical_methods.csv (",
            nrow(smt),
            " methods; ",
            sum(smt$role == "used"),
            " used)"
        )
    })
    ext_ok("normality and variance diagnostics", {
        if (!is.null(freq) && !is.null(group_of)) {
            nt <- normality_report(per_donor(freq), group_of)
            if (!is.null(nt) && nrow(nt)) {
                write.csv(
                    nt,
                    out_file(opt$outdir, "normality_tests.csv"),
                    row.names = FALSE
                )
                nnorm <- sum(grepl("^departs", nt$interpretation))
                log_msg(
                    "wrote normality_tests.csv (",
                    nrow(nt),
                    " tests; ",
                    nnorm,
                    " departing from normal). Shapiro-Wilk at these group ",
                    "sizes has little power, so a non-significant result is ",
                    "not evidence of normality -- which is the argument for ",
                    "the rank tests used above."
                )
            }
        }
    })
    invisible(NULL)
}

# Clusters all single cells (--explore).
#
# This step writes into <outdir>/explore/ and touches no existing
# output. Wrapped like every other extension, so a failure here cannot take
# down a run whose declared deliverables are already on disk.
explore_cells <- function(
    opt,
    fcs,
    cfg,
    smap,
    reads,
    fpr,
    gates,
    verdicts,
    transforms,
    pops,
    total_counts,
    group_of
) {
    if (isTRUE(opt$explore)) {
        ext_ok("explore mode", {
            # --maybe-learn is the only thing that lets the two analyses see
            # each other. Without it explore gets the transform and the group
            # labels and nothing else: the transform because it is a property of
            # the panel derived from the data rather than anything the
            # specification decided, and the group labels because they come from
            # the sample sheet, not from the analysis. Thresholds, QC verdicts,
            # scored populations and the confounding verdict are all products of
            # the declared run, so they are withheld, and explore names its
            # clusters against cuts it places on each sample's own cells (see
            # run_explore()).
            .learn <- isTRUE(opt$maybe_learn)
            .conf <- NULL
            if (.learn) {
                .cpath <- out_file(opt$outdir, "batch_group_confounding.csv")
                if (file.exists(.cpath)) {
                    .conf <- utils::read.csv(.cpath, stringsAsFactors = FALSE)
                }
            }
            log_msg(
                "explore: ",
                if (.learn) {
                    "--maybe-learn is set, the declared run lends its thresholds, QC verdicts and confounding verdict"
                } else {
                    "isolated from the declared analysis; pass --maybe-learn to link them"
                }
            )
            .ex <- run_explore(
                reads,
                fpr,
                opt,
                opt$outdir,
                transforms = transforms,
                gates = if (.learn) gates else NULL,
                verdicts = if (.learn) verdicts else NULL,
                pops = if (.learn) pops else NULL,
                group_of = ungroup_anchors(group_of, smap),
                donor_of = donors_of(smap),
                confounding = .conf,
                total_counts = total_counts,
                file_paths = fcs
            )

            # The other direction, and the only thing explore is allowed to add
            # to the declared deliverables. One file, written only under the
            # flag, so a run without it produces byte-identical output to a run
            # with no --explore at all.
            if (.learn && !is.null(.ex$gaps) && nrow(.ex$gaps)) {
                write.csv(
                    .ex$gaps,
                    out_file(opt$outdir, "spec_gaps.csv"),
                    row.names = FALSE
                )
                nlump <- sum(
                    .ex$gaps$issue == "population spans several clusters"
                )
                nmiss <- sum(
                    .ex$gaps$issue == "cluster no declared population covers"
                )
                log_msg(
                    "wrote spec_gaps.csv (",
                    nlump,
                    " population(s) spanning several clusters, ",
                    nmiss,
                    " cluster(s) nothing covers). This is what unsupervised ",
                    "clustering says about the specification, and it exists ",
                    "only because --maybe-learn is set."
                )

                # A draft of the next specification. spec_gaps.csv lists the
                # clusters that nothing covers, and the suggested specification
                # of explore describes them. This writes the declared
                # specification with these clusters added as further
                # populations, in the format of the config, so it can be passed
                # as --config. The names are placeholders, and the entries need
                # to be checked, merged and named first. This run does not use
                # the file.
                .nextcfg <- try(
                    write_suggested_config(
                        cfg,
                        .ex,
                        out_file(opt$outdir, "suggested_config_next_run.yaml")
                    ),
                    silent = TRUE
                )
                if (inherits(.nextcfg, "try-error")) {
                    log_msg(
                        "  WARNING suggested_config_next_run.yaml not ",
                        "written: ",
                        conditionMessage(attr(.nextcfg, "condition"))
                    )
                }
                if (!inherits(.nextcfg, "try-error") && !is.null(.nextcfg)) {
                    log_msg(
                        "wrote suggested_config_next_run.yaml (",
                        .nextcfg$n_declared,
                        " declared population(s) + ",
                        .nextcfg$n_added,
                        " draft population(s) for the clusters nothing ",
                        "covered). Curate it, then pass it as --config; ",
                        "nothing in THIS run used it."
                    )
                }
            }
        })
    }
    invisible(NULL)
}

# The figures once per visit.
#
# Called before the report, so the split figures exist when the report
# sweeps the directory. See R/split-by.R for why this is a second pass over
# the computed artefacts rather than a pipeline run per visit.
draw_figures_by_timepoint <- function(
    opt,
    smap,
    fpr,
    scale_lab,
    unc,
    split_panels,
    freq,
    total_counts,
    mfi,
    fx,
    rt,
    clin,
    pat_of
) {
    if (isTRUE(opt$split_by_timepoint)) {
        ext_ok("split figures by timepoint", {
            log_step("STEP 7e - figures split by timepoint")
            .mp <- length(fpr$panels) > 1L
            for (.pn in names(split_panels)) {
                .bypanel <- function(x) {
                    if (.mp && !is.null(x) && "panel" %in% names(x)) {
                        x[!is.na(x$panel) & x$panel == .pn, , drop = FALSE]
                    } else {
                        x
                    }
                }
                split_figures_by_timepoint(
                    list(
                        smap = smap,
                        freq = .bypanel(freq),
                        mfi = .bypanel(mfi),
                        fx = .bypanel(fx),
                        rt = .bypanel(rt),
                        tc = total_counts,
                        ufreq = if (!is.null(unc)) unc$frequencies else NULL,
                        cells = split_panels[[.pn]]$cells,
                        markers = split_panels[[.pn]]$markers,
                        feature_cols = split_panels[[.pn]]$markers,
                        panel_label = if (.mp) .pn else "",
                        # The clinical variables and the donor map travel with
                        # the rest, so each visit's figures can refit the
                        # associations on that visit's samples instead of
                        # showing a cohort-level fit beside one visit's data.
                        # Both may be NULL; the split checks.
                        clin = clin,
                        patient_of = pat_of,
                        colors = fcs_colors(),
                        scale_label = scale_lab
                    ),
                    opt$outdir
                )
            }
        })
    }
    invisible(NULL)
}

# The R objects of the run (session_state.RData).
save_run_state <- function(
    opt,
    spec,
    blocks,
    reads,
    fpr,
    cofactors,
    gates,
    verdicts,
    recon,
    pops,
    thr_rows,
    patients,
    embeddings,
    gate_counts,
    qc,
    freq,
    unav,
    mfi
) {
    if (!isTRUE(opt$no_session)) {
        log_step("STEP 8 - saving session state")
        state <- list(
            reads = reads,
            gates = gates,
            verdicts = verdicts,
            panels = fpr,
            cofactors = cofactors,
            populations = pops,
            embeddings = embeddings,
            patients = patients,
            tables = list(
                gate_counts = gate_counts,
                staining_qc = qc,
                frequencies = freq,
                mfi = mfi,
                thresholds = do.call(rbind, thr_rows),
                unavailable = unav
            ),
            recon = recon,
            options = opt,
            spec = spec,
            blocks = blocks
        )
        save_session(
            out_file(opt$outdir, "session_state.RData"),
            state,
            keep_exprs = isTRUE(opt$keep_exprs)
        )
    }
    invisible(NULL)
}
