# Steps that make and draw the UMAP of each panel.
# They are called in the order that pipeline.R gives; see run-state.R.

# The cells of each sample that enter the embedding.
#
# Built-in default is a panel-agnostic lineage-marker list, not this
# study's panel specifically, select_umap_features() already falls back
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
sample_embedding_cells <- function(opt, reads, gates, p, pops, inc) {
    um_opt <- opt[["umap_markers", exact = TRUE]]
    umap_prefer <- if (!is.null(um_opt)) {
        trimws(strsplit(um_opt, ",")[[1]])
    } else {
        c(
            "CD3",
            "CD4",
            "CD8",
            "CD14",
            "CD19",
            "CD56",
            "CD16",
            "HLA-DR",
            "TCR-Vd1",
            "TCR-Vd2",
            "CD25",
            "CD127",
            "CD57"
        )
    }
    feats <- select_umap_features(
        setNames(seq_along(p$markers), p$markers),
        prefer = intersect(umap_prefer, p$markers),
        exclude = na.omit(c(gates[[inc[1]]]$viability_marker)),
        lineage_only = !isTRUE(opt$umap_markers_all)
    )
    navail <- vapply(
        inc,
        function(s) sum(gates[[s]]$masks$cd45_pos),
        integer(1)
    )
    planned <- plan_subsample(
        setNames(navail, inc),
        cap = opt$cells_per_sample,
        equalise = !isTRUE(opt$no_equalise),
        total_cap = opt$max_cells
    )
    if (any(planned < navail[names(planned)])) {
        log_msg(
            "  embedding draws ",
            sum(planned),
            " of ",
            sum(navail),
            " gated cells: at most ",
            max(planned),
            " per sample",
            if (!isTRUE(opt$no_equalise)) {
                " (pass --no-equalise to embed every cell)"
            } else {
                ""
            }
        )
    }
    .rare <- identical(opt$subsample %||% "uniform", "rare")
    rows <- list()
    for (s in inc) {
        # A sample with no gated cells is absent from the plan; skip it rather
        # than fail on looking it up.
        if (is.na(planned[s])) {
            next
        }
        idx <- which(gates[[s]]$masks$cd45_pos)
        tm <- pops[[s]]$tmat
        keep <- intersect(feats, colnames(tm))
        if (.rare) {
            # Inverse-density draw. Changes which cells are embedded and
            # therefore every embedding figure, which is why it is opt-in.
            # sampling_weight carries the reciprocal inclusion probability so
            # anything computed from the embedded cells can be weighted back to
            # the true composition.
            dr <- draw_subsample_rare(
                idx,
                tm[idx, keep, drop = FALSE],
                min(length(idx), planned[[s]]),
                seed = opt$seed %||% 42L
            )
            take <- dr$idx
            wts <- dr$weight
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
        if (!is.null(wts)) {
            d$sampling_weight <- round(wts, 5)
        }
        rows[[s]] <- d
    }
    cells <- data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
    fcols <- intersect(feats, colnames(cells))
    list(cells = cells, fcols = fcols)
}

# Batch correction of the embedded values.
#
# Optional batch correction, applied to the marker matrix after gating and
# scoring and before the embedding. The gates and thresholds are derived per
# sample and are not changed. correct_batch() refuses when batch and group
# are confounded; see batch-correct.R.
correct_panel_batch <- function(
    opt,
    smap,
    gates,
    p,
    anchors,
    pops,
    patients,
    anchor_qc,
    inc,
    cells,
    fcols,
    fmat
) {
    batch_info <- NULL
    if (isTRUE(opt$correct_batch)) {
        bcol <- opt$batch_column
        if (is.null(bcol)) {
            log_msg(
                "  --correct-batch needs --batch-column; skipping correction"
            )
        } else {
            # The group is looked up where the statistics look for it, patient
            # table first. Read from the sample map alone it was missing for
            # every sheet given with --samples, and the confounding check passed
            # unseen.
            .col <- function(nm) {
                if (!is.null(smap) && !is.null(nm) && nm %in% names(smap)) {
                    smap[[nm]][match(cells$sample_id, smap$sample_id)]
                } else {
                    NULL
                }
            }
            bvec <- .col(bcol)
            .gs <- ungroup_anchors(
                sample_groups(patients, smap, opt$group_column),
                smap
            )
            gvec <- if (is.null(.gs)) {
                NULL
            } else {
                unname(.gs[as.character(cells$sample_id)])
            }
            if (is.null(bvec) || all(is.na(bvec))) {
                log_msg(
                    "  batch column '",
                    bcol,
                    "' not found in the sample map; skipping correction"
                )
            } else {
                .bm <- tolower(trimws(opt$batch_method %||% "quantile"))
                if (!.bm %in% c("quantile", "cluster", "cytonorm", "anchor")) {
                    log_msg(
                        "  --batch-method '",
                        .bm,
                        "' not recognised; using 'quantile'. Valid: quantile, ",
                        "cluster, anchor, cytonorm"
                    )
                    .bm <- "quantile"
                }
                bres <- if (identical(.bm, "anchor")) {
                    .ai <- intersect(anchors$sample_id, inc)
                    correct_batch_anchor(
                        fmat,
                        bvec,
                        gvec,
                        anchors = anchors,
                        values = lapply(stats::setNames(nm = .ai), function(s) {
                            pops[[s]]$tmat[
                                gates[[s]]$masks$cd45_pos,
                                fcols,
                                drop = FALSE
                            ]
                        }),
                        batch_of = stats::setNames(
                            as.character(smap[[bcol]]),
                            smap$sample_id
                        )
                    )
                } else {
                    correct_batch(
                        fmat,
                        bvec,
                        gvec,
                        max_cramers_v = opt$batch_max_cramers_v,
                        force = isTRUE(opt$force_batch_correction),
                        method = .bm,
                        cluster_k = opt$batch_cluster_k %||% 10L,
                        seed = opt$seed %||% 42L,
                        goal = if (isTRUE(opt$batch_pooled_goal)) {
                            "pooled"
                        } else {
                            "group"
                        }
                    )
                }
                fmat <- bres$tmat
                for (cc in colnames(fmat)) {
                    data.table::set(cells, j = cc, value = fmat[, cc])
                }
                batch_info <- bres
                # The decision was previously held in memory and never written,
                # so a reader could not tell from the outputs whether a
                # correction had run, which method fitted it, or why it was
                # refused. One row, always written once --correct-batch is set,
                # including on a refusal.
                write.csv(
                    data.frame(
                        method = bres$method,
                        fitted_as = bres$how %||% NA_character_,
                        corrected = bres$corrected,
                        cramers_v = bres$cramers_v,
                        max_cramers_v = bres$max_cramers_v %||% NA_real_,
                        forced = isTRUE(opt$force_batch_correction),
                        n_markers = length(bres$markers),
                        markers = paste(bres$markers, collapse = ";"),
                        reason = bres$reason,
                        stringsAsFactors = FALSE
                    ),
                    out_file(opt$outdir, "batch_correction.csv"),
                    row.names = FALSE
                )
                log_msg("wrote batch_correction.csv")
                if (!is.null(bres$qc)) {
                    anchor_qc[[p$name]] <- cbind(panel = p$name, bres$qc)
                    write.csv(
                        do.call(rbind, unname(anchor_qc)),
                        out_file(opt$outdir, "anchor_qc.csv"),
                        row.names = FALSE
                    )
                    log_msg("wrote anchor_qc.csv")
                }
            }
        }
    }
    list(fmat = fmat, anchor_qc = anchor_qc)
}

# The UMAP coordinates: a new map, or a projection into a saved one.
#
# Project into a saved embedding, or train a new one. Projection keeps the
# coordinates comparable between runs (--umap-model). If it is not possible
# (no model, a missing marker, an incompatible uwot), a new embedding is
# computed.
place_cells <- function(opt, fpr, transforms, p, cells, fcols, fmat) {
    emb <- NULL
    if (!is.null(opt$umap_model) && TRUE) {
        .saved <- load_umap_model(paste0(
            opt$umap_model,
            if (length(fpr$panels) > 1L) {
                paste0(".", p$name)
            } else {
                ""
            }
        ))
        .pc <- if (!is.null(.saved)) {
            project_umap(
                .saved,
                fmat,
                n_threads = if (opt$threads > 0) opt$threads else 1L,
                transform = transforms[[p$name]]
            )
        } else {
            NULL
        }
        if (!is.null(.pc)) {
            log_msg(
                "  projected ",
                nrow(.pc),
                " cells into the saved embedding ",
                "(coordinates are comparable with the run that trained it)"
            )
            emb <- list(
                coords = .pc,
                model = NULL,
                scale_params = .saved$scale_params,
                params = c(
                    .saved$meta,
                    list(projected = TRUE, n_cells = nrow(.pc))
                )
            )
        }
    }
    if (is.null(emb)) {
        emb <- run_umap(
            fmat,
            scale_method = umap_scale_method(opt),
            n_neighbors = opt$n_neighbors,
            min_dist = opt$min_dist,
            n_threads = if (opt$threads > 0) opt$threads else NULL,
            seed = opt$seed,
            ret_model = !is.null(opt$save_umap_model),
            fast = isTRUE(opt$umap_fast)
        )
    }
    if (!is.null(opt$save_umap_model) && !is.null(emb$model) && TRUE) {
        # One model per panel when there is more than one: populations scored
        # under different marker sets do not share an embedding, so a single
        # file would be silently wrong for all but the first.
        .mp <- paste0(
            opt$save_umap_model,
            if (length(fpr$panels) > 1L) paste0(".", p$name) else ""
        )
        tryCatch(
            save_umap_model(
                emb$model,
                .mp,
                emb$scale_params,
                fcols,
                meta = emb$params,
                transform = transforms[[p$name]]
            ),
            error = function(e) {
                log_msg(
                    "  WARNING --save-umap-model: the model was not saved to ",
                    .mp,
                    ": ",
                    conditionMessage(e)
                )
            }
        )
    }
    # names must match the figure layer's aesthetics and the documented
    # cells_umap.csv schema; run_umap() returns them as umap_1/umap_2
    cells$umap_1 <- emb$coords[, 1]
    cells$umap_2 <- emb$coords[, 2]
    list(emb = emb, cells = cells)
}

# Adds the columns of the sheet to the cells.
#
# Attach the patient covariates. The join needs patient_id in both tables.
# If the header of the patient table was not recognised, the message names
# the columns that the table has.
join_subject_columns <- function(opt, smap, patients, cells) {
    if (!is.null(patients) && !"patient_id" %in% names(patients)) {
        stop(
            "the patient table has no usable patient identifier column.\n",
            "  Columns recognised: ",
            paste(names(patients), collapse = ", "),
            "\n",
            "  Add the header spelling to column_map$patient_id in your ",
            "config, ",
            "or rename the column to 'patient_id'."
        )
    }
    if (!is.null(patients) && !is.null(smap) && "patient_id" %in% names(smap)) {
        key <- smap[,
            intersect(
                c("sample_id", "well", "patient_id", "timepoint"),
                names(smap)
            ),
            drop = FALSE
        ]
        key$sample_id <- key$sample_id %||% key$well
        cells <- merge(cells, key, by = "sample_id", all.x = TRUE, sort = FALSE)

        # patient_id is matched without regard to case and spaces, because a
        # sample map is often typed by hand ("PT_004", "pt_004"). The spelling
        # of the patient table is then used.
        pmap <- setNames(patients$patient_id, norm_id(patients$patient_id))
        canon <- unname(pmap[norm_id(cells$patient_id)])
        # Report before overwriting: a mismatch the user should know about.
        raw_ok <- !is.na(cells$patient_id) &
            cells$patient_id %in% patients$patient_id
        fuzzy <- !is.na(canon) & !raw_ok
        unmatched <- unique(cells$patient_id[
            !is.na(cells$patient_id) & is.na(canon)
        ])
        if (any(fuzzy)) {
            log_msg(
                "  patient_id matched ignoring case/whitespace for ",
                length(unique(cells$patient_id[fuzzy])),
                " sample-map value(s); using the patient table's spelling"
            )
        }
        if (length(unmatched)) {
            log_msg(
                "  WARNING: no patient-table row for patient_id: ",
                paste(utils::head(unmatched, 5), collapse = ", "),
                if (length(unmatched) > 5) {
                    sprintf(" (+%d more)", length(unmatched) - 5)
                } else {
                    ""
                },
                ", covariates will be NA for these samples"
            )
        }
        cells$patient_id[!is.na(canon)] <- canon[!is.na(canon)]
        cells <- merge(
            cells,
            patients,
            by = "patient_id",
            all.x = TRUE,
            sort = FALSE
        )
    }

    # The group column, from the sample map, when the patient table did not
    # supply it. Everything downstream that splits cells by study group reads it
    # off this table: umap_density_by_group.png, umap_overview_by_group.png and
    # the per-group FlowJo files. Without this a run whose grouping lives in the
    # sample map, which is the whole design when there is no clinical metadata,
    # produced neither figure and no per-group export, and said only that a
    # 'cohort' column was missing, naming a table the user may never have had.
    umap_col <- opt$group_column %||% "cohort"
    if (
        !umap_col %in% names(cells) &&
            !is.null(smap) &&
            umap_col %in% names(smap) &&
            "sample_id" %in% names(smap)
    ) {
        cells[[umap_col]] <- as.character(smap[[umap_col]])[
            match(cells$sample_id, smap$sample_id)
        ]
    }
    list(cells = cells, umap_col = umap_col)
}

# The UMAP beside the table of populations.
#
# Composition of all embedded cells. The remainder is included, so the
# shares sum to 100, and is drawn in grey below the populations. The colours
# are those of umap_populations.png.
#
# The percentage of each cell type above the threshold of its own sample is
# shown for every marker with a threshold. One further figure per timepoint
# uses the axes and the row order of the pooled map.
draw_composition <- function(
    opt,
    spec,
    reads,
    fpr,
    p,
    pops,
    all_cells,
    umap_col,
    sfx
) {
    tryCatch(
        {
            .ac <- all_cells[[p$name]]
            .lv <- sort(unique(stats::na.omit(as.character(
                .ac$population_label
            ))))
            .cols <- population_colours(.lv)
            .s1 <- intersect(unique(.ac$sample_id), names(pops))
            .mk <- unique(unlist(lapply(.s1, function(s) {
                setdiff(
                    colnames(pops[[s]]$tmat),
                    names(reads[[s]]$scatter_cols %||% list())
                )
            })))
            .mk <- .mk[!is_derived_key(.mk)]
            .pos <- if (length(.mk)) {
                cell_marker_positivity(.ac, pops, .mk)
            } else {
                NULL
            }
            .w <- if ("sampling_weight" %in% names(.ac)) {
                .ac$sampling_weight
            } else {
                NULL
            }
            cell_lab <- as.character(.ac$population_label)
            .comp <- composition_table(
                .ac,
                "population_label",
                phenotype = population_phenotype(spec),
                group_col = if (umap_col %in% names(.ac)) umap_col else NULL,
                colours = .cols,
                marker_pct = composition_marker_pct(cell_lab, .pos, .w)
            )
            if (!is.null(.comp) && nrow(.comp)) {
                write.csv(
                    .comp,
                    out_file(
                        opt$outdir,
                        paste0("population_composition", sfx, ".csv")
                    ),
                    row.names = FALSE
                )
                .plab <- if (length(fpr$panels) > 1L) {
                    paste0(", ", p$name)
                } else {
                    ""
                }
                fig_umap_composition(
                    .ac,
                    .comp,
                    out_file(
                        opt$outdir,
                        paste0("umap_composition", sfx, ".png")
                    ),
                    title = paste0(
                        "Composition of the shared CD45+ UMAP",
                        .plab
                    ),
                    subtitle = paste0(
                        format(nrow(.ac), big.mark = ","),
                        " CD45+ cells, each counted once. All numbers are ",
                        "percent of these cells. Group columns: share of the ",
                        "population from each group. Tiles on the right: ",
                        "cells of the population above the cut of their own ",
                        "sample"
                    )
                )
                if ("timepoint" %in% names(.ac)) {
                    .tps <- sort(unique(stats::na.omit(as.character(
                        .ac$timepoint
                    ))))
                    .tps <- .tps[nzchar(.tps)]
                    if (length(.tps) > 1L) {
                        .xl <- range(.ac$umap_1, na.rm = TRUE)
                        .yl <- range(.ac$umap_2, na.rm = TRUE)
                        .by_tp <- list()
                        for (.tp in .tps) {
                            .i <- which(
                                !is.na(.ac$timepoint) &
                                    as.character(.ac$timepoint) == .tp
                            )
                            if (!length(.i)) {
                                next
                            }
                            .sub <- .ac[.i, , drop = FALSE]
                            .ct <- composition_table(
                                .sub,
                                "population_label",
                                phenotype = population_phenotype(spec),
                                group_col = if (umap_col %in% names(.sub)) {
                                    umap_col
                                } else {
                                    NULL
                                },
                                colours = .cols,
                                levels = .comp$population_label,
                                marker_pct = composition_marker_pct(
                                    cell_lab[.i],
                                    if (!is.null(.pos)) {
                                        .pos[.i, , drop = FALSE]
                                    } else {
                                        NULL
                                    },
                                    if (!is.null(.w)) .w[.i] else NULL
                                )
                            )
                            if (is.null(.ct) || !nrow(.ct)) {
                                next
                            }
                            .by_tp[[.tp]] <- cbind(
                                timepoint = .tp,
                                .ct,
                                stringsAsFactors = FALSE
                            )
                            fig_umap_composition(
                                .sub,
                                .ct,
                                out_file(
                                    opt$outdir,
                                    paste0(
                                        "umap_composition",
                                        sfx,
                                        "_",
                                        gsub("[^A-Za-z0-9]+", "_", .tp),
                                        ".png"
                                    )
                                ),
                                title = paste0(
                                    "Composition of the shared CD45+ UMAP at ",
                                    .tp,
                                    .plab
                                ),
                                subtitle = paste0(
                                    format(nrow(.sub), big.mark = ","),
                                    " cells of this timepoint, at the same ",
                                    "positions and in the same order as in ",
                                    "the figure for all samples"
                                ),
                                xlim = .xl,
                                ylim = .yl
                            )
                        }
                        # Filled, not rbind(): a visit with one study group has
                        # no per-group columns, and the bind must not fail on
                        # it.
                        if (length(.by_tp)) {
                            write.csv(
                                as.data.frame(data.table::rbindlist(
                                    .by_tp,
                                    fill = TRUE
                                )),
                                out_file(
                                    opt$outdir,
                                    paste0(
                                        "population_composition",
                                        sfx,
                                        "_by_timepoint.csv"
                                    )
                                ),
                                row.names = FALSE
                            )
                        }
                    }
                }
            }
        },
        error = function(e) {
            log_msg(
                "  WARNING umap_composition failed: ",
                conditionMessage(e),
                ", every other output is unaffected"
            )
        }
    )
    invisible(NULL)
}

# The UMAP of each visit.
#
# One grid per timepoint beside the pooled one, in a file of its own. A
# facet per day within each marker panel would be too small to read.
draw_umap_by_timepoint <- function(opt, p, scale_lab, embeddings, fcols, sfx) {
    .ec <- embeddings[[p$name]]$cells
    if ("timepoint" %in% names(.ec)) {
        .tps <- sort(unique(stats::na.omit(.ec$timepoint)))
        .tps <- .tps[nzchar(as.character(.tps))]
        if (length(.tps) > 1L) {
            for (.tp in .tps) {
                .sub <- .ec[
                    !is.na(.ec$timepoint) & .ec$timepoint == .tp,
                    ,
                    drop = FALSE
                ]
                if (!nrow(.sub)) {
                    next
                }
                # tryCatch rather than ext_ok(): that helper is defined with the
                # other extension analyses several hundred lines below and is
                # not in scope here. Same contract, a failed figure warns, the
                # run continues.
                tryCatch(
                    fig_marker_grid(
                        .sub,
                        fcols,
                        out_file(
                            opt$outdir,
                            paste0(
                                "umap_markers",
                                sfx,
                                "_",
                                gsub("[^A-Za-z0-9]+", "_", .tp),
                                ".png"
                            )
                        ),
                        panel_label = paste0(p$name, " - ", .tp),
                        scale_label = scale_lab
                    ),
                    error = function(e) {
                        log_msg(
                            "  WARNING umap_markers ",
                            .tp,
                            " failed: ",
                            conditionMessage(e),
                            ", every other output is unaffected"
                        )
                    }
                )
            }
        }
    }
    invisible(NULL)
}

# Subclusters inside each population, per group.
#
# FlowJo-style multigraph overlay. The other UMAP figures show where a
# population is and how big it is; this one shows what it expresses, per cluster
# per subcluster per marker, one curve per group.
#
# Subclusters are fitted on the REFERENCE group only (see
# subcluster_by_reference) so each one is a compartment of normal
# biology that the patient studies are then projected onto, the
# comparison the study exists to make. With no --reference-group there
# is nothing to be normal relative to, so the clusters stay whole and
# the figure is exactly what it was before.
draw_subclusters <- function(opt, p, scale_lab, embeddings, fcols, sfx, gcol) {
    ec <- embeddings[[p$name]]$cells
    # --auto-subcluster-k replaces the fixed k with a per-population choice
    # by mean silhouette on the reference cells. Opt-in, because it CHANGES
    # the subcluster lettering, "4b" under auto-k is not "4b" under fixed k,
    # and every published overlay and shift table is indexed by that
    # lettering. The full score curve is written so the choice is auditable
    # rather than implicit.
    .k_sub <- 3L
    if (
        isTRUE(opt$auto_subcluster_k) && !is.null(opt$reference_group) && TRUE
    ) {
        .ck <- choose_subcluster_k(
            ec,
            markers = fcols,
            group_col = gcol,
            reference = opt$reference_group,
            seed = opt$seed
        )
        if (!is.null(.ck)) {
            .k_sub <- .ck$k
            write.csv(
                .ck$curve,
                out_file(
                    opt$outdir,
                    paste0("subcluster_k_selection", sfx, ".csv")
                ),
                row.names = FALSE
            )
            log_msg(
                "  auto-k by silhouette: ",
                paste(sprintf("%s=%d", names(.ck$k), .ck$k), collapse = ", ")
            )
        } else {
            log_msg(
                "  NOTE --auto-subcluster-k: no population had enough ",
                "reference cells to score; falling back to k = 3"
            )
        }
    }
    sub <- if (!is.null(opt$reference_group)) {
        subcluster_by_reference(
            ec,
            markers = fcols,
            group_col = gcol,
            reference = opt$reference_group,
            k = .k_sub,
            seed = opt$seed
        )
    } else {
        NULL
    }
    if (!is.null(sub)) {
        log_msg(
            "  subclustered on reference '",
            opt$reference_group,
            "': ",
            length(unique(paste(ec$population_label, sub))),
            " cluster-subcluster compartment(s)"
        )
    }
    fig_multigraph_overlay(
        ec,
        out_file(opt$outdir, paste0("umap_multigraph_overlay", sfx, ".png")),
        markers = fcols,
        group_col = gcol,
        panel_label = p$name,
        subcluster = sub,
        reference = opt$reference_group,
        scale_label = scale_lab
    )
    if (!is.null(sub)) {
        sh <- stats_subcluster_shifts(
            ec,
            markers = fcols,
            subcluster = sub,
            group_col = gcol,
            reference = opt$reference_group
        )
        if (!is.null(sh)) {
            write.csv(
                sh,
                out_file(
                    opt$outdir,
                    paste0("subcluster_marker_shifts", sfx, ".csv")
                ),
                row.names = FALSE
            )
            log_msg(
                "wrote subcluster_marker_shifts",
                sfx,
                ".csv (",
                nrow(sh),
                " cluster x subcluster x marker x study comparison(s), ",
                "sorted by |Cliff's delta|)"
            )
        }
    }
    invisible(NULL)
}

# The UMAP of each group.
#
# Same comparison, one panel per group instead of per sample, the combined
# embedding (umap_overview.png) already shows every group overlaid; this is
# the side-by-side view of the same shared axes, so a group-specific shift
# or dropout is visible without hunting through overlaid colours.
draw_umap_by_group <- function(
    opt,
    p,
    scale_lab,
    embeddings,
    fcols,
    sfx,
    gcol
) {
    if (gcol %in% names(embeddings[[p$name]]$cells)) {
        n_grp <- length(unique(stats::na.omit(embeddings[[p$name]]$cells[[
            gcol
        ]])))
        if (n_grp > 1L) {
            fig_density_by_sample(
                embeddings[[p$name]]$cells,
                out_file(
                    opt$outdir,
                    paste0("umap_density_by_group", sfx, ".png")
                ),
                panel_label = p$name,
                facet_by = gcol
            )
            # Combined + one column per group, for every colouring
            # umap_overview.png draws (population, sample, covariates), not a
            # replacement for either figure above, an additional side-by-side
            # view across them.
            fig_umap_overview_by_group(
                embeddings[[p$name]]$cells,
                out_file(
                    opt$outdir,
                    paste0("umap_overview_by_group", sfx, ".png")
                ),
                group_col = gcol,
                panel_label = p$name,
                feature_cols = fcols
            )
            draw_subclusters(opt, p, scale_lab, embeddings, fcols, sfx, gcol)
        }
    }
    invisible(NULL)
}

# The UMAP figures of one panel.
draw_panel_umaps <- function(
    opt,
    spec,
    reads,
    fpr,
    p,
    scale_lab,
    pops,
    embeddings,
    all_cells,
    split_panels,
    fcols,
    umap_col
) {
    sfx <- if (length(fpr$panels) > 1L) paste0("_", p$name) else ""
    # Drop the "Other CD45+" leftover from the FIGURE data only (see --other).
    # all_cells keeps every cell, and cells_umap.csv, the FlowJo export, the
    # unsupervised clustering with its gate agreement, and the external-label
    # gates read all_cells; embeddings[[...]]$cells is the figure copy.
    if (!isTRUE(opt$include_other)) {
        .ec <- embeddings[[p$name]]$cells
        .keep <- !grepl(
            "^Other|unclassified",
            .ec$population_label,
            ignore.case = TRUE
        )
        if (any(.keep) && !all(.keep)) {
            log_msg(
                "  hiding '",
                paste(unique(.ec$population_label[!.keep]), collapse = "', '"),
                "' from the UMAP figures (",
                sum(!.keep),
                " of ",
                nrow(.ec),
                " cells), pass --other to draw it; tables are unaffected"
            )
            embeddings[[p$name]]$cells <- .ec[.keep, , drop = FALSE]
        }
    }
    # Captured for --split-by-timepoint, which re-emits the figure set per visit
    # after this loop has ended. fcols is defined inside the loop and holds only
    # the last panel's markers by then, so the split pass cannot reach back for
    # it; the cell table likewise. Stored per panel so a multi-panel run splits
    # each panel against its own markers rather than the last panel's.
    split_panels[[p$name]] <- list(
        cells = embeddings[[p$name]]$cells,
        markers = fcols
    )
    fig_umap_overview(
        embeddings[[p$name]]$cells,
        out_file(opt$outdir, paste0("umap_overview", sfx, ".png")),
        panel_label = p$name,
        feature_cols = fcols
    )
    fig_umap_populations(
        embeddings[[p$name]]$cells,
        out_file(opt$outdir, paste0("umap_populations", sfx, ".png")),
        panel_label = p$name
    )
    draw_composition(opt, spec, reads, fpr, p, pops, all_cells, umap_col, sfx)
    fig_marker_grid(
        embeddings[[p$name]]$cells,
        fcols,
        out_file(opt$outdir, paste0("umap_markers", sfx, ".png")),
        panel_label = p$name,
        scale_label = scale_lab
    )
    draw_umap_by_timepoint(opt, p, scale_lab, embeddings, fcols, sfx)
    fig_density_by_sample(
        embeddings[[p$name]]$cells,
        out_file(opt$outdir, paste0("umap_density", sfx, ".png")),
        panel_label = p$name
    )

    gcol <- opt$group_column %||% "cohort"
    .has_group <- gcol %in%
        names(embeddings[[p$name]]$cells) &&
        length(unique(stats::na.omit(embeddings[[p$name]]$cells[[gcol]]))) > 1L

    # One UMAP per marker at full size, in a folder of its own, in every run.
    # With two or more groups each marker is also faceted by group.
    # umap_markers.png pools the groups, and umap_overview_by_group.png is not
    # coloured by intensity.
    #
    # --no-marker-group-umaps turns it off.
    #
    # In try(), because ext_ok() is not defined yet and an error in a figure
    # must not stop the run.
    if (!isTRUE(opt$no_marker_group_umaps)) {
        .mg <- try(
            fig_marker_umaps_by_group(
                embeddings[[p$name]]$cells,
                fcols,
                out_dir(
                    opt$outdir,
                    paste0("marker_umaps_by_group", sfx),
                    format = "png"
                ),
                group_col = if (.has_group) gcol else NULL,
                panel_label = p$name,
                scale_label = scale_lab
            ),
            silent = TRUE
        )
        if (inherits(.mg, "try-error")) {
            log_msg(
                "  NOTE marker UMAPs failed, continuing: ",
                conditionMessage(attr(.mg, "condition"))
            )
        }
    }

    draw_umap_by_group(opt, p, scale_lab, embeddings, fcols, sfx, gcol)
    list(embeddings = embeddings, split_panels = split_panels)
}

# Embeds the cells of one panel and draws them.
embed_panel <- function(
    opt,
    spec,
    smap,
    reads,
    fpr,
    gates,
    verdicts,
    transforms,
    p,
    anchors,
    scale_lab,
    pops,
    patients,
    embeddings,
    all_cells,
    split_panels,
    anchor_qc
) {
    inc <- p$samples[vapply(
        p$samples,
        function(s) isTRUE(verdicts[[s]]$include),
        TRUE
    )]
    if (!length(inc)) {
        log_msg(p$name, ": no sample passed staining QC, embedding skipped")
        return(list(
            anchor_qc = anchor_qc,
            embeddings = embeddings,
            all_cells = all_cells,
            split_panels = split_panels
        ))
    }
    log_msg(p$name, ": embedding ", length(inc), " sample(s)")
    part <- sample_embedding_cells(opt, reads, gates, p, pops, inc)
    cells <- part$cells
    fcols <- part$fcols
    # An embedding needs two features; a smaller panel used to stop the whole
    # run here, after every table it had already computed, instead of skipping
    # the one step it cannot do.
    if (length(fcols) < 2L) {
        log_msg(
            p$name,
            ": fewer than 2 embedding features (",
            paste(fcols, collapse = ", "),
            "), embedding skipped"
        )
        return(list(
            anchor_qc = anchor_qc,
            embeddings = embeddings,
            all_cells = all_cells,
            split_panels = split_panels
        ))
    }
    fmat <- as.matrix(cells[, fcols, with = FALSE])

    part <- correct_panel_batch(
        opt,
        smap,
        gates,
        p,
        anchors,
        pops,
        patients,
        anchor_qc,
        inc,
        cells,
        fcols,
        fmat
    )
    fmat <- part$fmat
    anchor_qc <- part$anchor_qc

    part <- place_cells(opt, fpr, transforms, p, cells, fcols, fmat)
    emb <- part$emb
    cells <- part$cells
    part <- join_subject_columns(opt, smap, patients, cells)
    cells <- part$cells
    umap_col <- part$umap_col

    embeddings[[p$name]] <- list(
        cells = as.data.frame(cells),
        features = fcols,
        params = emb$params,
        samples = inc
    )
    all_cells[[p$name]] <- as.data.frame(cells)

    part <- draw_panel_umaps(
        opt,
        spec,
        reads,
        fpr,
        p,
        scale_lab,
        pops,
        embeddings,
        all_cells,
        split_panels,
        fcols,
        umap_col
    )
    embeddings <- part$embeddings
    split_panels <- part$split_panels
    list(
        anchor_qc = anchor_qc,
        embeddings = embeddings,
        all_cells = all_cells,
        split_panels = split_panels
    )
}
