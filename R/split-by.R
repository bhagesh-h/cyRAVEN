# Every figure split by timepoint
#
# With repeated measures, pooled figures mix the visits. Once the tables and the
# embedding are computed, the figures are written again for each timepoint to
# <outdir>/by_timepoint/<level>/, from the same results, with the rows
# restricted to the samples of that visit.
#
# The pipeline is not run once per visit, because separate embeddings cannot be
# compared, and thresholds derived per visit would give "CD4-positive" a
# different meaning at d0 and d7. The embedding, the thresholds and the
# statistics are shared.
#
# Not split are:
# * the timepoint_* figures, which show the visits already;
# * clinical_timepoint and clinical_effects_timepoint, where the timepoint is
#   the variable that is tested;
# * tests between groups. They are not computed per visit, because the groups
#   become too small, and the figures carry no brackets, because a result of the
#   pooled cohort does not apply to one visit.

#' The timepoint levels present in a sample sheet, in collection order
#'
#' @param smap Sample map.
#' @param min_samples Levels with fewer samples than this are dropped: a figure
#'   set for a single acquisition is a set of one-column boxplots and one-sample
#'   UMAPs, which is noise rather than a view.
#' @return Character vector, or `NULL` when there is nothing to split by.
#' @keywords internal
timepoint_levels <- function(smap, min_samples = 2L) {
    if (is.null(smap) || !all(c("sample_id", "timepoint") %in% names(smap))) {
        return(NULL)
    }
    tv <- as.character(smap$timepoint)
    ok <- !is.na(tv) & nzchar(trimws(tv)) & !is.na(smap$sample_id)
    if (!any(ok)) {
        return(NULL)
    }
    tab <- table(tv[ok])
    keep <- names(tab)[tab >= min_samples]
    if (length(keep) < 2L) {
        return(NULL)
    }
    # Collection order, not alphabetical: d10 follows d7 rather than sitting
    # between d0 and d3.
    levels(natural_cluster_factor(keep))
}

#' The sample ids drawn at one timepoint
#' @param smap Sample map.
#' @param level One timepoint level.
#' @return Character vector of sample ids.
#' @keywords internal
samples_at_timepoint <- function(smap, level) {
    tv <- as.character(smap$timepoint)
    as.character(smap$sample_id[!is.na(tv) & tv == level])
}

#' Restrict any sample-keyed table to a set of samples
#'
#' Returns NULL rather than an empty frame when nothing is left, because every
#' figure function in this package treats NULL as "nothing to draw" and an empty
#' frame as "draw an empty figure".
#' @param x A data.frame carrying `sample_id`, or NULL.
#' @param ids Sample ids to keep.
#' @return The subset, or NULL.
#' @keywords internal
subset_by_sample <- function(x, ids) {
    if (is.null(x) || !nrow(x) || !"sample_id" %in% names(x)) {
        return(NULL)
    }
    out <- x[as.character(x$sample_id) %in% ids, , drop = FALSE]
    if (!nrow(out)) {
        return(NULL)
    }
    out
}

#' Write the figure set for one timepoint
#'
#' Every call is guarded individually: a figure that cannot be drawn from one
#' visit's samples, a population with no cells at that visit, a marker absent
#' from those acquisitions, must not take the rest of the set down with it.
#'
#' @param ctx Named list of the shared artefacts: `freq`, `mfi`, `fx`, `rt`,
#'   `cells`, `tc`, `ufreq`, `markers`, `covariates`, `feature_cols`,
#'   `panel_label`, `colors`, `scale_label` (the run's transform label).
#' @param dir Destination directory; created if absent.
#' @param label Timepoint label, added to every figure title.
#' @return Character vector of the files written.
#' @keywords internal
emit_timepoint_figures <- function(ctx, dir, label) {
    if (is.null(getOption("cyraven.output_root"))) {
        dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    }
    written <- character(0)
    plab <- if (nzchar(ctx$panel_label %||% "")) {
        paste0(ctx$panel_label, " - ", label)
    } else {
        label
    }
    cols <- ctx$colors %||% fcs_colors()
    slab <- ctx$scale_label %||% "asinh intensity"

    # One guarded emitter. The figure functions return their path or NULL, but
    # several return a ggplot object instead, so existence on disk is what
    # counts as written rather than the return value.
    emit <- function(name, expr) {
        f <- out_file(dir, name)
        ok <- tryCatch(
            {
                force(expr)
                TRUE
            },
            error = function(e) {
                log_msg(
                    "  WARNING ",
                    label,
                    "/",
                    name,
                    " failed: ",
                    conditionMessage(e),
                    ", every other figure is unaffected"
                )
                FALSE
            }
        )
        if (ok && file.exists(f)) {
            written <<- c(written, f)
        }
        invisible(NULL)
    }

    # ---- per-sample abundance and state --------------------------------------
    if (!is.null(ctx$freq)) {
        emit(
            "population_frequencies.png",
            fig_population_frequencies(
                ctx$freq,
                out_file(dir, "population_frequencies.png"),
                panel_label = plab,
                colors = cols
            )
        )
        if (
            "cells_absolute" %in%
                names(ctx$freq) &&
                any(is.finite(ctx$freq$cells_absolute))
        ) {
            emit(
                "absolute_vs_share.png",
                fig_absolute_vs_share(
                    ctx$freq,
                    out_file(dir, "absolute_vs_share.png"),
                    panel_label = plab
                )
            )
        }
    }
    if (!is.null(ctx$mfi)) {
        emit(
            "population_marker_heatmap.png",
            fig_population_marker_heatmap(
                ctx$mfi,
                out_file(dir, "population_marker_heatmap.png"),
                panel_label = plab,
                colors = cols,
                scale_label = slab
            )
        )
        emit(
            "marker_state.png",
            fig_marker_state(
                ctx$mfi,
                out_file(dir, "marker_state.png"),
                panel_label = plab,
                colors = cols,
                scale_label = slab
            )
        )
    }
    if (!is.null(ctx$fx)) {
        emit(
            "functional_markers.png",
            fig_functional_markers(
                ctx$fx,
                out_file(dir, "functional_markers.png"),
                panel_label = plab,
                colors = cols
            )
        )
    }
    if (!is.null(ctx$rt)) {
        emit(
            "population_ratios.png",
            fig_population_ratios(
                ctx$rt,
                out_file(dir, "population_ratios.png"),
                panel_label = plab,
                colors = cols
            )
        )
    }
    if (!is.null(ctx$tc)) {
        emit(
            "total_counts_qc.png",
            fig_total_counts_qc(
                ctx$tc,
                out_file(dir, "total_counts_qc.png"),
                panel_label = plab
            )
        )
    }
    if (!is.null(ctx$ufreq)) {
        emit(
            "frequency_uncertainty.png",
            fig_frequency_uncertainty(
                ctx$ufreq,
                out_file(dir, "frequency_uncertainty.png"),
                colors = cols
            )
        )
        emit(
            "detection_limits.png",
            fig_detection_limits(
                ctx$ufreq,
                out_file(dir, "detection_limits.png"),
                colors = cols
            )
        )
    }

    # The shared embedding with the cells of one visit. The coordinates are not
    # computed again, so positions can be compared between visits.
    if (!is.null(ctx$cells) && nrow(ctx$cells)) {
        emit(
            "umap_overview.png",
            fig_umap_overview(
                ctx$cells,
                out_file(dir, "umap_overview.png"),
                panel_label = plab,
                covariates = ctx$covariates,
                feature_cols = ctx$feature_cols %||% character(0),
                colors = cols
            )
        )
        emit(
            "umap_density.png",
            fig_density_by_sample(
                ctx$cells,
                out_file(dir, "umap_density.png"),
                panel_label = plab,
                colors = cols
            )
        )
        if (length(ctx$markers)) {
            emit(
                "umap_markers.png",
                fig_marker_grid(
                    ctx$cells,
                    ctx$markers,
                    out_file(dir, "umap_markers.png"),
                    panel_label = plab,
                    colors = cols,
                    scale_label = slab
                )
            )
        }
        if ("population_label" %in% names(ctx$cells)) {
            emit(
                "cohort_composition_heatmap.png",
                fig_cohort_confusion(
                    ctx$cells,
                    out_file(dir, "cohort_composition_heatmap.png"),
                    group_col = "sample_id",
                    panel_label = plab,
                    colors = cols
                )
            )
        }
    }

    # Clinical variables for this visit alone. A severity score at admission and
    # on day 7 are different questions, and pooled visits can average opposite
    # associations. These are computed again for each visit. The number of
    # donors is small, and `underpowered` in the table marks each such row.
    if (!is.null(ctx$clin) && length(ctx$clin) && !is.null(ctx$freq)) {
        # Populations only: the per-visit marker associations were never
        # written, and at one test per population and marker they are not free
        # to compute.
        ca <- tryCatch(
            stats_clinical_association(
                ctx$freq,
                NULL,
                ctx$clin,
                patient_of = ctx$patient_of
            ),
            error = function(e) NULL
        )
        if (!is.null(ca) && !is.null(ca$populations) && nrow(ca$populations)) {
            utils::write.csv(
                ca$populations,
                out_file(dir, "clinical_association.csv"),
                row.names = FALSE
            )
            written <- c(written, "clinical_association.csv")
            emit(
                "clinical_association.png",
                fig_clinical_heatmap(
                    ca$populations,
                    "population",
                    out_file(dir, "clinical_association.png"),
                    title = paste0(
                        "Clinical variables and population abundance, ",
                        label
                    )
                )
            )
            for (cv in names(ctx$clin)) {
                sfx <- gsub("[^A-Za-z0-9]+", "_", cv)
                emit(
                    paste0("clinical_", sfx, ".png"),
                    fig_clinical_detail(
                        ctx$freq,
                        ctx$clin[[cv]],
                        cv,
                        out_file(dir, paste0("clinical_", sfx, ".png"))
                    )
                )
                emit(
                    paste0("clinical_effects_", sfx, ".png"),
                    fig_clinical_forest(
                        ca$populations,
                        "population",
                        cv,
                        out_file(dir, paste0("clinical_effects_", sfx, ".png"))
                    )
                )
            }
        }
    }
    written
}

#' Re-emit the whole figure set once per timepoint
#'
#' @param ctx Shared artefacts; see [emit_timepoint_figures()]. Must also carry
#'   `smap`.
#' @param outdir Run output directory; figures go to `by_timepoint/<level>/`.
#' @return Character vector of files written, invisibly.
#' @keywords internal
split_figures_by_timepoint <- function(ctx, outdir) {
    lv <- timepoint_levels(ctx$smap)
    if (is.null(lv)) {
        log_msg(
            "  --split-by-timepoint: the sample sheet carries no timepoint ",
            "with two or more levels of at least two samples; nothing to split"
        )
        return(invisible(character(0)))
    }
    root <- file.path(outdir, "by_timepoint")
    written <- character(0)
    for (tp in lv) {
        ids <- samples_at_timepoint(ctx$smap, tp)
        sub <- ctx
        for (nm in c("freq", "mfi", "fx", "rt", "tc", "ufreq")) {
            sub[[nm]] <- subset_by_sample(ctx[[nm]], ids)
        }
        # The clinical variables restricted to this visit's samples. A severity
        # score means something different on the day of admission and on day 7,
        # so an association pooled over visits is an average of two questions.
        # Every variable except the timepoint itself, which is constant here by
        # construction and would empty the figure. A categorical variable
        # carries the whole cohort's categories with it, so each category is
        # coloured the same on every visit's figure as on the pooled one. Built
        # from the subset alone, a visit missing one organism shifted every
        # colour after it, and Klebsiella was purple on d0 and red on d7.
        sub$clin <- if (!is.null(ctx$clin)) {
            lapply(ctx$clin, function(v) {
                s_ <- v[names(v) %in% ids]
                attr(s_, "levels_all") <- clin_levels_all(v)
                s_
            })
        } else {
            NULL
        }
        if (!is.null(sub$clin)) {
            keep <- vapply(
                sub$clin,
                function(v) {
                    length(unique(v[!is.na(v)])) > 1L
                },
                logical(1)
            )
            sub$clin <- sub$clin[keep]
            sub$clin[["timepoint"]] <- NULL
        }
        sub$patient_of <- ctx$patient_of
        sub$cells <- if (
            !is.null(ctx$cells) && "sample_id" %in% names(ctx$cells)
        ) {
            ctx$cells[
                as.character(ctx$cells$sample_id) %in% ids,
                ,
                drop = FALSE
            ]
        } else {
            NULL
        }
        w <- emit_timepoint_figures(
            sub,
            file.path(root, split_dir_name(tp)),
            tp
        )
        written <- c(written, w)
        log_msg(
            "  ",
            tp,
            ": ",
            length(ids),
            " sample(s), ",
            length(w),
            " figure(s) -> by_timepoint/",
            split_dir_name(tp)
        )
    }
    log_msg(
        "--split-by-timepoint: ",
        length(written),
        " figure(s) over ",
        length(lv),
        " timepoint(s). Same embedding, same thresholds and the ",
        "same statistics as the pooled figures -- only the rows drawn differ, ",
        "so positions and cuts are comparable between visits."
    )
    invisible(written)
}

#' A filesystem-safe directory name for a split level
#' @param x Character.
#' @return a character vector.
#' @keywords internal
split_dir_name <- function(x) gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
