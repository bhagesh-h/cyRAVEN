# Run diagnostics
# * batch or acquisition-date effect
# * threshold drift between groups
# * run manifest
#
# The functions here only report. They do not change the analysis.

# Batch effect: measured here, not corrected
#
# Correction can remove biology. If one cohort was acquired on one set of days,
# removing the batch and removing the group difference are the same operation.
# This function therefore measures the batch effect and the confounding between
# batch and cohort, and reports both. If they can be separated and the mixing is
# poor, a correction is worth considering (correct_batch()). If they are
# confounded, none is safe.
#
# The measure is the Local Inverse Simpson's Index (LISI; Korsunsky et al.
# 2019). For the k nearest neighbours of each cell it is 1 / sum(p_b^2) over the
# batch proportions p_b. It runs from 1 (all neighbours from one batch) to the
# effective number of batches (full mixing).
#
# The value that can be reached depends on the number and size of the batches,
# so it is compared with a null distribution from permuted batch labels.

#' Local Inverse Simpson's Index of a label over a neighbourhood graph
#'
#' @param coords numeric matrix, cells x dimensions (the embedding, or scaled
#'   marker space)
#' @param labels character/factor vector, one per row of `coords`
#' @param k neighbourhood size
#' @return numeric vector of per-cell iLISI
#' @examples
#' set.seed(1)
#' coords <- cbind(rnorm(400), rnorm(400))
#' mixed <- sample(c("day1", "day2"), 400, TRUE)
#' split <- ifelse(coords[, 1] > 0, "day1", "day2")
#' c(
#'     mixed = median(lisi_score(coords, mixed)),
#'     split = median(lisi_score(coords, split))
#' )
#' @export
lisi_score <- function(coords, labels, k = 30L) {
    lisi_from_neighbours(lisi_neighbours(coords, k), labels)
}

#' The k nearest neighbours of every cell, for LISI
#'
#' Exact Euclidean neighbours, a cell excluded from its own list, ties at the
#' boundary broken by index. Computed once and reused for the observed labels
#' and every permutation of them: the neighbours depend only on the
#' coordinates.
#' @param coords numeric matrix, one row per cell.
#' @param k neighbours. Default 30L.
#' @return integer matrix, n x k, or NULL when n < 3.
#' @keywords internal
lisi_neighbours <- function(coords, k = 30L) {
    n <- nrow(coords)
    if (n < 3L) {
        return(NULL)
    }
    k <- max(2L, min(as.integer(k), n - 1L))
    nbm <- matrix(NA_integer_, n, k)
    # Blocked distance computation: the full n x n matrix is what makes a naive
    # implementation unusable, so distances are taken a block of rows at a time
    # and discarded immediately. Peak memory is block x n, not n x n.
    block <- max(1L, min(512L, n))
    sq <- rowSums(coords^2)
    for (start in seq(1L, n, by = block)) {
        idx <- start:min(n, start + block - 1L)
        d2 <- outer(sq[idx], sq, "+") -
            2 * (coords[idx, , drop = FALSE] %*% t(coords))
        for (r in seq_along(idx)) {
            dr <- d2[r, ]
            dr[idx[r]] <- Inf # a cell is not its own neighbour
            # PARTIAL selection, not a full order(): only the identity of the k
            # nearest neighbours enters the Simpson index. which() yields
            # candidates in index order and order() is stable, so ties at the
            # boundary break by index, identical to order(dr)[seq_len(k)].
            kth <- sort.int(dr, partial = k)[k]
            nb <- which(dr <= kth)
            if (length(nb) > k) {
                nb <- nb[order(dr[nb])[seq_len(k)]]
            }
            nbm[idx[r], ] <- nb
        }
    }
    nbm
}

#' LISI from precomputed neighbours
#' @param nbm neighbour matrix from [lisi_neighbours()].
#' @param labels one label per cell.
#' @return numeric vector, the inverse Simpson index per cell.
#' @keywords internal
lisi_from_neighbours <- function(nbm, labels) {
    n <- length(labels)
    if (is.null(nbm)) {
        return(rep(NA_real_, n))
    }
    lab <- factor(labels)
    L <- nlevels(lab)
    if (L < 2L) {
        return(rep(1, n))
    }
    code <- as.integer(lab)
    k <- ncol(nbm)
    cm <- matrix(code[nbm], nrow(nbm), k)
    vapply(
        seq_len(n),
        function(i) {
            p <- tabulate(cm[i, ], nbins = L) / k
            1 / sum(p^2)
        },
        numeric(1)
    )
}

#' Batch-mixing diagnostic with a permutation null and a confounding check
#'
#' @param cells embedding cell table with umap_1/umap_2
#' @param batch_col column naming the batch (acquisition date, run, operator)
#' @param group_col one or more columns to test batch against; one row of the
#'   confounding table per column. On a repeated-measures design pass the study
#'   group and the timepoint.
#' @param k neighbourhood size
#' @param max_cells subsample ceiling; LISI is a local statistic and converges
#'   quickly, so a few thousand cells is ample and keeps this from dominating
#'   the runtime of the whole pipeline
#' @param n_perm permutations for the null
#' @param seed Random seed. The RNG stream is restored afterwards, so this
#'   cannot perturb later sampling. Default `42L`.
#' @return list(summary = data.frame, per_cell = numeric, confounding =
#'   data.frame)
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' r <- batch_mixing_report(
#'     x$cells,
#'     batch_col = "day",
#'     max_cells = 1000,
#'     n_perm = 5
#' )
#' r$summary
#' r$confounding
#' @export
batch_mixing_report <- function(
    cells,
    batch_col,
    group_col = "cohort",
    k = 30L,
    max_cells = 4000L,
    n_perm = 20L,
    seed = 42L
) {
    if (is.null(cells) || !nrow(cells)) {
        return(NULL)
    }
    if (!batch_col %in% names(cells)) {
        return(NULL)
    }
    if (!all(c("umap_1", "umap_2") %in% names(cells))) {
        return(NULL)
    }
    b <- as.character(cells[[batch_col]])
    ok <- !is.na(b) &
        nzchar(trimws(b)) &
        is.finite(cells$umap_1) &
        is.finite(cells$umap_2)
    if (sum(ok) < 100L) {
        return(NULL)
    }
    if (length(unique(b[ok])) < 2L) {
        log_msg(
            "  batch diagnostic: only one level of '",
            batch_col,
            "', skipped"
        )
        return(NULL)
    }

    # RNG hygiene, for the same reason subcluster_by_reference() and
    # fig_gating_qc() do it: this runs mid-pipeline and must not shift which
    # cells later steps draw.
    local_draws(seed)

    idx <- which(ok)
    if (length(idx) > max_cells) {
        idx <- sort(sample(idx, max_cells))
    }
    co <- as.matrix(cells[idx, c("umap_1", "umap_2"), drop = FALSE])
    bl <- b[idx]

    # neighbours once: only the labels change under the permutation null
    nbm <- lisi_neighbours(co, k = k)
    obs <- lisi_from_neighbours(nbm, bl)
    # Null: the same cells and the same neighbourhood graph, with batch labels
    # shuffled. Anything the geometry alone can produce shows up here.
    perm <- vapply(
        seq_len(max(1L, n_perm)),
        function(i) {
            stats::median(lisi_from_neighbours(nbm, sample(bl)), na.rm = TRUE)
        },
        numeric(1)
    )

    med <- stats::median(obs, na.rm = TRUE)
    null_med <- stats::median(perm)
    # One-sided empirical p: how often does a batch-free arrangement mix as
    # POORLY as what was observed? Small p means the observed mixing is worse
    # than chance, i.e. a real batch effect. (+1 in numerator and denominator is
    # the standard correction that keeps an empirical p from ever being
    # exactly 0.)
    p_emp <- (sum(perm <= med) + 1) / (length(perm) + 1)
    n_batch <- length(unique(bl))

    # Confounding between batch and each design variable. One row per variable,
    # not only the study group: in a longitudinal design the timepoint is the
    # main comparison, and small batches that each fall on one visit confound
    # it.
    conf <- NULL
    .conf_one <- function(gc) {
        if (!gc %in% names(cells)) {
            return(NULL)
        }
        g <- as.character(cells[[gc]])[idx]
        keep <- !is.na(g) & nzchar(trimws(g))
        if (sum(keep) <= 10L || length(unique(g[keep])) < 2L) {
            return(NULL)
        }
        tb <- table(bl[keep], g[keep])
        # Cramer's V: association between two categorical variables, scaled to
        # [0,1] and independent of the table size. 1 means that each batch
        # holds one group. This is the same cramers_v() that correct_batch()
        # uses, without continuity correction. The verdicts follow Cohen's scale
        # for the size of the table, medium w = 0.3 and large w = 0.5 over
        # sqrt(min(levels)
        # - 1). "substantial" is the limit at which --correct-batch refuses.
        v <- cramers_v(bl[keep], g[keep])
        k1 <- sqrt(max(1L, min(dim(tb)) - 1L))
        data.frame(
            batch_column = batch_col,
            group_column = gc,
            n_batches = nrow(tb),
            n_groups = ncol(tb),
            cramers_v = round(v, 3),
            verdict = if (!is.finite(v)) {
                "not estimable"
            } else if (v >= 0.8) {
                "SEVERE - batch and group are near-identical; no batch correction learned from the study samples is safe"
            } else if (v > 0.5 / k1) {
                "substantial - batch and group overlap; correction would remove real signal and is refused"
            } else if (v >= 0.3 / k1) {
                "moderate - interpret batch-adjacent findings with care"
            } else {
                "low - batch and group are largely separable"
            },
            stringsAsFactors = FALSE
        )
    }
    rows <- Filter(Negate(is.null), lapply(unique(group_col), .conf_one))
    if (length(rows)) {
        conf <- do.call(rbind, rows)
        # Worst first: the caption and the log quote the head of this, and the
        # variable most entangled with batch is the one a reader must know
        # about.
        conf <- conf[order(-conf$cramers_v), , drop = FALSE]
        rownames(conf) <- NULL
    }

    summary <- data.frame(
        batch_column = batch_col,
        n_cells_scored = length(idx),
        k = k,
        n_batches = n_batch,
        ilisi_observed_median = round(med, 3),
        ilisi_null_median = round(null_med, 3),
        ilisi_max_possible = n_batch,
        mixing_fraction = round((med - 1) / max(1e-9, null_med - 1), 3),
        n_permutations = length(perm),
        p_empirical = round(p_emp, 4),
        verdict = if (p_emp > 0.05) {
            "no detectable batch structure in the embedding"
        } else if (med / null_med > 0.9) {
            "statistically detectable but small batch structure"
        } else {
            "SUBSTANTIAL batch structure - cells sit next to same-batch cells"
        },
        stringsAsFactors = FALSE
    )
    list(
        summary = summary,
        per_cell = obs,
        cell_index = idx,
        confounding = conf
    )
}

#' Batch diagnostic figure: the embedding coloured by batch, plus the LISI
#' distribution against its permutation null
#'
#' The scatter shows where batches separate. The LISI distribution shows whether
#' the separation is larger than expected by chance.
#' @param cells Embedded cell table: one row per cell, carrying
#'   `umap_1`/`umap_2`, `sample_id`, `population_label` and one column per
#'   marker.
#' @param report The report.
#' @param outfile Path to write the figure to.
#' @param batch_col Column naming the acquisition batch.
#' @param facet_col Column of `cells` splitting the embedding panel into one
#'   UMAP per level, the timepoint, typically. NULL, or a column with fewer
#'   than two levels, draws the single pooled embedding. Default `NULL`.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `200`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' r <- batch_mixing_report(
#'     x$cells,
#'     batch_col = "day",
#'     max_cells = 1000,
#'     n_perm = 5
#' )
#' out <- tempfile(fileext = ".png")
#' fig_batch_diagnostic(x$cells, r, out, batch_col = "day", dpi = 100)
#' file.exists(out)
#' @export
fig_batch_diagnostic <- function(
    cells,
    report,
    outfile,
    batch_col,
    facet_col = NULL,
    panel_label = "",
    dpi = 200,
    colors = fcs_colors()
) {
    if (is.null(report)) {
        return(invisible(NULL))
    }
    d <- cells[report$cell_index, , drop = FALSE]
    d$.batch <- as.character(cells[[batch_col]])[report$cell_index]
    d$.lisi <- report$per_cell

    # One panel per timepoint. In a pooled panel, a batch that lies apart cannot
    # be told from a batch that was acquired at one visit. Split by visit, a
    # batch effect shows as the same separation in every facet. The iLISI beside
    # it is computed on the pooled embedding, because single facets hold too few
    # cells per level.
    .fv <- NULL
    if (!is.null(facet_col) && facet_col %in% names(cells)) {
        .fv <- as.character(cells[[facet_col]])[report$cell_index]
        if (all(is.na(.fv)) || length(unique(.fv[!is.na(.fv)])) < 2L) {
            .fv <- NULL
        }
    }
    n_facet <- 1L
    if (!is.null(.fv)) {
        d$.facet <- natural_cluster_factor(.fv)
        d <- d[!is.na(d$.facet), , drop = FALSE]
        n_facet <- length(levels(d$.facet))
    }

    lv <- sort(unique(d$.batch))
    cols <- population_colours(lv, colors = colors)
    aes_pt <- auto_point_aes(nrow(d))

    p1 <- ggplot(d, aes(umap_1, umap_2, colour = .batch)) +
        geom_point(size = aes_pt$size, alpha = aes_pt$alpha, stroke = 0) +
        scale_colour_manual(values = cols, name = batch_col) +
        guides(
            colour = guide_legend(override.aes = list(size = 2.4, alpha = 1))
        ) +
        labs(
            x = "UMAP 1",
            y = "UMAP 2",
            title = paste0(
                "UMAP by ",
                batch_col,
                if (!is.null(.fv)) {
                    paste0(", one panel per ", facet_col)
                } else {
                    ""
                }
            )
        ) +
        theme_cyto(colors = colors) +
        theme(
            legend.position = "right",
            legend.key.size = unit(9, "pt"),
            legend.text = element_text(size = 7)
        )
    if (!is.null(.fv)) {
        p1 <- p1 +
            ggplot2::facet_wrap(~.facet, nrow = 1) +
            theme_panel_borders()
    }

    s <- report$summary
    p2 <- ggplot(data.frame(lisi = d$.lisi), aes(lisi)) +
        geom_histogram(
            bins = 40,
            fill = colors$heatmap_low,
            colour = NA,
            alpha = 0.85
        ) +
        geom_vline(
            xintercept = s$ilisi_observed_median,
            linewidth = 0.7,
            colour = colors$bracket
        ) +
        geom_vline(
            xintercept = s$ilisi_null_median,
            linewidth = 0.7,
            linetype = "22",
            colour = colors$gate_highlight
        ) +
        labs(
            x = paste0("iLISI (k = ", s$k, ")"),
            y = "cells",
            title = "Mixing of the batches",
            # One fact per line. On a faceted figure the embedding takes most of
            # the width, and this panel is narrow enough that a two-fact line
            # was clipped mid-number at the canvas edge.
            subtitle = paste0(
                "solid: observed median ",
                s$ilisi_observed_median,
                "\ndashed: random labels ",
                s$ilisi_null_median,
                "\n1 = no mixing, ",
                s$n_batches,
                " = full mixing"
            )
        ) +
        theme_cyto(colors = colors)

    cap <- paste0(
        "Are the batches mixed less than expected by chance? p = ",
        s$p_empirical,
        " (",
        s$n_permutations,
        " permutations). Result: ",
        s$verdict,
        "."
    )
    if (!is.null(report$confounding)) {
        # Print every row: the table has one row per design variable.
        cap <- paste0(
            cap,
            "\n",
            paste(
                sprintf(
                    "Batch vs %s: Cramer's V = %s, %s.",
                    report$confounding$group_column,
                    report$confounding$cramers_v,
                    report$confounding$verdict
                ),
                collapse = "\n"
            )
        )
    }
    cap <- paste0(
        cap,
        "\nMeasured on the UMAP as drawn. batch_correction.csv says whether a ",
        "correction was applied."
    )

    # The embedding takes the extra width the facets need; the histogram beside
    # it is one panel however many facets there are and must not be stretched to
    # match, or the whole figure becomes mostly empty axis.
    fig <- patchwork::wrap_plots(
        list(p1, p2),
        ncol = 2,
        widths = c(1.35 * n_facet, 1 + 0.3 * (n_facet - 1))
    ) +
        patchwork::plot_annotation(
            title = paste0(
                "Batch effect",
                if (nzchar(panel_label)) paste0(", ", panel_label) else ""
            ),
            caption = cap,
            theme = ggplot2::theme(
                plot.title = element_text(size = 11, face = "bold"),
                plot.caption = element_text(
                    size = 7,
                    hjust = 0,
                    colour = colors$caption_text
                )
            )
        )
    safe_ggsave(
        outfile,
        plot = fig,
        width = 11.5 + 3.4 * (n_facet - 1L),
        height = 4.6,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg(
        "[fig] wrote ",
        outfile,
        " (iLISI ",
        s$ilisi_observed_median,
        " vs null ",
        s$ilisi_null_median,
        ", p = ",
        s$p_empirical,
        ")"
    )
    invisible(fig)
}


# Threshold drift between groups
#
# A threshold is derived in each sample from its own density valley. This
# follows variation of the staining, but "CD4-positive" is then not the same
# value in every sample. If the CD4 threshold is systematically higher in one
# cohort, that cohort shows fewer CD4 T cells for this reason alone, and the
# abundance test reports a difference.
#
# The check compares the thresholds of each marker (thresholds_used.csv) between
# the cohorts. If a marker differs, it is flagged and every population that uses
# it is named.

#' Test whether thresholds differ between groups
#'
#' @param thr thresholds_used table (sample_id, marker, threshold, source)
#' @param group_of named vector sample_id -> cohort
#' @param spec population spec, used to name which populations each flagged
#'   marker feeds into
#' @param min_n Minimum samples per group before a test is attempted. Default
#'   `3L`.
#' @return a data.frame with one row per marker: the group medians of the cut,
#'   the gap between them relative to the spread within a group, the
#'   Kruskal-Wallis p-value, its BH-adjusted value and `drift_flag`. `NULL` when
#'   no marker could be tested.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' stats_threshold_drift(x$thresholds, x$group_of, spec = x$spec)
#' @export
stats_threshold_drift <- function(thr, group_of, spec = NULL, min_n = 3L) {
    if (is.null(thr) || !nrow(thr)) {
        return(NULL)
    }
    need <- c("sample_id", "marker", "threshold")
    if (!all(need %in% names(thr))) {
        return(NULL)
    }
    d <- thr[is.finite(thr$threshold), , drop = FALSE]
    d <- qc_pass_rows(d)
    d$group <- unname(group_of[d$sample_id])
    d <- d[!is.na(d$group), , drop = FALSE]
    if (!nrow(d)) {
        return(NULL)
    }
    groups <- sort(unique(d$group))
    if (length(groups) < 2L) {
        return(NULL)
    }

    # Which populations would be affected if this marker's cut moves.
    uses <- list()
    if (!is.null(spec) && length(spec)) {
        for (pn in names(spec)) {
            r <- spec[[pn]]
            if (!is.list(r)) {
                next
            }
            mk <- setdiff(names(r), "any_of")
            if (!is.null(r$any_of) && is.list(r$any_of)) {
                mk <- c(mk, any_of_markers(r$any_of))
            }
            for (m in unique(mk)) {
                uses[[m]] <- c(uses[[m]], pn)
            }
        }
    }

    rows <- list()
    for (mk in sort(unique(d$marker))) {
        dm <- d[d$marker == mk, , drop = FALSE]
        n_by <- table(dm$group)
        # A group under min_n samples (a small batch) is left out of this
        # marker's test and named, rather than the marker going untested.
        small <- names(n_by)[n_by < min_n]
        if (length(small)) {
            dm <- dm[!dm$group %in% small, , drop = FALSE]
            n_by <- table(dm$group)
        }
        if (length(n_by) < 2L) {
            next
        }
        kw <- try(kruskal_p(dm$threshold, dm$group), silent = TRUE)
        if (inherits(kw, "try-error")) {
            next
        }
        med <- vapply(split(dm$threshold, dm$group), stats::median, numeric(1))
        # Spread expressed against the within-cohort variability, because a
        # threshold gap only matters relative to how much the cut wanders
        # anyway. A gap of 0.3 asinh units is nothing if samples within a cohort
        # already vary by 0.5, and is decisive if they vary by 0.02.
        within_sd <- stats::median(
            vapply(
                split(dm$threshold, dm$group),
                function(v) stats::sd(v),
                numeric(1)
            ),
            na.rm = TRUE
        )
        gap <- max(med) - min(med)
        rows[[length(rows) + 1L]] <- data.frame(
            marker = mk,
            n_samples = nrow(dm),
            n_groups = length(n_by),
            median_gap_between_groups = round(gap, 4),
            typical_within_group_sd = round(within_sd, 4),
            gap_over_sd = round(gap / max(within_sd, 1e-9), 2),
            medians_by_group = paste(
                sprintf("%s=%.3f", names(med), med),
                collapse = "; "
            ),
            groups_left_out = paste(small, collapse = ", "),
            dominant_source = names(sort(
                table(dm$source %||% "unknown"),
                decreasing = TRUE
            ))[1] %||%
                NA_character_,
            test = "Kruskal-Wallis",
            p_value = kw$p.value,
            populations_using_this_marker = paste(
                sort(unique(uses[[mk]] %||% character(0))),
                collapse = "; "
            ),
            stringsAsFactors = FALSE
        )
    }
    if (!length(rows)) {
        return(NULL)
    }
    out <- do.call(rbind, rows)
    out$p_adj_BH <- stats::p.adjust(out$p_value, method = "BH")
    out$drift_flag <- ifelse(
        !is.na(out$p_adj_BH) & out$p_adj_BH < 0.05 & out$gap_over_sd >= 1,
        "FLAGGED - threshold differs by cohort; abundance differences for the listed populations are partly definitional",
        ifelse(
            !is.na(out$p_value) & out$p_value < 0.05,
            "watch - nominal difference only",
            ""
        )
    )
    out[order(out$p_value), , drop = FALSE]
}

#' Threshold-drift figure: per-sample cut for every marker, coloured by cohort
#' @param thr The thr.
#' @param outfile Path to write the figure to.
#' @param group_of Named character vector mapping sample_id to group label.
#' @param stats Statistics table from the matching stats_ function, used to
#'   annotate the figure.
#' @param reference The group every other group is compared against.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `200`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @param y_label Axis label naming the scale the cuts are on, e.g. the run's
#'   `transform$label`. Default `"derived threshold (asinh intensity)"`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' s <- stats_threshold_drift(x$thresholds, x$group_of, spec = x$spec)
#' out <- tempfile(fileext = ".png")
#' fig_threshold_drift(x$thresholds, out, x$group_of, stats = s, dpi = 100)
#' file.exists(out)
#' @export
fig_threshold_drift <- function(
    thr,
    outfile,
    group_of,
    stats = NULL,
    reference = NULL,
    panel_label = "",
    dpi = 200,
    colors = fcs_colors(),
    y_label = "derived threshold (asinh intensity)"
) {
    if (is.null(thr) || !nrow(thr)) {
        return(invisible(NULL))
    }
    d <- thr[is.finite(thr$threshold), , drop = FALSE]
    d <- qc_pass_rows(d)
    d$group <- unname(group_of[d$sample_id])
    d <- d[!is.na(d$group), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    glev <- sort(unique(d$group))
    if (!is.null(reference) && reference %in% glev) {
        glev <- c(reference, setdiff(glev, reference))
    }
    d$group <- factor(d$group, levels = glev)
    # semantic_colours() returns NULL without a reference group, and
    # scale_fill_manual(values = NULL) then stops with an unclear error.
    # population_colours() uses the same fixed colours and falls back to
    # pop_palette().
    fills <- semantic_colours(glev, reference = reference, colors = colors)
    if (is.null(fills)) {
        fills <- population_colours(
            glev,
            reference = reference,
            colors = colors
        )
    }

    # Flagged markers first and marked in the facet label, so the eye lands on
    # the ones that matter instead of scanning an alphabetical grid.
    flagged <- character(0)
    if (!is.null(stats)) {
        flagged <- stats$marker[grepl("^FLAGGED", stats$drift_flag %||% "")]
    }
    d$facet <- ifelse(
        d$marker %in% flagged,
        paste0(d$marker, "  [DRIFT]"),
        d$marker
    )
    ord <- unique(c(
        sort(unique(d$facet[d$marker %in% flagged])),
        sort(unique(d$facet[!d$marker %in% flagged]))
    ))
    d$facet <- factor(d$facet, levels = ord)

    fig <- ggplot(d, aes(group, threshold, fill = group)) +
        geom_boxplot(
            outlier.shape = NA,
            width = 0.55,
            linewidth = 0.3,
            colour = colors$bar_outline,
            alpha = 0.55
        ) +
        geom_point(
            position = position_jitter(width = 0.14, height = 0),
            size = 1.1,
            colour = colors$bracket
        ) +
        scale_fill_manual(values = fills, name = NULL) +
        facet_wrap(~facet, scales = "free_y") +
        labs(
            x = NULL,
            y = y_label,
            title = paste0(
                "Cuts per study group",
                if (nzchar(panel_label)) paste0(", ", panel_label) else ""
            ),
            subtitle = paste0(
                "One point per sample. Each sample has its own cut, so some ",
                "variation is expected."
            ),
            caption = paste0(
                "[DRIFT]: the cuts differ between the groups (Kruskal-Wallis, ",
                "BH-adjusted p < 0.05, ",
                "difference larger than the SD within groups).\nFor these ",
                "markers, part of a ",
                "difference in abundance can come from the cut. ",
                "threshold_drift_stats.csv lists the ",
                "populations concerned."
            )
        ) +
        theme_cyto(colors = colors) +
        # Top-left, not right: this is a facet grid whose height grows with the
        # marker count, and a right-hand key is centred vertically in its own
        # strip, so it drifts to the middle of a tall image and away from where
        # reading starts. The UMAP figures keep theirs on the right, there the
        # key sits beside the single panel it describes.
        theme(
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            legend.position = "right",
            legend.justification = "top",
            legend.direction = "vertical",
            legend.key.size = unit(9, "pt"),
            legend.margin = margin(b = 2),
            legend.text = element_text(size = 7),
            strip.text = element_text(size = 7.5, face = "bold"),
            plot.caption = element_text(
                size = 7,
                hjust = 0,
                colour = colors$caption_text
            )
        )

    nf <- length(levels(d$facet))
    nc <- max(1L, ceiling(sqrt(nf * 1.4)))
    nr <- ceiling(nf / nc)
    safe_ggsave(
        outfile,
        plot = fig,
        width = 1.55 * nc + 1.6,
        height = 1.5 * nr + 1.8,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg(
        "[fig] wrote ",
        outfile,
        " (",
        nf,
        " markers, ",
        length(flagged),
        " flagged for drift)"
    )
    invisible(fig)
}


# Run manifest
#
# Records the R version, the package versions, the command line and the input
# files of the run.
#
# It is written before the expensive steps and completed at the end, so that a
# run that stops early also leaves a record. Its status is then "running".

#' Write the run manifest
#'
#' @param path output file
#' @param opt parsed options
#' @param files input FCS paths (may be NULL on the first, pre-resolution write)
#' @param extra named list of run-derived values to record (cofactors, seeds,
#'   embedding parameters, sample counts)
#' @param status "running" | "completed" | "failed"
#' @param started Run start time.
#' @return invisibly, `path`.
#' @examples
#' file <- tempfile(fileext = ".txt")
#' write_run_manifest(
#'     file,
#'     opt = list(transform = "arcsinh"),
#'     status = "completed"
#' )
#' head(readLines(file), 8)
#' @export
write_run_manifest <- function(
    path,
    opt = NULL,
    files = NULL,
    extra = NULL,
    status = c("running", "completed", "failed"),
    started = NULL
) {
    status <- match.arg(status)
    ln <- c(
        "# cyRAVEN run manifest",
        "# Everything needed to say what produced this results folder.",
        paste0("status: ", status),
        paste0(
            "started_utc: ",
            format(started %||% Sys.time(), tz = "UTC", usetz = TRUE)
        ),
        paste0("written_utc: ", format(Sys.time(), tz = "UTC", usetz = TRUE)),
        "",
        "## environment",
        paste0("r_version: ", R.version.string),
        paste0("platform: ", R.version$platform),
        paste0(
            "hostname: ",
            tryCatch(Sys.info()[["nodename"]], error = function(e) "unknown")
        ),
        ""
    )

    # Versions of the packages that are loaded, asked from their namespaces. The
    # list of dependencies is read from the DESCRIPTION of the package.
    deps <- tryCatch(
        {
            d <- utils::packageDescription("cyRAVEN")
            fields <- unlist(
                d[c("Depends", "Imports", "Suggests")],
                use.names = FALSE
            )
            p <- unlist(strsplit(
                paste(stats::na.omit(fields), collapse = ","),
                ","
            ))
            p <- trimws(sub("\\(.*\\)", "", p))
            setdiff(p[nzchar(p)], "R")
        },
        error = function(e) character(0)
    )
    pk <- unique(c(deps, "cyRAVEN"))
    ln <- c(ln, "## package versions (installed; '-' = not installed)")
    for (p in sort(pk)) {
        v <- tryCatch(
            as.character(utils::packageVersion(p)),
            error = function(e) "-"
        )
        ln <- c(ln, paste0("  ", p, ": ", v))
    }
    ln <- c(ln, "")

    # Pipeline provenance: the git commit if this is a checkout, so a results
    # folder can be traced to the exact code that made it.
    sha <- tryCatch(
        {
            d <- script_dir()
            o <- suppressWarnings(system2(
                "git",
                c("-C", shQuote(d), "rev-parse", "--short", "HEAD"),
                stdout = TRUE,
                stderr = FALSE
            ))
            if (length(o) && nzchar(o[1])) o[1] else NA_character_
        },
        error = function(e) NA_character_
    )
    dirty <- tryCatch(
        {
            d <- script_dir()
            o <- suppressWarnings(system2(
                "git",
                c("-C", shQuote(d), "status", "--porcelain"),
                stdout = TRUE,
                stderr = FALSE
            ))
            length(o) > 0
        },
        error = function(e) NA
    )
    ln <- c(
        ln,
        "## pipeline",
        paste0(
            "script_dir: ",
            tryCatch(script_dir(), error = function(e) "unknown")
        ),
        paste0("git_commit: ", sha %||% "not a git checkout"),
        paste0(
            "git_uncommitted_changes: ",
            if (isTRUE(dirty)) {
                "YES - results may not be reproducible from this commit"
            } else {
                "no"
            }
        ),
        ""
    )

    ln <- c(
        ln,
        "## invocation",
        paste0(
            "command: ",
            paste(commandArgs(trailingOnly = FALSE), collapse = " ")
        ),
        ""
    )
    if (!is.null(opt)) {
        ln <- c(ln, "## options")
        for (nm in sort(names(opt))) {
            v <- opt[[nm]]
            if (is.null(v) || (is.list(v) && !length(v))) {
                next
            }
            vs <- tryCatch(
                paste(
                    utils::head(as.character(unlist(v)), 20),
                    collapse = ", "
                ),
                error = function(e) "<unprintable>"
            )
            ln <- c(ln, paste0("  ", nm, ": ", vs))
        }
        ln <- c(ln, "")
    }
    if (!is.null(files) && length(files)) {
        ln <- c(ln, paste0("## input files (", length(files), ")"))
        for (f in files) {
            sz <- tryCatch(file.size(f), error = function(e) NA)
            mt <- tryCatch(
                format(file.mtime(f), tz = "UTC"),
                error = function(e) NA
            )
            ln <- c(
                ln,
                paste0("  ", basename(f), "  bytes=", sz, "  mtime_utc=", mt)
            )
        }
        ln <- c(ln, "")
    }
    if (!is.null(extra) && length(extra)) {
        ln <- c(ln, "## run-derived values")
        for (nm in names(extra)) {
            v <- extra[[nm]]
            vs <- tryCatch(
                paste(as.character(unlist(v)), collapse = ", "),
                error = function(e) "<unprintable>"
            )
            ln <- c(ln, paste0("  ", nm, ": ", vs))
        }
        ln <- c(ln, "")
    }
    ln <- c(
        ln,
        "## sessionInfo()",
        paste0(
            "  ",
            tryCatch(
                utils::capture.output(utils::sessionInfo()),
                error = function(e) "unavailable"
            )
        )
    )
    writeLines(ln, path)
    invisible(path)
}

#' Where whole samples lie relative to one another
#'
#' A principal component analysis of the samples (classical MDS on Euclidean
#' distances is the same): once on each sample's centred log-ratio composition
#' of the exclusive labels, once on its marker medians per population, as in the
#' CyTOF workflow of Nowicka et al. (2017). It shows outlier samples and batches
#' that separate the cohort. It is descriptive and contains no test.
#'
#' Features missing in any sample, such as the median of a population that is
#' too small there, are left out.
#'
#' @param clr_tab table from [clr_frequencies()], or NULL.
#' @param mfi population_marker_mfi table, or NULL.
#' @param min_cells per-sample floor for a median to count. Default 20L.
#' @return data.frame(sample_id, basis, PC1, PC2, pct_var_PC1, pct_var_PC2,
#'   n_features), or NULL.
#' @keywords internal
sample_ordination <- function(clr_tab = NULL, mfi = NULL, min_cells = 20L) {
    pca <- function(M, basis) {
        M <- M[, colSums(!is.finite(M)) == 0, drop = FALSE]
        M <- M[, apply(M, 2, stats::sd) > 0, drop = FALSE]
        if (nrow(M) < 3L || ncol(M) < 2L) {
            return(NULL)
        }
        p <- stats::prcomp(M, center = TRUE, scale. = FALSE)
        ve <- 100 * p$sdev^2 / sum(p$sdev^2)
        data.frame(
            sample_id = rownames(M),
            basis = basis,
            PC1 = p$x[, 1],
            PC2 = p$x[, 2],
            pct_var_PC1 = round(ve[1], 1),
            pct_var_PC2 = round(ve[2], 1),
            n_features = ncol(M),
            row.names = NULL,
            stringsAsFactors = FALSE
        )
    }
    out <- list()
    if (!is.null(clr_tab) && nrow(clr_tab)) {
        M <- stats::xtabs(clr ~ sample_id + population, data = clr_tab)
        M <- matrix(as.numeric(M), nrow(M), dimnames = dimnames(M))
        out[[1]] <- pca(M, "population composition (CLR)")
    }
    if (!is.null(mfi) && nrow(mfi)) {
        d <- qc_pass_rows(mfi)
        d <- d[
            is.finite(d$median_asinh) & d$n_cells >= min_cells,
            ,
            drop = FALSE
        ]
        if (nrow(d)) {
            d$feature <- paste(d$population, d$marker, sep = ": ")
            sids <- sort(unique(d$sample_id))
            fts <- sort(unique(d$feature))
            M <- matrix(
                NA_real_,
                length(sids),
                length(fts),
                dimnames = list(sids, fts)
            )
            M[cbind(
                match(d$sample_id, sids),
                match(d$feature, fts)
            )] <- d$median_asinh
            out[[2]] <- pca(M, "marker medians per population")
        }
    }
    out <- out[!vapply(out, is.null, logical(1))]
    if (!length(out)) {
        return(NULL)
    }
    do.call(rbind, out)
}

#' Figure for [sample_ordination()]
#' @param ord its result.
#' @param outfile PNG path.
#' @param group_of,batch_of named vectors, sample id to group / batch, or NULL.
#' @param colors palette. Default `fcs_colors()`.
#' @return the plot, invisibly.
#' @keywords internal
fig_sample_ordination <- function(
    ord,
    outfile,
    group_of = NULL,
    batch_of = NULL,
    colors = fcs_colors()
) {
    if (is.null(ord) || !nrow(ord)) {
        return(invisible(NULL))
    }
    ord$group <- if (!is.null(group_of)) {
        unname(group_of[ord$sample_id])
    } else {
        "all"
    }
    ord$group[is.na(ord$group)] <- "(none)"
    ord$batch <- if (!is.null(batch_of)) {
        unname(batch_of[ord$sample_id])
    } else {
        "all"
    }
    ord$batch[is.na(ord$batch)] <- "(none)"
    ord$facet <- sprintf(
        "%s\nPC1 %.0f%%, PC2 %.0f%% of variance, %d features",
        ord$basis,
        ord$pct_var_PC1,
        ord$pct_var_PC2,
        ord$n_features
    )
    fills <- population_colours(sort(unique(ord$group)), colors = colors)
    fig <- ggplot(ord, aes(PC1, PC2)) +
        geom_point(
            aes(colour = group, shape = batch),
            size = 2.6,
            alpha = 0.9
        ) +
        geom_text(
            aes(label = sample_id),
            size = 2.2,
            vjust = -1,
            check_overlap = TRUE,
            colour = colors$axis_text %||% "grey30"
        ) +
        scale_colour_manual(values = fills) +
        facet_wrap(~facet, scales = "free") +
        labs(
            title = "PCA of the samples",
            subtitle = paste(
                "One point per sample, from population composition and from",
                "marker medians. Colour: group. Shape: batch. No test"
            ),
            colour = "group",
            shape = "batch"
        ) +
        theme_cyto(9, colors = colors)
    safe_ggsave(outfile, plot = fig, width = 11, height = 5.2, dpi = 150)
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

#' Remove the files an earlier run wrote that this run did not write again
#'
#' A results folder reused by a rerun kept every file the new run did not
#' write: on an open data set, a list of refused controls from an earlier run
#' still named a control that the new run accepted. Each run records the files
#' it wrote in `run_outputs.txt` (files under `outdir` modified since the run
#' started). After a completed run, files from the previous list that were not
#' written again are removed, with empty folders left by them. Files that no
#' run listed (inputs, the user's own files, a log written by a wrapper before
#' the run) are never touched. After a failed run nothing is removed and the
#' previous list is kept in the new one, so the next completed run removes
#' them.
#' @param outdir the results folder.
#' @param started the run's start time.
#' @param previous relative paths listed by the previous run, read before
#'   this run wrote anything (see [read_run_outputs()]).
#' @param completed whether the run completed.
#' @param list_file name of the list in `outdir`.
#' @return the relative paths removed, invisibly.
#' @keywords internal
tidy_run_outputs <- function(
    outdir,
    started,
    previous = character(0),
    completed = TRUE,
    list_file = "run_outputs.txt"
) {
    if (!dir.exists(outdir)) {
        return(invisible(character(0)))
    }
    # On Windows normalizePath() writes backslashes unless told otherwise.
    full_path <- function(x) normalizePath(x, winslash = "/", mustWork = FALSE)
    root <- full_path(outdir)
    # The list lives in the layout (00_run/txt/); one at the top is from a run
    # before the layout, and is replaced.
    lf <- output_relpath(list_file)
    all <- list.files(outdir, recursive = TRUE, all.files = TRUE, no.. = TRUE)
    all <- setdiff(all, c(list_file, lf))
    mt <- file.mtime(file.path(outdir, all))
    mine <- all[!is.na(mt) & mt >= started - 1]
    # Only plain relative paths inside the folder.
    safe <- function(p) {
        p <- p[nzchar(p) & !grepl("^/|^~|(^|/)\\.\\.(/|$)", p)]
        full <- full_path(file.path(outdir, p))
        p[startsWith(full, paste0(root, "/"))]
    }
    previous <- safe(unique(previous))
    stale <- previous[
        file.exists(file.path(outdir, previous)) &
            !dir.exists(file.path(outdir, previous)) &
            !previous %in% mine
    ]
    removed <- character(0)
    if (completed && length(stale)) {
        ok <- file.remove(file.path(outdir, stale))
        removed <- stale[ok]
        dirs <- unique(dirname(removed))
        dirs <- dirs[dirs != "."]
        for (d in dirs[order(-nchar(dirs))]) {
            fd <- file.path(outdir, d)
            if (
                dir.exists(fd) &&
                    !length(list.files(fd, all.files = TRUE, no.. = TRUE))
            ) {
                unlink(fd, recursive = TRUE)
            } # empty: unlink() keeps directories otherwise
        }
    }
    keep <- if (completed) mine else union(mine, stale)
    dir.create(
        dirname(file.path(outdir, lf)),
        recursive = TRUE,
        showWarnings = FALSE
    )
    writeLines(
        c(
            "# Files written by the last cyRAVEN run in this folder. The next completed",
            "# run removes those it does not write again; no other file is touched.",
            sort(keep)
        ),
        file.path(outdir, lf)
    )
    if (lf != list_file && file.exists(file.path(outdir, list_file))) {
        file.remove(file.path(outdir, list_file))
    }
    invisible(removed)
}

#' Files listed by the previous run in a results folder
#' @param outdir the results folder.
#' @param list_file name of the list.
#' @return relative paths, or character(0).
#' @keywords internal
read_run_outputs <- function(outdir, list_file = "run_outputs.txt") {
    f <- output_path(outdir, list_file)
    if (!file.exists(f)) {
        return(character(0))
    }
    x <- tryCatch(readLines(f, warn = FALSE), error = function(e) character(0))
    x[nzchar(x) & !startsWith(x, "#")]
}
