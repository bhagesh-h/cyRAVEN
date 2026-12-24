# Figures for --total-counts
#
# 1. The QC figure shows the input: whether the yields are plausible and whether
#    every acquisition has one. An error in a yield is carried into every number
#    derived from it, so look at this figure first, as for
#    absolute_counts_qc.png.
# 2. The derived figure shows each cluster as a cell number beside its share, so
#    that a change of the whole compartment is visible.

#' Run an expression and restore the random stream afterwards
#'
#' `run_cyraven()` sets the seed once, and later steps draw from the same
#' stream. A step that draws random numbers, such as a figure with
#' `geom_jitter()`, would change every later draw, for example which cells the
#' embedding uses. With the stream restored, a run with `--total-counts` gives
#' the same results as a run without it, apart from the files the option adds.
#' @param expr Expression to evaluate.
#' @return the value of `expr`.
#' @keywords internal
without_spending_draws <- function(expr) {
    had <- exists(".Random.seed", .GlobalEnv)
    old <- if (had) get(".Random.seed", .GlobalEnv) else NULL
    on.exit(
        {
            if (had) {
                assign(".Random.seed", old, .GlobalEnv)
            } else if (exists(".Random.seed", .GlobalEnv)) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        },
        add = TRUE
    )
    force(expr)
}

#' Seed the random stream for the rest of the calling function
#'
#' The caller's stream comes back when that function ends, so a seeded step
#' cannot change which random numbers a later step draws. Both withr calls are
#' needed: `local_seed()` of withr 3.0.2 sets the seed but does not restore the
#' stream, `local_preserve_seed()` does.
#' @param seed the seed.
#' @param envir frame of the calling function.
#' @return invisibly, `seed`.
#' @keywords internal
local_draws <- function(seed, envir = parent.frame()) {
    withr::local_preserve_seed(.local_envir = envir)
    withr::local_seed(seed, .local_envir = envir)
    invisible(seed)
}

#' Sanity figure for externally supplied total cell counts
#'
#' The axis is logarithmic. A value entered in the wrong unit is off by a factor
#' of a thousand or more and stands out there, while on a linear axis it would
#' flatten all other values.
#' @param tc Matched total counts from `load_total_counts()`.
#' @param outfile Destination PNG.
#' @param group_of Optional named vector, sample_id -> group.
#' @param all_samples Optional character vector of every sample in the run, so
#'   that samples without a total can be named.
#' @param panel_label Marker-panel name added to the title; empty for none.
#'   A multi-panel run writes one of these per panel, and without the label in
#'   the image the two are distinguishable only by filename, which fails the
#'   moment either is pasted into a slide or a report. Same convention as
#'   `fig_umap_overview()` and `fig_group_comparison()`.
#' @return invisibly, `outfile`, or `NULL` when there was nothing to draw.
#' @keywords internal
fig_total_counts_qc <- function(
    tc,
    outfile,
    group_of = NULL,
    all_samples = NULL,
    panel_label = ""
) {
    if (is.null(tc) || !nrow(tc)) {
        return(invisible(NULL))
    }
    d <- tc[order(tc$total_cells), , drop = FALSE]
    d$sample_id <- factor(d$sample_id, levels = d$sample_id)
    d$group <- if (!is.null(group_of)) {
        unname(group_of[as.character(d$sample_id)])
    } else {
        NA
    }
    if (all(is.na(d$group))) {
        d$group <- "all samples"
    }

    med <- stats::median(d$total_cells)
    missing_n <- if (!is.null(all_samples)) {
        length(setdiff(all_samples, tc$sample_id))
    } else {
        0L
    }

    sub <- paste0(
        nrow(d),
        " sample(s) with a total cell count, median ",
        format(med, big.mark = ",", scientific = FALSE),
        " cells",
        if (missing_n) {
            paste0(
                ". ",
                missing_n,
                " sample(s) without one are not in",
                " the figures with cell numbers"
            )
        } else {
            ""
        }
    )

    # Points on a stem and not bars, because a log axis has no baseline and a
    # bar would hide an error of the unit. Computed outside aes(), since d$
    # inside it is deprecated in ggplot2 and gives a warning.
    stem_base <- min(d$total_cells) * 0.75
    p <- ggplot2::ggplot(
        d,
        ggplot2::aes(sample_id, total_cells, colour = group)
    ) +
        ggplot2::geom_segment(
            ggplot2::aes(xend = sample_id, yend = total_cells),
            y = stem_base,
            linewidth = 0.4,
            alpha = 0.55
        ) +
        ggplot2::geom_point(size = 2.6) +
        ggplot2::geom_hline(
            yintercept = med,
            linetype = "dashed",
            linewidth = 0.4
        ) +
        ggplot2::scale_y_log10(labels = function(x) {
            format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
        }) +
        ggplot2::labs(
            title = paste0(
                "Supplied total cell counts",
                if (nzchar(panel_label)) paste0(" - ", panel_label) else ""
            ),
            subtitle = sub,
            caption = paste(
                "Check this figure before using cells_absolute.",
                "A value in a wrong unit lies far from the dashed median."
            ),
            x = NULL,
            y = "total cells (log scale)",
            fill = NULL
        ) +
        theme_cyto() +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
        )
    safe_ggsave(
        outfile,
        plot = p,
        width = max(7, 0.42 * nrow(d) + 3.5),
        height = 5.2,
        dpi = 200
    )
    invisible(outfile)
}

#' Cluster abundance as a cell number, beside the same cluster as a share
#'
#' A cluster that changes in number but not in share belongs to a compartment
#' that changed in size. One that changes in share but not in number stayed the
#' same while other clusters changed.
#' @param ab Abundance table carrying a share column and cells_absolute.
#' @param outfile Destination PNG.
#' @param group_of Named vector, sample_id -> group.
#' @param max_clusters Facet cap, largest populations first.
#' @param share_col The share column. Explore writes `pct_of_gated`, the
#'   declared run writes `pct_of_cd45_pos`; resolved rather than hard-coded so
#'   one figure serves both, and so a table carrying neither is skipped rather
#'   than drawn against a column of NULL.
#' @return invisibly, `outfile`, or `NULL` when there was nothing to draw.
#' @keywords internal
fig_absolute_vs_share <- function(
    ab,
    outfile,
    group_of = NULL,
    max_clusters = Inf,
    share_col = NULL,
    panel_label = ""
) {
    if (is.null(ab) || !"cells_absolute" %in% names(ab)) {
        return(invisible(NULL))
    }
    share_col <- share_col %||%
        intersect(c("pct_of_gated", "pct_of_cd45_pos"), names(ab))[1]
    if (is.na(share_col) || !share_col %in% names(ab)) {
        return(invisible(NULL))
    }
    d <- ab[is.finite(ab$cells_absolute), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    d$group <- if (!is.null(group_of)) {
        unname(group_of[d$sample_id])
    } else {
        "all samples"
    }
    d <- d[!is.na(d$group), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }

    # Largest clusters first: a facet grid of 40 rare clusters is unreadable and
    # the rare ones are where the counting limit bites hardest anyway.
    ord <- names(sort(
        tapply(d[[share_col]], d$population, stats::median, na.rm = TRUE),
        decreasing = TRUE
    ))
    keep <- utils::head(ord, max_clusters)
    d <- d[d$population %in% keep, , drop = FALSE]
    d$population <- factor(d$population, levels = keep)

    # The label of the share row names its column (pct_of_cd45_pos in the
    # declared run, pct_of_gated in explore). The factor levels are built from
    # that label, so the two cannot differ.
    share_lab <- paste0("share (", share_col, ", %)")
    # Explore's rows are numbered clusters (k1, k2, ...); the declared run's are
    # named populations. Decided from the data rather than passed in, so a
    # caller cannot label one as the other by forgetting an argument.
    unit_lab <- if (
        all(grepl("^k?[0-9]+$", unique(as.character(d$population))))
    ) {
        "Explore clusters"
    } else {
        "Populations"
    }
    long <- rbind(
        data.frame(
            population = d$population,
            group = d$group,
            value = d[[share_col]],
            measure = share_lab,
            stringsAsFactors = FALSE
        ),
        data.frame(
            population = d$population,
            group = d$group,
            value = d$cells_absolute,
            measure = "cells (absolute)",
            stringsAsFactors = FALSE
        )
    )
    long$measure <- factor(
        long$measure,
        levels = c(share_lab, "cells (absolute)")
    )
    stopifnot(!anyNA(long$measure))
    n_zero <- sum(!is.finite(long$value) | long$value <= 0, na.rm = TRUE)
    long <- long[is.finite(long$value) & long$value > 0, , drop = FALSE]
    if (!nrow(long)) {
        return(invisible(NULL))
    }

    p <- ggplot2::ggplot(long, ggplot2::aes(group, value, fill = group)) +
        ggplot2::geom_boxplot(
            outlier.shape = NA,
            alpha = 0.55,
            linewidth = 0.3
        ) +
        # position_jitter(seed=) fixes the offsets, so the figure is
        # reproducible and the shared random stream is not used. The caller also
        # wraps the figure in without_spending_draws(), because this depends on
        # the version of ggplot2.
        ggplot2::geom_point(
            position = ggplot2::position_jitter(
                width = 0.16,
                height = 0,
                seed = 42L
            ),
            size = 0.9,
            alpha = 0.8
        ) +
        # Every panel has its own y axis numbers. `facet_grid` labels only the
        # leftmost panel of a row, although the scales are free.
        # `axes = "all_y"` (ggplot2 >= 3.5) repeats them. facet_wrap would put
        # both faceting variables into one strip and cut off the names of the
        # populations.
        ggplot2::facet_grid(
            measure ~ population,
            scales = "free_y",
            axes = "all_y",
            labeller = ggplot2::labeller(
                population = function(v) {
                    gsub("(.{1,14})(\\s|$)", "\\1\n", as.character(v))
                }
            )
        ) +
        # Log scale on both rows. The sizes of populations in blood span orders
        # of magnitude, and on a linear axis small ones could not be read. Equal
        # distances are equal fold changes.
        #
        # Zeros cannot be drawn on a log axis. They are left out, and the
        # subtitle gives their number.
        ggplot2::scale_y_log10(labels = function(x) {
            format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
        }) +
        ggplot2::labs(
            # "Clusters" only for explore. The rows of the declared run are
            # populations of the specification.
            title = paste0(
                unit_lab,
                ": share and cell number",
                if (nzchar(panel_label)) paste0(" - ", panel_label) else ""
            ),
            # The sample count goes in the subtitle for the same reason the
            # panel goes in the title: on a multi-panel run these figures are
            # otherwise identical furniture, and "12 samples" versus "8 samples"
            # is the quickest way to see which cohort you are looking at.
            subtitle = paste0(
                if (length(keep) < length(ord)) {
                    paste0(
                        "The ",
                        length(keep),
                        " largest of ",
                        length(ord),
                        " "
                    )
                } else {
                    paste0("All ", length(keep), " ")
                },
                tolower(unit_lab),
                ", ",
                length(unique(d$sample_id)),
                " sample(s), log axis. Cell number = share x supplied total ",
                "count",
                if (n_zero) {
                    paste0(
                        ". ",
                        n_zero,
                        " zero value(s) cannot be shown on a log axis"
                    )
                } else {
                    ""
                }
            ),
            caption = paste(
                "Difference in the lower row only: the number of cells",
                "changed, not their share. Upper row only: the share changed,",
                "not the number. Cell numbers combine two instruments and",
                "include the error of both."
            ),
            x = NULL,
            y = NULL,
            fill = NULL
        ) +
        theme_cyto() +
        theme_panel_borders() +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
            legend.position = "none"
        )
    # At 1.5in per population "Non-classical monocytes" and "HLA-DR low
    # monocytes" were clipped to "lassical monoc" and "DR low mono". The strip
    # text now wraps at 14 characters, so a long name takes two short lines
    # instead of one clipped one, and 1.8in per panel is enough to hold it.
    # Sizing from the longest name instead produced a 59-inch figure, which is
    # not a fix.
    safe_ggsave(
        outfile,
        plot = p,
        width = min(max(8, 1.8 * length(keep) + 2.5), 34),
        height = 8.2,
        dpi = 200,
        limitsize = FALSE
    )
    invisible(outfile)
}
