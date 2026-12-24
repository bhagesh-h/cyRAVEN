# Which population does each cluster correspond to?
#
# explore_vs_populations.csv holds the cross-tabulation of clusters and declared
# populations, and the marker heatmap shows what a cluster expresses. This
# figure assigns the clusters to populations.
#
# Weber & Robinson (Cytometry A 2016, 89:1084-1096) match clusters to manually
# gated populations and score the match with the F1 statistic, the harmonic mean
# of precision and recall. The same matrix is drawn here. As in CyCadas
# (Bioinformatics 2024, 40:btae595), the cells without an assignment stay
# visible.
#
# F1 is used and not the largest overlap. A cluster of 2,000 cells with 600 CD4
# T cells can have CD4 T cells as its most frequent label even when these are 1%
# of all CD4 T cells. F1 is high only when most of the cluster is that
# population and most of that population is in the cluster. Precision and recall
# are both in the table.
#
# "Other CD45+" is the remainder and not a cell type. It is left out of the
# ranking and has its own column, so that a cluster the specification does not
# describe is shown as such.

#' Assign each unsupervised cluster the declared population it corresponds to
#'
#' @param ct Long cross-tabulation with columns `cluster`, `population`,
#'   `cells`, and optionally `phenotype`: one row per cluster x population pair.
#' @return data.frame, one row per cluster, carrying the called identity, the
#'   precision/recall/F1 behind it, the runner-up, and the catch-all share.
#' @keywords internal
cluster_identity_table <- function(ct) {
    if (
        is.null(ct) ||
            !nrow(ct) ||
            !all(c("cluster", "population", "cells") %in% names(ct))
    ) {
        return(NULL)
    }
    ct <- ct[is.finite(ct$cells) & ct$cells > 0, , drop = FALSE]
    if (!nrow(ct)) {
        return(NULL)
    }

    n_cluster <- tapply(ct$cells, ct$cluster, sum)
    n_pop <- tapply(ct$cells, ct$population, sum)
    is_other <- is_catch_all_label(ct$population)

    rows <- lapply(unique(as.character(ct$cluster)), function(k) {
        sub <- ct[as.character(ct$cluster) == k, , drop = FALSE]
        tot <- sum(sub$cells)
        other_pct <- 100 *
            sum(sub$cells[is_catch_all_label(sub$population)]) /
            tot
        real <- sub[!is_catch_all_label(sub$population), , drop = FALSE]
        if (!nrow(real)) {
            return(data.frame(
                cluster = k,
                cells = tot,
                identity = "undescribed",
                precision = NA_real_,
                recall = NA_real_,
                f1 = NA_real_,
                runner_up = NA_character_,
                runner_up_f1 = NA_real_,
                pct_catch_all = round(other_pct, 1),
                stringsAsFactors = FALSE
            ))
        }
        # precision: of this cluster, how much is that population.
        # recall:    of that population, how much is in this cluster.
        prec <- real$cells / tot
        rec <- real$cells / as.numeric(n_pop[as.character(real$population)])
        f1 <- ifelse(prec + rec > 0, 2 * prec * rec / (prec + rec), 0)
        o <- order(-f1)
        data.frame(
            cluster = k,
            cells = tot,
            identity = as.character(real$population)[o[1]],
            precision = round(100 * prec[o[1]], 1),
            recall = round(100 * rec[o[1]], 1),
            f1 = round(f1[o[1]], 3),
            runner_up = if (length(o) > 1L) {
                as.character(real$population)[o[2]]
            } else {
                NA_character_
            },
            runner_up_f1 = if (length(o) > 1L) round(f1[o[2]], 3) else NA_real_,
            pct_catch_all = round(other_pct, 1),
            stringsAsFactors = FALSE
        )
    })
    out <- do.call(rbind, rows)

    # The ranking always returns a best match, so the figure states how good the
    # match is. The limits are a convention and are given on the figure.
    out$call <- ifelse(
        out$pct_catch_all >= 70,
        "undescribed by the specification",
        ifelse(
            is.na(out$f1) | out$f1 < 0.2,
            "no clear match",
            ifelse(out$f1 >= 0.5, "confident", "partial")
        )
    )
    # The share of the remainder limits the rating. F1 is computed over the
    # declared labels only, so a cluster with 60% remainder and 40% NK cells can
    # have a high F1 for NK cells. A cluster with half or more remainder is
    # rated "partial" at most.
    out$call[out$pct_catch_all >= 50 & out$call == "confident"] <- "partial"
    out$identity[
        out$call == "undescribed by the specification"
    ] <- "undescribed"
    if ("phenotype" %in% names(ct)) {
        out$phenotype <- ct$phenotype[match(
            out$cluster,
            as.character(ct$cluster)
        )]
    }
    out$pct_of_cells <- round(100 * out$cells / sum(as.numeric(n_cluster)), 2)
    out[order(-out$cells), , drop = FALSE]
}

#' Figure: which declared population each unsupervised cluster corresponds to
#'
#' The correspondence matrix of (2) above: clusters as rows, declared
#' populations as columns, fill is the share of the cluster. Rows are grouped by
#' the called identity so the answer is readable off the row labels alone, and
#' the catch-all keeps its own column at the right so an undescribed cluster is
#' visibly undescribed.
#'
#' @param ct Long cross-tabulation; see [cluster_identity_table()].
#' @param ident Output of [cluster_identity_table()]; computed if NULL.
#' @param outfile Destination PNG.
#' @param panel_label Panel name for the title; empty for none.
#' @param colors Palette.
#' @return invisibly, `outfile`, or `NULL` when there was nothing to draw.
#' @keywords internal
fig_cluster_identity <- function(
    ct,
    ident,
    outfile,
    panel_label = "",
    colors = fcs_colors()
) {
    if (is.null(ident)) {
        ident <- cluster_identity_table(ct)
    }
    if (is.null(ident) || !nrow(ident)) {
        return(invisible(NULL))
    }
    d <- ct[is.finite(ct$cells) & ct$cells > 0, , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    tot <- tapply(d$cells, d$cluster, sum)
    d$pct <- 100 * d$cells / as.numeric(tot[as.character(d$cluster)])

    # Columns: real populations first, in a stable order, catch-all last. The
    # remainder is not a lineage and must not sit between two that are.
    pops <- unique(as.character(d$population))
    oth <- pops[is_catch_all_label(pops)]
    real <- sort(setdiff(pops, oth))
    d$population <- factor(
        as.character(d$population),
        levels = c(real, sort(oth))
    )

    # Rows: grouped by the called identity, largest cluster first inside each
    # group, so a reader scanning the row labels reads the answer without
    # decoding the fill.
    ident <- ident[
        order(ident$identity == "undescribed", ident$identity, -ident$cells),
        ,
        drop = FALSE
    ]
    # The row label holds the phenotype of the cluster, that is, what it
    # expresses. The facet shows the declared population that it overlaps.
    rlab <- sprintf(
        "%s  (n=%s)%s",
        ident$cluster,
        format(ident$cells, big.mark = ",", trim = TRUE),
        if (!is.null(ident$subset_label)) {
            ifelse(
                is.na(ident$subset_label),
                "",
                paste0("  -  ", ident$subset_label)
            )
        } else {
            ""
        }
    )
    names(rlab) <- ident$cluster
    d <- d[as.character(d$cluster) %in% ident$cluster, , drop = FALSE]
    d$row <- factor(unname(rlab[as.character(d$cluster)]), levels = rev(rlab))
    d$grp <- factor(
        ident$identity[match(as.character(d$cluster), ident$cluster)],
        levels = unique(ident$identity)
    )

    nk <- nrow(ident)
    np <- nlevels(d$population)
    # The width is set before the text is written, because ggplot2 does not wrap
    # titles, subtitles or captions. cap_wrap() wraps them to this width.
    .w <- max(9, 0.46 * np + 6.2)
    .h <- max(5.5, 0.26 * nk + 3.4)
    p <- ggplot2::ggplot(d, ggplot2::aes(population, row, fill = pct)) +
        ggplot2::geom_tile(colour = colors$tile_border, linewidth = 0.25) +
        # The number is printed in the tile, so it need not be read from a
        # colour bar. The text is light on the dark end of the scale.
        ggplot2::geom_text(
            data = d[d$pct >= 5, , drop = FALSE],
            ggplot2::aes(label = round(pct), colour = pct > 55),
            size = 2.5,
            show.legend = FALSE
        ) +
        ggplot2::scale_colour_manual(
            values = c(`FALSE` = "grey20", `TRUE` = "white"),
            guide = "none"
        ) +
        ggplot2::facet_grid(
            grp ~ .,
            scales = "free_y",
            space = "free_y",
            switch = "y",
            labeller = ggplot2::label_wrap_gen(width = 18)
        ) +
        ggplot2::scale_fill_gradient(
            low = "white",
            high = "#B2182B",
            limits = c(0, 100),
            name = "% of cluster"
        ) +
        ggplot2::labs(
            title = paste0(
                "Best matching population per cluster",
                if (nzchar(panel_label)) paste0(" - ", panel_label) else ""
            ),
            subtitle = cap_wrap(
                paste(
                    "One row per cluster. Colour: share of the cluster in",
                    "each population. The match is scored by F1, which is",
                    "high only if most of the cluster belongs to the",
                    "population and most of the population is in the cluster"
                ),
                .w
            ),
            caption = cap_wrap(
                paste(
                    "Every cluster has a best match, even a poor one. Check",
                    "the column call in explore_cluster_identity.csv before",
                    "using a name (confident: F1 of 0.5 or more).",
                    "Undescribed: at least 70% of the cells match no declared",
                    "population. Method: Weber & Robinson, Cytometry A",
                    "2016;89:1084-1096."
                ),
                .w
            ),
            x = NULL,
            y = NULL
        ) +
        theme_cyto(9, colors = colors) +
        theme_panel_borders() +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(
                angle = 45,
                hjust = 1,
                size = 7.5
            ),
            axis.text.y = ggplot2::element_text(size = 7),
            strip.placement = "outside",
            strip.text.y.left = ggplot2::element_text(
                angle = 0,
                hjust = 1,
                size = 7.5
            ),
            plot.caption = ggplot2::element_text(hjust = 0, size = 7),
            plot.title.position = "plot",
            plot.caption.position = "plot",
            panel.grid = ggplot2::element_blank()
        )

    # The extra inches are for the row labels: they now carry the subset
    # phenotype as well as the cluster id, which is the longest text on the
    # figure and would otherwise squeeze the tiles.
    safe_ggsave(
        outfile,
        plot = p,
        width = .w + 2.2,
        height = .h,
        dpi = 200,
        limitsize = FALSE
    )
    invisible(outfile)
}
