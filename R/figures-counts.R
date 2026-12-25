# SECTION 9c, EXTERNAL ABSOLUTE CELL COUNTS QC FIGURE
# =============================================================================

#' QC heatmap for --absolute-counts: one tile per sample x population
#'
#' The colour is log10(cells/uL), with one row per matched sample and one column
#' per population. A blank tile means that the source file has no value there;
#' it does not mean zero.
#'
#' The counts come from outside the pipeline. Check this figure for typing
#' errors, wrong units and unmatched samples before reading absolute_counts.png.
#' Controls and samples that failed QC are labelled and stay in the figure.
#' @param ac The ac.
#' @param outfile Path to write the figure to.
#' @param group_of Named character vector mapping sample_id to group label.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `200`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' counts <- data.frame(
#'     sample_id = x$freq$sample_id,
#'     population = x$freq$population,
#'     cells_per_ul = 20 * x$freq$pct_of_cd45_pos
#' )
#' out <- tempfile(fileext = ".png")
#' fig_absolute_counts_qc(counts, out, group_of = x$group_of, dpi = 100)
#' file.exists(out)
#' @export
fig_absolute_counts_qc <- function(
    ac,
    outfile,
    group_of = NULL,
    dpi = 200,
    colors = fcs_colors()
) {
    d <- ac
    is_ctrl <- if ("is_control" %in% names(d)) d$is_control else FALSE
    qc_stat <- if ("qc_status" %in% names(d)) d$qc_status else NA_character_
    d$tag <- ifelse(
        is_ctrl,
        " [control]",
        ifelse(!is.na(qc_stat) & qc_stat != "pass", " [QC-failed]", "")
    )
    d$row_label <- paste0(d$sample_id, d$tag)
    if (!is.null(group_of)) {
        d$grp <- unname(group_of[d$sample_id])
        ord <- unique(d[order(d$grp, d$sample_id), c("row_label", "grp")])
    } else {
        ord <- unique(d[order(d$sample_id), "row_label", drop = FALSE])
    }
    d$row_label <- factor(d$row_label, levels = rev(unique(ord$row_label)))
    pop_ord <- stats::aggregate(cells_per_ul ~ population, d, median)
    d$population <- factor(
        d$population,
        levels = pop_ord$population[order(-pop_ord$cells_per_ul)]
    )

    n_s <- nlevels(d$row_label)
    n_p <- nlevels(d$population)
    fig <- ggplot(
        d,
        aes(population, row_label, fill = log10(pmax(cells_per_ul, 1)))
    ) +
        geom_tile(colour = colors$tile_border, linewidth = 0.3) +
        scale_fill_viridis_c(
            name = "log10(cells/\u00b5L)",
            na.value = colors$na_fill,
            option = colors$count_viridis
        ) +
        labs(
            title = "Supplied cell counts per sample and population",
            subtitle = paste(
                "Blank: no value in the source file. Controls and samples",
                "that failed QC are shown and labelled"
            ),
            x = NULL,
            y = NULL
        ) +
        theme_cyto(9, colors = colors) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5),
            axis.text.y = element_text(size = 7.5),
            panel.grid = element_blank()
        )
    safe_ggsave(
        outfile,
        plot = fig,
        width = max(8, 0.5 * n_p + 2),
        height = max(4, 0.22 * n_s + 1.5),
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

# =============================================================================
