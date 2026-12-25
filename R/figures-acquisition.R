# SECTION 9e, ACQUISITION-TIME QC FIGURE
# =============================================================================

#' Event rate across the acquisition, with the flagged intervals marked
#'
#' One panel per sample. The line is the number of events in each time interval.
#' The marked points are intervals whose rate or whose channel signal differs
#' from the rest of the file.
#'
#' A stable acquisition gives a roughly flat line. A trough is often a partial
#' clog, a spike a bubble, and a step a change of settings during the tube. Only
#' the rate is drawn, because it has the same axis in every panel. The channel
#' behind each flag is named in `acquisition_qc.csv`.
#'
#' @param bins the `bins` element of [run_acquisition_qc()]
#' @param outfile Path to write the figure to.
#' @param summary the `summary` element, used for the subtitle
#' @param dpi Resolution in dots per inch. Default `200`.
#' @param colors Named list of colours; defaults to the package palette. Default
#'   `fcs_colors()`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2, n_cells = 4000)
#' # make CD3 brighter for a tenth of the measurement of S02
#' x$pops$S02$tmat[1601:2000, "CD3"] <- x$pops$S02$tmat[1601:2000, "CD3"] + 1
#' qc <- run_acquisition_qc(x$reads, x$pops, n_bins = 20)
#' out <- tempfile(fileext = ".png")
#' fig_acquisition_qc(qc$bins, out, summary = qc$summary, dpi = 100)
#' file.exists(out)
#' @export
fig_acquisition_qc <- function(
    bins,
    outfile,
    summary = NULL,
    dpi = 200,
    colors = fcs_colors()
) {
    if (is.null(bins) || !nrow(bins)) {
        log_msg("[fig] no acquisition-time bins, figure skipped")
        return(invisible(NULL))
    }
    d <- bins[is.finite(bins$n_events), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    d$t_mid <- (d$time_from + d$time_to) / 2

    n_bad <- if (!is.null(summary)) {
        sum(summary$verdict %in% c("unstable", "unstable, minor"), na.rm = TRUE)
    } else {
        length(unique(d$sample_id[d$flagged]))
    }
    n_s <- length(unique(d$sample_id))

    fig <- ggplot(d, aes(x = t_mid, y = n_events)) +
        geom_line(linewidth = 0.35, colour = colors$na_fill %||% "grey60") +
        geom_point(
            data = d[d$flagged, , drop = FALSE],
            size = 1.1,
            colour = colors$threshold_review %||% "firebrick"
        ) +
        facet_wrap(~sample_id, scales = "free", ncol = 4) +
        labs(
            title = "Event rate during the acquisition",
            subtitle = paste0(
                "Events per time interval. Marked intervals differ from the ",
                "rest of the file\n",
                n_bad,
                " of ",
                n_s,
                " sample(s) have at least one marked interval. Their effect ",
                "on the percentages is in acquisition_qc_impact.csv"
            ),
            x = "acquisition time (file units)",
            y = "events in slice"
        ) +
        theme_cyto(8, colors = colors)
    safe_ggsave(
        outfile,
        plot = fig,
        width = min(14, 3.6 * min(4, n_s)),
        height = max(3, 2.4 * ceiling(n_s / 4)),
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}
