# Gate uncertainty figures

#' Population frequencies with the uncertainty of the gate that produced them
#'
#' One row per population and one point per sample. The bar is plus and minus
#' the standard uncertainty of the frequency that comes from the position of the
#' thresholds.
#'
#' Compare the spread between samples with the length of the bars. Where the
#' bars are as wide as the spread, the variation may come from the gate, and a
#' group difference in that population should not be interpreted, whatever its
#' p-value.
#'
#' Controls and samples that failed QC are left out, because their percentages
#' refer to a different parent.
#'
#' @param ufreq the `frequencies` element of [run_gate_uncertainty()]
#' @param outfile Path to write the figure to.
#' @param group_of Named character vector mapping sample_id to group label.
#' @param dpi Resolution in dots per inch. Default `200`.
#' @param colors Named list of colours; defaults to the package palette. Default
#'   `fcs_colors()`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2, n_cells = 1000)
#' u <- run_gate_uncertainty(
#'     x$pops,
#'     x$gates,
#'     x$verdicts,
#'     x$panel_of,
#'     x$spec,
#'     B = 10
#' )
#' out <- tempfile(fileext = ".png")
#' fig_frequency_uncertainty(
#'     u$frequencies,
#'     out,
#'     group_of = x$group_of,
#'     dpi = 100
#' )
#' file.exists(out)
#' @export
fig_frequency_uncertainty <- function(
    ufreq,
    outfile,
    group_of = NULL,
    dpi = 200,
    colors = fcs_colors()
) {
    if (is.null(ufreq) || !nrow(ufreq)) {
        log_msg(
            "[fig] no uncertainty table, frequency uncertainty figure skipped"
        )
        return(invisible(NULL))
    }
    d <- ufreq[
        (ufreq$qc_status %||% "pass") == "pass" &
            is.finite(ufreq$pct_of_cd45_pos),
        ,
        drop = FALSE
    ]
    if (!nrow(d)) {
        log_msg(
            "[fig] no QC-passing samples, frequency uncertainty figure skipped"
        )
        return(invisible(NULL))
    }
    d$u <- ifelse(is.finite(d$u_pct_points), d$u_pct_points, 0)
    d$lo <- pmax(0, d$pct_of_cd45_pos - d$u)
    d$hi <- d$pct_of_cd45_pos + d$u

    ord <- stats::aggregate(pct_of_cd45_pos ~ population, d, median)
    d$population <- factor(
        d$population,
        levels = ord$population[order(ord$pct_of_cd45_pos)]
    )

    has_grp <- !is.null(group_of) && any(!is.na(group_of[d$sample_id]))
    if (has_grp) {
        d$grp <- unname(group_of[d$sample_id])
        d <- d[!is.na(d$grp), , drop = FALSE]
        fills <- population_colours(sort(unique(d$grp)), colors = colors)
    }

    # How many populations have bars wider than the between-sample spread.
    # Stated in the subtitle.
    agg <- do.call(
        rbind,
        lapply(split(d, d$population), function(g) {
            data.frame(
                population = g$population[1],
                # like with like: u is a standard uncertainty, so the samples'
                # spread is put on the same scale, a robust SD (IQR / 1.349)
                spread = stats::IQR(g$pct_of_cd45_pos, na.rm = TRUE) / 1.349,
                u = median(g$u, na.rm = TRUE),
                stringsAsFactors = FALSE
            )
        })
    )
    n_swamped <- sum(
        is.finite(agg$u) & agg$u > 0 & agg$u >= agg$spread,
        na.rm = TRUE
    )

    fig <- ggplot(d, aes(x = pct_of_cd45_pos, y = population)) +
        geom_linerange(
            aes(xmin = lo, xmax = hi),
            orientation = "y",
            linewidth = 0.45,
            colour = colors$na_fill %||% "grey60"
        ) +
        (if (has_grp) {
            geom_point(
                aes(fill = grp),
                shape = 21,
                size = 2,
                stroke = 0.3,
                colour = colors$tile_border %||% "grey20"
            )
        } else {
            geom_point(
                shape = 21,
                size = 2,
                stroke = 0.3,
                fill = colors$reference_fill %||% "white",
                colour = colors$tile_border %||% "grey20"
            )
        }) +
        (if (has_grp) {
            scale_fill_manual(name = NULL, values = fills)
        } else {
            NULL
        }) +
        labs(
            title = "Population abundance with gate uncertainty",
            subtitle = paste0(
                "Bar: standard uncertainty of the percentage, calculated from ",
                "the cuts\n",
                n_swamped,
                " of ",
                nrow(agg),
                " population(s): the uncertainty is as large ",
                "as the spread between samples, or larger"
            ),
            x = "% of CD45+",
            y = NULL
        ) +
        theme_cyto(9, colors = colors) +
        theme(panel.grid.major.y = element_blank())
    safe_ggsave(
        outfile,
        plot = fig,
        width = 8.5,
        height = max(3.5, 0.34 * nlevels(d$population) + 1.8),
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

#' Number of samples in which each population can be measured
#'
#' One bar per population, divided into samples with enough events to quantify
#' it, enough to detect it, or neither.
#'
#' A population below the limit of quantification in most samples cannot be
#' measured in this cohort. Other gates do not help; more acquired events or a
#' higher `--max-events-per-file` do. Where only part of the samples are above
#' the limit, a group difference may depend on which samples these are.
#'
#' @param ufreq the `frequencies` element of [run_gate_uncertainty()]
#' @param outfile Path to write the figure to.
#' @param dpi Resolution in dots per inch. Default `200`.
#' @param colors Named list of colours; defaults to the package palette. Default
#'   `fcs_colors()`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2, n_cells = 1000)
#' u <- run_gate_uncertainty(
#'     x$pops,
#'     x$gates,
#'     x$verdicts,
#'     x$panel_of,
#'     x$spec,
#'     B = 10
#' )
#' out <- tempfile(fileext = ".png")
#' fig_detection_limits(u$frequencies, out, dpi = 100)
#' file.exists(out)
#' @export
fig_detection_limits <- function(
    ufreq,
    outfile,
    dpi = 200,
    colors = fcs_colors()
) {
    if (is.null(ufreq) || !nrow(ufreq) || !"detection" %in% names(ufreq)) {
        log_msg(
            "[fig] no detection limits in the uncertainty table, figure ",
            "skipped"
        )
        return(invisible(NULL))
    }
    d <- qc_pass_rows(ufreq)
    d <- d[!is.na(d$detection), , drop = FALSE]
    if (!nrow(d)) {
        log_msg("[fig] no QC-passing samples, detection limits figure skipped")
        return(invisible(NULL))
    }

    lv <- c("quantified", "detected, below LOQ", "below LOD")
    d$detection <- factor(d$detection, levels = lv)
    m <- as.data.frame(
        table(population = d$population, detection = d$detection),
        stringsAsFactors = FALSE
    )
    names(m)[3] <- "n"
    m$detection <- factor(m$detection, levels = lv)

    # Order populations by how often they are quantifiable, worst at the top, so
    # the populations a reader must not test read first.
    q <- stats::aggregate(n ~ population, m[m$detection == "quantified", ], sum)
    tot <- stats::aggregate(n ~ population, m, sum)
    q <- merge(tot["population"], q, by = "population", all.x = TRUE)
    q$n[is.na(q$n)] <- 0
    m$population <- factor(m$population, levels = q$population[order(-q$n)])

    n_never <- sum(q$n == 0)
    n_pop <- nrow(q)
    n_samp <- length(unique(d$sample_id))

    fig <- ggplot(m, aes(x = n, y = population, fill = detection)) +
        geom_col(
            width = 0.7,
            colour = colors$tile_border %||% "grey20",
            linewidth = 0.2
        ) +
        scale_fill_viridis_d(
            name = NULL,
            option = colors$count_viridis %||% "D",
            direction = -1,
            drop = FALSE
        ) +
        labs(
            title = "Populations with enough events",
            subtitle = paste0(
                "Number of samples with enough events to detect (LOD) or ",
                "quantify (LOQ) the population\n",
                n_never,
                " of ",
                n_pop,
                " population(s) cannot be quantified in any sample; ",
                n_samp,
                " sample(s) passed QC"
            ),
            x = "samples",
            y = NULL
        ) +
        theme_cyto(9, colors = colors) +
        theme(panel.grid.major.y = element_blank())
    safe_ggsave(
        outfile,
        plot = fig,
        width = 8.5,
        height = max(3.5, 0.34 * nlevels(m$population) + 1.8),
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

#' Where each population's uncertainty comes from
#'
#' The contribution of each term, as the median across samples in percentage
#' points. The terms are the markers in the definition of the population and the
#' CD45 parent gate, which sets the denominator of every population.
#'
#' The figure shows which gate to check. If one marker dominates, look at its
#' threshold in gating_qc.png. If the parent term dominates in most populations,
#' check the CD45 gate.
#'
#' @param budget the `budget` element of [run_gate_uncertainty()]
#' @param outfile Path to write the figure to.
#' @param dpi Resolution in dots per inch. Default `200`.
#' @param colors Named list of colours; defaults to the package palette. Default
#'   `fcs_colors()`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2, n_cells = 1000)
#' u <- run_gate_uncertainty(
#'     x$pops,
#'     x$gates,
#'     x$verdicts,
#'     x$panel_of,
#'     x$spec,
#'     B = 10
#' )
#' out <- tempfile(fileext = ".png")
#' fig_uncertainty_budget(u$budget, out, dpi = 100)
#' file.exists(out)
#' @export
fig_uncertainty_budget <- function(
    budget,
    outfile,
    dpi = 200,
    colors = fcs_colors()
) {
    if (is.null(budget) || !nrow(budget)) {
        log_msg("[fig] no uncertainty budget, figure skipped")
        return(invisible(NULL))
    }
    d <- budget[is.finite(budget$u_pct_points), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    m <- stats::aggregate(u_pct_points ~ population + term, d, median)
    tot <- stats::aggregate(u_pct_points ~ population, m, sum)
    m$population <- factor(
        m$population,
        levels = tot$population[order(tot$u_pct_points)]
    )
    terms <- sort(unique(m$term))
    # The parent term last in the stack and in the key, so it reads as the
    # shared component it is rather than as one marker among the others.
    terms <- c(setdiff(terms, "parent_CD45"), intersect("parent_CD45", terms))
    m$term <- factor(m$term, levels = terms)

    fig <- ggplot(m, aes(x = u_pct_points, y = population, fill = term)) +
        geom_col(
            width = 0.7,
            colour = colors$tile_border %||% "grey20",
            linewidth = 0.2
        ) +
        scale_fill_viridis_d(
            name = NULL,
            option = colors$count_viridis %||% "D",
            direction = -1
        ) +
        labs(
            title = "Contribution of each cut to the uncertainty",
            subtitle = paste(
                "Median over the samples, in percentage points.",
                "\nThe contributions are combined as the root of the sum of",
                "squares,",
                "so the total is smaller than the bar"
            ),
            x = "contribution (percentage points)",
            y = NULL
        ) +
        theme_cyto(9, colors = colors) +
        theme(panel.grid.major.y = element_blank())
    safe_ggsave(
        outfile,
        plot = fig,
        width = 9,
        height = max(3.5, 0.34 * nlevels(m$population) + 1.8),
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}
