# Timepoint figures
#
# Samples at d0, d3 and d7 come from the same patients, so they are paired. A
# box plot per timepoint does not show the pairing: two cohorts can have the
# same box plots while every patient rises in one and falls in the other. The
# figures therefore draw one line per patient with the summary of the group
# above it, and read each timepoint against the patient's own baseline.
#
# The figures are descriptive and contain no p-values. Tests for repeated
# measures are in stats_paired_comparison().

#' Per-patient trajectories across timepoints, one panel per population
#'
#' The paired view: each line is one patient followed through their visits, so
#' a consistent within-patient direction is visible even when the cohort spread
#' swamps it. The cohort median is drawn over the lines, not in place of them.
#'
#' @param freq population_frequencies table.
#' @param smap Sample map carrying `timepoint` and `patient_id`.
#' @param outfile Destination PNG.
#' @param value_col Column to plot.
#' @param log_scale Use a log10 y axis. Population sizes span orders of
#'   magnitude, so a fold change is the comparable quantity.
#' @param max_pops Facet cap, largest populations first. `Inf` by default:
#'   every population a specification declares was asked for by name, and a cap
#'   ranked by abundance removes the rarest first, which on a PBMC panel is
#'   exactly the gamma delta and NK compartments. A caller drawing dozens of
#'   unsupervised clusters passes a finite cap.
#' @return invisibly, `outfile`, or `NULL` when there was nothing to draw.
#' @keywords internal
fig_timepoint_trajectories <- function(
    freq,
    smap,
    outfile,
    value_col = "pct_of_cd45_pos",
    log_scale = TRUE,
    max_pops = Inf
) {
    if (is.null(freq) || !nrow(freq) || !value_col %in% names(freq)) {
        return(invisible(NULL))
    }
    if (is.null(smap) || !all(c("timepoint", "patient_id") %in% names(smap))) {
        return(invisible(NULL))
    }

    key <- smap[, c("sample_id", "timepoint", "patient_id")]
    d <- merge(freq, key, by = "sample_id")
    d <- d[
        !is.na(d$timepoint) & nzchar(as.character(d$timepoint)),
        ,
        drop = FALSE
    ]
    d$value <- suppressWarnings(as.numeric(d[[value_col]]))
    d <- d[is.finite(d$value), , drop = FALSE]
    if (log_scale) {
        d <- d[d$value > 0, , drop = FALSE]
    }
    if (!nrow(d) || length(unique(d$timepoint)) < 2L) {
        return(invisible(NULL))
    }

    ord <- names(sort(
        tapply(d$value, d$population, stats::median, na.rm = TRUE),
        decreasing = TRUE
    ))
    keep <- utils::head(ord, max_pops)
    d <- d[d$population %in% keep, , drop = FALSE]
    d$population <- factor(d$population, levels = keep)
    # Timepoints in collection order, not alphabetical. d10 would otherwise sit
    # between d0 and d3.
    d$timepoint <- natural_cluster_factor(d$timepoint)

    med <- stats::aggregate(value ~ population + timepoint, d, stats::median)

    nc <- min(4L, length(keep))
    nr <- ceiling(length(keep) / nc)
    p <- ggplot2::ggplot(d, ggplot2::aes(timepoint, value)) +
        ggplot2::geom_line(
            ggplot2::aes(group = patient_id, colour = patient_id),
            alpha = 0.65,
            linewidth = 0.5
        ) +
        ggplot2::geom_point(
            ggplot2::aes(colour = patient_id),
            size = 1.4,
            alpha = 0.85
        ) +
        # The median of all patients, thin and grey so that the lines of the
        # patients stay in front.
        ggplot2::geom_line(
            data = med,
            ggplot2::aes(group = 1),
            colour = "grey35",
            linewidth = 0.7
        ) +
        ggplot2::geom_point(data = med, colour = "grey35", size = 1.6) +
        ggplot2::facet_wrap(~population, ncol = nc, scales = "free_y") +
        ggplot2::labs(
            title = paste0(
                "Change per patient over the timepoints (",
                value_col,
                ")"
            ),
            subtitle = paste(
                "One line per patient. Grey: median of all patients"
            ),
            caption = paste(
                "No test is shown. Paired tests are written to",
                "paired_comparison_stats.csv with --paired-column.",
                if (log_scale) "Values of 0 cannot be shown on the log axis."
            ),
            x = NULL,
            y = value_col,
            colour = "patient"
        ) +
        theme_cyto() +
        theme_panel_borders()
    if (log_scale) {
        p <- p +
            ggplot2::scale_y_log10(labels = function(x) {
                format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
            })
    }

    safe_ggsave(
        outfile,
        plot = p,
        width = max(9, 2.9 * nc + 1.8),
        height = max(4.5, 2.9 * nr + 1.6),
        dpi = 200,
        limitsize = FALSE
    )
    invisible(outfile)
}

#' One population's two subsets against each other, per timepoint
#'
#' For subsets that divide one compartment, such as Vd1 and Vd2 among
#' gamma-delta T cells or CD4 and CD8 among T cells. Drawn together, a shift
#' between them is visible even when the size of the compartment does not
#' change.
#'
#' @param freq population_frequencies table.
#' @param smap Sample map carrying `timepoint` and `patient_id`.
#' @param outfile Destination PNG.
#' @param pairs List of two-element character vectors naming the subsets.
#' @param value_col Column to plot.
#' @return invisibly, `outfile`, or `NULL` when there was nothing to draw.
#' @keywords internal
fig_subset_balance <- function(
    freq,
    smap,
    outfile,
    pairs = list(
        c("Vd1 T cells", "Vd2 T cells"),
        c("CD4 T cells", "CD8 T cells")
    ),
    value_col = "pct_of_cd45_pos"
) {
    if (is.null(freq) || !nrow(freq) || !value_col %in% names(freq)) {
        return(invisible(NULL))
    }
    if (is.null(smap) || !all(c("timepoint", "patient_id") %in% names(smap))) {
        return(invisible(NULL))
    }
    pairs <- Filter(function(pr) all(pr %in% freq$population), pairs)
    if (!length(pairs)) {
        return(invisible(NULL))
    }

    key <- smap[, c("sample_id", "timepoint", "patient_id")]
    rows <- lapply(pairs, function(pr) {
        f <- freq[
            freq$population %in% pr,
            c("sample_id", "population", value_col)
        ]
        names(f)[3] <- "value"
        w <- stats::reshape(
            f,
            idvar = "sample_id",
            timevar = "population",
            direction = "wide"
        )
        names(w) <- sub("^value[.]", "", names(w))
        if (!all(pr %in% names(w))) {
            return(NULL)
        }
        m <- merge(w, key, by = "sample_id")
        a <- suppressWarnings(as.numeric(m[[pr[1]]]))
        b <- suppressWarnings(as.numeric(m[[pr[2]]]))
        ok <- is.finite(a) & is.finite(b) & a > 0 & b > 0
        if (!any(ok)) {
            return(NULL)
        }
        data.frame(
            pair = paste(pr[1], "vs", pr[2]),
            timepoint = m$timepoint[ok],
            patient_id = m$patient_id[ok],
            ratio = a[ok] / b[ok],
            stringsAsFactors = FALSE
        )
    })
    d <- do.call(rbind, Filter(Negate(is.null), rows))
    if (is.null(d) || !nrow(d)) {
        return(invisible(NULL))
    }
    d$timepoint <- natural_cluster_factor(d$timepoint)

    p <- ggplot2::ggplot(d, ggplot2::aes(timepoint, ratio)) +
        ggplot2::geom_hline(
            yintercept = 1,
            linetype = "dashed",
            linewidth = 0.4
        ) +
        ggplot2::geom_line(
            ggplot2::aes(group = patient_id, colour = patient_id),
            alpha = 0.7,
            linewidth = 0.5
        ) +
        ggplot2::geom_point(ggplot2::aes(colour = patient_id), size = 1.8) +
        ggplot2::facet_wrap(~pair, scales = "free_y") +
        # A ratio is symmetric in logs and badly asymmetric in linear space: 2
        # and 0.5 are the same magnitude of shift in opposite directions, and
        # only a log axis places them the same distance from the dashed line of
        # equality.
        ggplot2::scale_y_log10() +
        ggplot2::labs(
            title = "Ratio of two subsets per timepoint",
            subtitle = paste(
                "Ratio of the two subsets of one compartment, log axis.",
                "Dashed line: equal numbers"
            ),
            x = NULL,
            y = "ratio (log scale)",
            colour = "patient"
        ) +
        theme_cyto() +
        theme_panel_borders()
    safe_ggsave(
        outfile,
        plot = p,
        width = max(8, 4.2 * length(pairs) + 1.5),
        height = 5,
        dpi = 200
    )
    invisible(outfile)
}

#' Every marker's median intensity per population, split by timepoint
#'
#' The state heatmap asks what a population expresses; this asks whether that
#' changed over the admission. Split rather than pooled, because pooling the
#' timepoints is what hides a change that happens in all patients at once.
#' @param mfi population_marker_mfi table (median_asinh per sample x population
#'   x marker).
#' @param smap Sample map carrying `timepoint`.
#' @param outfile Destination PNG.
#' @param max_pops Population cap, largest first. `Inf` by default, for the
#'   reason given in [fig_timepoint_trajectories()].
#' @param scale_label Name of the scale the intensities are on, the run's
#'   `transform$label` ("asinh intensity", "logicle intensity"). Default
#'   `"asinh intensity"`.
#' @return invisibly, `outfile`, or `NULL` when there was nothing to draw.
#' @keywords internal
fig_marker_by_timepoint <- function(
    mfi,
    smap,
    outfile,
    max_pops = Inf,
    scale_label = "asinh intensity"
) {
    if (is.null(mfi) || !nrow(mfi) || !"median_asinh" %in% names(mfi)) {
        return(invisible(NULL))
    }
    if (is.null(smap) || !"timepoint" %in% names(smap)) {
        return(invisible(NULL))
    }
    d <- merge(mfi, smap[, c("sample_id", "timepoint")], by = "sample_id")
    d <- d[
        !is.na(d$timepoint) &
            nzchar(as.character(d$timepoint)) &
            is.finite(d$median_asinh),
        ,
        drop = FALSE
    ]
    if (!nrow(d) || length(unique(d$timepoint)) < 2L) {
        return(invisible(NULL))
    }

    big <- utils::head(
        names(sort(table(d$population), decreasing = TRUE)),
        max_pops
    )
    d <- d[d$population %in% big, , drop = FALSE]
    d$timepoint <- natural_cluster_factor(d$timepoint)
    agg <- stats::aggregate(
        median_asinh ~ population + marker + timepoint,
        d,
        stats::median
    )

    # Number of patients per column. Later visits often have fewer patients than
    # d0. Donors are counted and not acquisitions.
    npt <- stats::aggregate(
        patient_id ~ timepoint,
        unique(merge(
            d[, c("sample_id", "timepoint")],
            smap[, c("sample_id", "patient_id")],
            by = "sample_id"
        )[, c("timepoint", "patient_id")]),
        function(v) length(unique(v))
    )
    names(npt)[2] <- "n"
    lab <- stats::setNames(
        sprintf("%s\nn = %d", npt$timepoint, npt$n),
        as.character(npt$timepoint)
    )

    # Every population, wrapped at eight per row. In a single row fifteen of
    # them made a 28-inch figure; wrapped, each heatmap keeps its width.
    .nc <- min(8L, length(big))
    .nr <- ceiling(length(big) / .nc)
    p <- ggplot2::ggplot(
        agg,
        ggplot2::aes(timepoint, marker, fill = median_asinh)
    ) +
        ggplot2::geom_tile(colour = "white", linewidth = 0.25) +
        ggplot2::scale_x_discrete(labels = function(v) lab[as.character(v)]) +
        ggplot2::facet_wrap(
            ~population,
            ncol = .nc,
            labeller = ggplot2::label_wrap_gen(width = 14)
        ) +
        ggplot2::scale_fill_viridis_c(option = "C") +
        ggplot2::labs(
            title = "Marker intensity per population and timepoint",
            subtitle = "Median of the sample medians at each timepoint",
            x = NULL,
            y = NULL,
            fill = paste0("median\n", scale_label),
            caption = paste0(
                "n = patients sampled at that visit (",
                paste(sprintf("%s: %d", npt$timepoint, npt$n), collapse = "; "),
                ")"
            )
        ) +
        theme_cyto() +
        theme_panel_borders()
    safe_ggsave(
        outfile,
        plot = p,
        width = max(9, 1.7 * .nc + 2.5),
        height = max(5, .nr * (0.22 * length(unique(agg$marker)) + 1.35) + 1.4),
        dpi = 200,
        limitsize = FALSE
    )
    invisible(outfile)
}
