# Drift over calendar time within one group
#
# marker_batch_drift() and threshold_batch_drift.csv compare batches over all
# samples. Where batch and group are confounded, a difference between batches is
# technical and biological at once. Within one group, a trend with the
# acquisition date points to the instrument, the reagents or the handling. This
# is the Levey-Jennings idea applied to samples (Perfetto et al. 2012, Nat
# Protoc).
#
# The reference group is used, because every other group is compared with it. In
# a longitudinal design only the first visit in the order of the sheet is kept,
# since a visit effect would look like a trend, unless the group column is the
# visit itself.
#
# Dates are used and not batches, because batch labels have no order and a slow
# drift would look like many small differences.
#
# Statistics: Spearman's rho for the direction and the Theil-Sen slope per 30
# days for the size, with a percentile bootstrap interval over the samples. The
# slope times the time span divided by the SD of the group compares the drift
# with the spread between donors. The plain SD is used, because the MAD is close
# to zero when most cuts coincide. For a linear trend over evenly spaced dates
# the ratio is at most about 3.5. There is no p-value and no flag, since with
# few controls and many features a test has little power.
#
# Samples of other groups that were acquired after the last sample of the
# reference group lie outside the observed dates. They are counted and named,
# and nothing is extrapolated.

#' Theil-Sen slope
#'
#' The median of the slopes between every pair of points with distinct `x`.
#'
#' @param x,y numeric vectors of equal length
#' @return the slope, or NA when fewer than two distinct `x` exist
#' @keywords internal
theil_sen_slope <- function(x, y) {
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]
    y <- y[ok]
    if (length(unique(x)) < 2L) {
        return(NA_real_)
    }
    ij <- utils::combn(length(x), 2L)
    dx <- x[ij[2, ]] - x[ij[1, ]]
    keep <- dx != 0
    stats::median((y[ij[2, keep]] - y[ij[1, keep]]) / dx[keep])
}

#' Which samples describe drift: the reference group, at its first visit
#'
#' @param ids candidate sample ids (non-control, QC-passing)
#' @param group_of named vector, sample id to group, or NULL
#' @param reference reference group, or NULL
#' @param timepoint_of named vector, sample id to timepoint, or NULL
#' @param group_is_timepoint TRUE when the group column is the timepoint
#' @return list(ids, rule), or list(ids = character(0), rule = reason)
#' @keywords internal
drift_reference_samples <- function(
    ids,
    group_of = NULL,
    reference = NULL,
    timepoint_of = NULL,
    group_is_timepoint = FALSE
) {
    grouped <- !is.null(group_of) &&
        length(unique(stats::na.omit(group_of[ids]))) > 1L
    if (grouped) {
        if (is.null(reference) || !reference %in% group_of[ids]) {
            return(list(
                ids = character(0),
                rule = "groups present but no --reference-group: no group to describe drift in"
            ))
        }
        ids <- ids[!is.na(group_of[ids]) & group_of[ids] == reference]
        rule <- paste0("reference group '", reference, "'")
    } else {
        rule <- "all samples (no groups)"
    }
    if (!group_is_timepoint && !is.null(timepoint_of)) {
        tp <- as.character(timepoint_of[ids])
        lv <- unique(tp[!is.na(tp) & nzchar(tp)])
        if (length(lv) > 1L) {
            first <- unique(as.character(timepoint_of)[
                !is.na(timepoint_of) &
                    as.character(timepoint_of) %in% lv
            ])[1]
            ids <- ids[!is.na(tp) & tp == first]
            rule <- paste0(rule, ", first visit in sheet order ('", first, "')")
        }
    }
    list(ids = ids, rule = rule)
}

#' Drift of cuts, frequencies and intensities with acquisition date, in one
#' group
#'
#' For each feature, over the samples [drift_reference_samples()] selects:
#' Spearman's rho with date, the Theil-Sen slope per 30 days with a percentile
#' bootstrap interval, and the change over the whole span expressed in the
#' feature's SD across those samples. Features are each
#' marker's cut (`thresholds_used.csv`), each population's abundance, and each
#' population x marker median intensity on the analysis scale where the
#' population's median cell count is at least `min_cells`.
#'
#' @param dates named `Date` vector, sample id to acquisition date
#' @param thr thresholds table (sample_id, marker, threshold), or NULL
#' @param freq population frequency table, or NULL
#' @param mfi population x marker intensity table (`median_asinh`), or NULL
#' @param group_of,reference,timepoint_of,group_is_timepoint see
#'   [drift_reference_samples()]
#' @param min_samples,min_dates the least a feature needs before it is described
#' @param min_cells median population size below which its intensities are left
#'   out
#' @param n_boot bootstrap replicates for the slope interval
#' @param seed RNG seed; the global stream is restored on exit
#' @return list(table, samples, outside, rule, date_range); `table` is NULL,
#'   and `reason` says why, when there is too little to describe
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' dates <- setNames(
#'     as.Date("2024-01-01") + 7 * seq_along(x$group_of),
#'     names(x$group_of)
#' )
#' d <- drift_over_time(dates, thr = x$thresholds, n_boot = 99)
#' d$table
#' @export
drift_over_time <- function(
    dates,
    thr = NULL,
    freq = NULL,
    mfi = NULL,
    group_of = NULL,
    reference = NULL,
    timepoint_of = NULL,
    group_is_timepoint = FALSE,
    min_samples = 5L,
    min_dates = 3L,
    min_cells = 50L,
    n_boot = 999L,
    seed = 42L
) {
    none <- function(why) list(table = NULL, reason = why)
    dates <- dates[!is.na(dates)]
    if (length(unique(dates)) < min_dates) {
        return(none(sprintf(
            "fewer than %d distinct acquisition dates",
            min_dates
        )))
    }
    pass_ids <- function(d) {
        if (is.null(d) || !nrow(d)) {
            character(0)
        } else {
            unique(qc_pass_rows(d)$sample_id)
        }
    }
    ids <- intersect(
        names(dates),
        unique(c(pass_ids(thr), pass_ids(freq), pass_ids(mfi)))
    )
    sel <- drift_reference_samples(
        ids,
        group_of,
        reference,
        timepoint_of,
        group_is_timepoint
    )
    ref <- sel$ids
    if (length(ref) < min_samples || length(unique(dates[ref])) < min_dates) {
        return(none(sprintf(
            "%s: %d sample(s) on %d date(s), need %d on %d",
            sel$rule,
            length(ref),
            length(unique(dates[ref])),
            min_samples,
            min_dates
        )))
    }

    local_draws(seed)

    one <- function(type, population, marker, sid, y, units) {
        t <- as.numeric(dates[sid])
        ok <- is.finite(t) & is.finite(y)
        t <- t[ok]
        y <- y[ok]
        if (length(y) < min_samples || length(unique(t)) < min_dates) {
            return(NULL)
        }
        s <- theil_sen_slope(t, y) * 30
        bs <- vapply(
            seq_len(n_boot),
            function(i) {
                k <- sample.int(length(y), replace = TRUE)
                theil_sen_slope(t[k], y[k]) * 30
            },
            numeric(1)
        )
        ci <- stats::quantile(bs, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
        span <- diff(range(t))
        rsd <- stats::sd(y)
        rho <- if (stats::sd(y) > 0) {
            suppressWarnings(stats::cor(t, y, method = "spearman"))
        } else {
            NA_real_
        }
        data.frame(
            feature_type = type,
            population = population,
            marker = marker,
            units = units,
            n_samples = length(y),
            n_dates = length(unique(t)),
            first_date = format(as.Date(min(t), origin = "1970-01-01")),
            last_date = format(as.Date(max(t), origin = "1970-01-01")),
            span_days = span,
            spearman_rho = round(rho, 3),
            slope_per_30d = signif(s, 4),
            slope_ci_low = signif(ci[1], 4),
            slope_ci_high = signif(ci[2], 4),
            interval_excludes_zero = is.finite(ci[1]) &&
                (ci[1] > 0 || ci[2] < 0),
            sd = signif(rsd, 4),
            change_over_span_sd = if (is.finite(rsd) && rsd > 0) {
                round(s * span / 30 / rsd, 2)
            } else {
                NA_real_
            },
            stringsAsFactors = FALSE
        )
    }
    rows <- list()
    if (!is.null(thr) && nrow(thr)) {
        d <- qc_pass_rows(thr)
        d <- d[d$sample_id %in% ref & is.finite(d$threshold), , drop = FALSE]
        for (m in sort(unique(d$marker))) {
            dm <- d[d$marker == m, , drop = FALSE]
            rows[[length(rows) + 1L]] <- one(
                "cut",
                NA_character_,
                m,
                dm$sample_id,
                dm$threshold,
                "analysis scale"
            )
        }
    }
    if (!is.null(freq) && nrow(freq)) {
        am <- abundance_measure(freq)
        d <- qc_pass_rows(freq)
        d <- d[d$sample_id %in% ref, , drop = FALSE]
        for (p in sort(unique(d$population))) {
            dp <- d[d$population == p, , drop = FALSE]
            rows[[length(rows) + 1L]] <- one(
                "abundance",
                p,
                NA_character_,
                dp$sample_id,
                dp[[am$col]],
                am$label
            )
        }
    }
    if (!is.null(mfi) && nrow(mfi) && "median_asinh" %in% names(mfi)) {
        d <- qc_pass_rows(mfi)
        d <- d[d$sample_id %in% ref, , drop = FALSE]
        big <- tapply(d$n_cells, d$population, stats::median)
        for (p in sort(names(big)[big >= min_cells])) {
            for (m in sort(unique(d$marker[d$population == p]))) {
                dp <- d[d$population == p & d$marker == m, , drop = FALSE]
                rows[[length(rows) + 1L]] <- one(
                    "intensity",
                    p,
                    m,
                    dp$sample_id,
                    dp$median_asinh,
                    "median on the analysis scale"
                )
            }
        }
    }
    tab <- do.call(rbind, Filter(Negate(is.null), rows))
    if (is.null(tab) || !nrow(tab)) {
        return(none("no feature had enough samples"))
    }
    tab <- tab[
        order(-abs(tab$change_over_span_sd), tab$feature_type),
        ,
        drop = FALSE
    ]
    rownames(tab) <- NULL

    # Samples of other groups acquired outside the dates the trend was seen
    # over.
    rng <- range(dates[ref])
    oth <- setdiff(intersect(ids, names(dates)), ref)
    if (!is.null(group_of)) {
        oth <- oth[!is.na(group_of[oth])]
    }
    outside <- oth[dates[oth] < rng[1] | dates[oth] > rng[2]]
    out_df <- data.frame(
        sample_id = outside,
        group = if (is.null(group_of)) {
            rep(NA_character_, length(outside))
        } else {
            unname(group_of[outside])
        },
        acquisition_date = format(dates[outside]),
        stringsAsFactors = FALSE
    )
    list(
        table = tab,
        samples = ref,
        outside = out_df,
        rule = sel$rule,
        date_range = format(rng)
    )
}

#' Levey-Jennings view of each marker's cut against acquisition date
#'
#' The reference samples [drift_over_time()] used, as filled points, with their
#' mean and mean +/- 2 SD (a Levey-Jennings chart); every other sample as an
#' open point, so a
#' group acquired outside the reference dates is visible as such.
#'
#' @param thr thresholds table
#' @param dates named `Date` vector
#' @param ref sample ids the trend was described on
#' @param outfile path of the PNG
#' @param stats the `table` from [drift_over_time()], for the facet labels
#' @param rule the selection rule, for the subtitle
#' @param y_label axis label
#' @param dpi resolution
#' @param colors palette from [fcs_colors()]
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @keywords internal
fig_drift_over_time <- function(
    thr,
    dates,
    ref,
    outfile,
    stats = NULL,
    rule = "",
    y_label = "cut (analysis scale)",
    dpi = 200,
    colors = fcs_colors()
) {
    d <- qc_pass_rows(thr)
    d <- d[
        is.finite(d$threshold) & d$sample_id %in% names(dates),
        ,
        drop = FALSE
    ]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    d$date <- dates[d$sample_id]
    d$role <- ifelse(d$sample_id %in% ref, "reference", "other")
    d <- d[
        d$marker %in% unique(d$marker[d$role == "reference"]),
        ,
        drop = FALSE
    ]
    lab <- d$marker
    if (!is.null(stats)) {
        cs <- stats[stats$feature_type == "cut", , drop = FALSE]
        lab <- vapply(
            d$marker,
            function(m) {
                r <- cs[cs$marker == m, , drop = FALSE]
                if (!nrow(r)) {
                    return(m)
                }
                sprintf(
                    "%s  (rho %.2f, %+.2f SD)",
                    m,
                    r$spearman_rho[1],
                    r$change_over_span_sd[1]
                )
            },
            character(1)
        )
    }
    d$facet <- lab
    band <- do.call(
        rbind,
        lapply(
            split(d[d$role == "reference", ], d$facet[d$role == "reference"]),
            function(x) {
                data.frame(
                    facet = x$facet[1],
                    med = mean(x$threshold),
                    rsd = stats::sd(x$threshold)
                )
            }
        )
    )
    fig <- ggplot(d, aes(date, threshold)) +
        geom_hline(
            data = band,
            aes(yintercept = med),
            colour = colors$bracket,
            linewidth = 0.3
        ) +
        geom_hline(
            data = band,
            aes(yintercept = med + 2 * rsd),
            colour = colors$bracket,
            linewidth = 0.25,
            linetype = "dashed"
        ) +
        geom_hline(
            data = band,
            aes(yintercept = med - 2 * rsd),
            colour = colors$bracket,
            linewidth = 0.25,
            linetype = "dashed"
        ) +
        geom_point(aes(shape = role), size = 1.3, colour = colors$bracket) +
        scale_shape_manual(values = c(reference = 16, other = 1), name = NULL) +
        facet_wrap(~facet, scales = "free_y") +
        labs(
            x = "acquisition date",
            y = y_label,
            title = "Cuts by acquisition date",
            subtitle = paste0(
                "Filled points: ",
                rule,
                ". Line: their mean; dashed: +/- 2 SD. ",
                "Open points: all other samples"
            ),
            caption = paste(
                "A trend in the filled points comes from the instrument, the",
                "reagents or the sample handling. Open points outside the",
                "dates of the filled points cannot be compared with them."
            )
        ) +
        theme_cyto(colors = colors) +
        theme(
            strip.text = element_text(size = 7, face = "bold"),
            axis.text.x = element_text(size = 6, angle = 30, hjust = 1),
            plot.caption = element_text(
                size = 7,
                hjust = 0,
                colour = colors$caption_text
            )
        )
    nf <- length(unique(d$facet))
    nc <- max(1L, ceiling(sqrt(nf * 1.4)))
    nr <- ceiling(nf / nc)
    safe_ggsave(
        outfile,
        plot = fig,
        width = 1.9 * nc + 1.2,
        height = 1.6 * nr + 1.8,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}
