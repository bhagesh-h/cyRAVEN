# Between-group abundance comparison

#' Choose the abundance measure for the group tests
#'
#' The frequency table holds three measures:
#'
#' * `count`, the number of events. It depends on the acquisition time and on
#'   `--max-events-per-file` and cannot be compared between samples.
#' * `pct_of_cd45_pos`, the share of CD45+ cells. It can be compared, but the
#'   shares sum to 100%, so an increase of one population lowers the others.
#' * `cells_per_ul`, the concentration. It is independent for each population
#'   and needs `wbc_per_ul`.
#'
#' The concentration is used where it is available, the share otherwise. The
#' axis label and the note on compositional data are returned with the choice.
#' @param freq Population frequency table, one row per sample x population.
#' @param prefer Preferred choice; auto picks the best available. Default
#'   `c("auto", "absolute", "frequency")`.
#' @return a list: `col` (the column of `freq` to use), `label` (its axis
#'   label), `absolute` (`TRUE` for cells per microlitre) and `caveat` (a
#'   sentence to print with the figure, or `NULL`).
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' abundance_measure(x$freq)
#' @export
abundance_measure <- function(
    freq,
    prefer = c("auto", "absolute", "frequency")
) {
    prefer <- match.arg(prefer)
    freq_m <- list(
        col = "pct_of_cd45_pos",
        label = "% of CD45+",
        absolute = FALSE,
        caveat = paste(
            "Percentages depend on each other: one population can",
            "fall only because another one rises."
        )
    )
    abs_ok <- "cells_per_ul" %in%
        names(freq) &&
        any(is.finite(freq$cells_per_ul))
    if (prefer == "frequency") {
        return(freq_m)
    }
    if (abs_ok) {
        return(list(
            col = "cells_per_ul",
            label = "cells / \u00b5L",
            absolute = TRUE,
            caveat = NULL
        ))
    }
    if (prefer == "absolute") {
        freq_m$caveat <- paste(
            freq_m$caveat,
            "Absolute concentrations were requested",
            "but wbc_per_ul is absent from the patient table, so",
            "frequencies are shown instead."
        )
    }
    freq_m
}

#' One value per donor and group
#'
#' Repeated samples of one donor are not independent observations: testing them
#' as if they were inflates n and gives too many small p-values
#' (pseudoreplication; Lazic 2010, BMC Neurosci 11:5,
#' https://doi.org/10.1186/1471-2202-11-5). With no true difference, three
#' donors per group with seven visits each gave p < 0.05 in 34 to 45% of
#' simulated rank-sum tests (half and four fifths of the variance between
#' donors). Where a donor has several samples in one group,
#' the samples are therefore reduced to one row per donor, group and
#' population before a between-group test: the median of every measured column,
#' as the clinical associations already do, and the sum of the event counts,
#' which the count models need.
#'
#' A donor with samples in different groups keeps one row in each; that design
#' needs a paired test (`--paired-column`). Without repeats inside a group the
#' table is returned unchanged.
#' @param d table with `sample_id` and one row per sample and key.
#' @param group_of named vector, sample id to group.
#' @param donor_of named vector, sample id to donor, or NULL. A sample without
#'   a donor counts as its own.
#' @param min_cells rows with fewer `n_cells` are left out before the median,
#'   where the table has that column and is reduced.
#' @return `d`, or the reduced table with the column `n_samples`, the samples
#'   behind each row.
#' @keywords internal
donor_level <- function(d, group_of, donor_of = NULL, min_cells = 0L) {
    if (is.null(d) || !nrow(d) || is.null(donor_of) || is.null(group_of)) {
        return(d)
    }
    p <- qc_pass_rows(d)
    sid <- as.character(p$sample_id)
    grp <- as.character(unname(group_of[sid]))
    p <- p[!is.na(grp), , drop = FALSE]
    sid <- sid[!is.na(grp)]
    grp <- grp[!is.na(grp)]
    if (!nrow(p)) {
        return(d)
    }
    don <- as.character(unname(donor_of[sid]))
    own <- is.na(don) | !nzchar(don)
    don[own] <- paste0("sample ", sid[own])
    # A donor measured with two panels has one sample in each, not a repeat.
    pan <- if ("panel" %in% names(p)) as.character(p$panel) else ""
    unit <- paste(don, grp, pan, sep = "\r")
    if (!anyDuplicated(unique(data.frame(sid, unit))$unit)) {
        return(d)
    }
    if (min_cells > 0L && "n_cells" %in% names(p)) {
        ok <- is.finite(p$n_cells) & p$n_cells >= min_cells
        p <- p[ok, , drop = FALSE]
        sid <- sid[ok]
        unit <- unit[ok]
        if (!nrow(p)) return(d)
    }
    keys <- intersect(
        c("population", "marker", "block", "ratio", "cluster"),
        names(p)
    )
    k <- do.call(
        paste,
        c(
            list(unit),
            lapply(keys, function(z) as.character(p[[z]])),
            sep = "\r"
        )
    )
    first <- match(unique(k), k)
    out <- p[first, , drop = FALSE]
    f <- factor(k, levels = unique(k))
    for (nm in setdiff(names(p)[vapply(p, is.numeric, logical(1))], keys)) {
        fun <- if (nm %in% c("count", "n_parent_events")) {
            function(v) sum(v, na.rm = TRUE)
        } else {
            function(v) {
                if (any(is.finite(v))) {
                    stats::median(v[is.finite(v)])
                } else {
                    NA_real_
                }
            }
        }
        out[[nm]] <- unname(vapply(
            split(p[[nm]], f),
            function(v) as.numeric(fun(v)),
            numeric(1)
        ))
    }
    # one name per donor, group and panel, so that a test which joins by sample
    # finds one
    out$sample_id <- sid[match(unit[first], unit)]
    out$n_samples <- as.integer(table(f))
    rownames(out) <- NULL
    out
}

#' The donor of each sample, from the sample map
#' @param smap sample map, or NULL.
#' @return named vector, sample id to `patient_id`, or NULL without that column.
#' @keywords internal
donors_of <- function(smap) {
    if (is.null(smap) || !all(c("sample_id", "patient_id") %in% names(smap))) {
        return(NULL)
    }
    stats::setNames(as.character(smap$patient_id), as.character(smap$sample_id))
}

#' Test each population's abundance between groups
#'
#' For every population, compares each group with the reference group. With
#' three or more groups an omnibus test is reported as well.
#'
#' Rank tests are used because the groups are small and cell abundances are
#' skewed, with outliers. The p-value of the Wilcoxon rank-sum test is exact,
#' also with ties (see [rank_sum_p()]). The Kruskal-Wallis p-value comes from
#' rank permutations when a group has fewer than five donors, and from the
#' chi-squared distribution otherwise (`kruskal_p()`).
#'
#' Raw p-values and p-values adjusted by the method of Benjamini and Hochberg
#' are both written. With 24 tests and no true difference, 1.2 raw p-values
#' below 0.05 are expected, and the chance of at least one is 71% if the tests
#' are independent.
#'
#' @param freq population_frequencies table
#' @param group_of named character vector sample_id -> group label
#' @param reference the group all others are compared against (e.g. controls)
#' @param min_n minimum values per group for a test to be attempted: one per
#'   sample, or one per donor when `freq` went through [donor_level()]
#' @param value_col override the abundance measure: test this column instead
#'   of pct_of_cd45_pos/cells_per_ul. Used for tables shaped like `freq`
#'   (sample_id, population, ...) but carrying a different quantity, e.g.
#'   functional-marker pct_positive or a derived population ratio.
#' @param measure Which abundance measure to use. Default `"auto"`.
#' @return data.frame, one row per population x comparison. `n_reference` and
#'   `n_comparison` are the values tested; `n_samples_reference` and
#'   `n_samples_comparison` the samples behind them, larger where repeated
#'   samples of a donor were reduced to one value.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' s <- stats_group_comparison(x$freq, x$group_of, reference = "control")
#' s[, c(
#'     "population",
#'     "median_reference",
#'     "median_comparison",
#'     "p_value",
#'     "p_adj_BH"
#' )]
#' @export
stats_group_comparison <- function(
    freq,
    group_of,
    reference = NULL,
    min_n = 3L,
    measure = "auto",
    value_col = NULL
) {
    meas <- if (!is.null(value_col)) {
        list(col = value_col)
    } else {
        abundance_measure(freq, measure)
    }
    d <- freq[!is.na(freq[[meas$col]]), , drop = FALSE]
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
    if (is.null(reference) || !reference %in% groups) {
        reference <- groups[1]
    }
    others <- setdiff(groups, reference)

    rows <- list()
    for (pop in sort(unique(d$population))) {
        dp <- d[d$population == pop, , drop = FALSE]
        vals <- split(dp[[meas$col]], dp$group)
        # samples behind the values: more than the values after donor_level()
        n_smp <- function(g) {
            i <- dp$group == g
            if ("n_samples" %in% names(dp)) {
                as.integer(sum(dp$n_samples[i]))
            } else {
                sum(i)
            }
        }
        n_by <- vapply(
            groups,
            function(g) length(vals[[g]] %||% numeric(0)),
            integer(1)
        )
        # Omnibus first, so a reader can see whether any group differs before
        # reading the pairwise columns.
        p_omni <- NA_real_
        if (length(groups) > 2L && all(n_by >= min_n)) {
            kw <- try(kruskal_p(dp[[meas$col]], dp$group), silent = TRUE)
            if (!inherits(kw, "try-error")) p_omni <- kw$p.value
        }
        for (g in others) {
            a <- vals[[reference]]
            b <- vals[[g]]
            if (
                is.null(a) ||
                    is.null(b) ||
                    length(a) < min_n ||
                    length(b) < min_n
            ) {
                next
            }
            # Exact, ties included: see R/rank-tests.R for why not exact =
            # FALSE.
            p <- rank_sum_p(a, b)
            # Report the effect on the scale the reader sees, plus a scale-free
            # version. Cliff's delta (rank-biserial) is bounded \code{[-1, 1]}
            # and is interpretable at small n where a ratio of means is
            # dominated by single outliers.
            cliff <- if (length(a) && length(b)) {
                mean(outer(b, a, ">")) - mean(outer(b, a, "<"))
            } else {
                NA_real_
            }
            # Its 95% interval, stratified by group: an effect at five per group
            # without an interval is not interpretable.
            ci_d <- cliff_delta_ci(a, b)
            rows[[length(rows) + 1L]] <- data.frame(
                population = pop,
                measure = meas$col,
                reference_group = reference,
                comparison_group = g,
                n_reference = length(a),
                n_comparison = length(b),
                n_samples_reference = n_smp(reference),
                n_samples_comparison = n_smp(g),
                median_reference = median(a),
                median_comparison = median(b),
                mean_reference = mean(a),
                mean_comparison = mean(b),
                sd_reference = stats::sd(a),
                sd_comparison = stats::sd(b),
                fold_change = if (median(a) > 0) {
                    median(b) / median(a)
                } else {
                    NA_real_
                },
                cliffs_delta = round(cliff, 3),
                cliffs_delta_ci_low = round(ci_d[1], 3),
                cliffs_delta_ci_high = round(ci_d[2], 3),
                test = "Wilcoxon rank-sum",
                p_value = p,
                p_omnibus_kruskal = p_omni,
                stringsAsFactors = FALSE
            )
        }
    }
    if (!length(rows)) {
        return(NULL)
    }
    out <- do.call(rbind, rows)
    # FDR across all tests in the family, which is every population x group
    # comparison in this figure, the family a reader scans when hunting for a
    # hit.
    out$p_adj_BH <- stats::p.adjust(out$p_value, method = "BH")
    out$significant_raw <- !is.na(out$p_value) & out$p_value < 0.05
    out$significant_BH <- !is.na(out$p_adj_BH) & out$p_adj_BH < 0.05
    out[order(out$p_value), ]
}

#' Format a p-value the way these figures conventionally annotate them
#' @param p The p.
#' @param style The style. Default `c("stars_and_trend", "stars", "numeric")`.
#' @return one string, or `NA` when nothing is to be written.
#' @keywords internal
p_annotation <- function(p, style = c("stars_and_trend", "stars", "numeric")) {
    style <- match.arg(style)
    if (!is.finite(p)) {
        return(NA_character_)
    }
    if (style == "numeric") {
        return(sprintf("p: %.4f", p))
    }
    stars <- if (p < 0.0001) {
        "****"
    } else if (p < 0.001) {
        "***"
    } else if (p < 0.01) {
        "**"
    } else if (p < 0.05) {
        "*"
    } else {
        NA_character_
    }
    if (!is.na(stars)) {
        return(stars)
    }
    # Trends are printed as a number and not as "ns", because a p-value of 0.06
    # is of interest in groups of this size.
    if (style == "stars_and_trend" && p < 0.10) {
        return(sprintf("p: %.4f", p))
    }
    NA_character_
}

#' Grouped abundance figure: one panel per population, bar + SD + every sample
#'
#' The mean as a bar, the SD as whiskers, one point per sample, and brackets
#' with the tests of each group against the reference group. The panels are
#' lettered. In small groups the points show whether a difference rests on one
#' outlier.
#'
#' @param freq population_frequencies table
#' @param group_of named vector sample_id -> group
#' @param stats output of stats_group_comparison(); NULL to skip brackets
#' @param p_source "raw" or "BH", which p-value the brackets display
#' @param value_col,value_label,value_caveat override the abundance measure
#'   with an arbitrary numeric column of `freq` (must still be one row per
#'   sample_id x population). Used to draw the same bar/median/whisker/points
#'   layout, with the same Wilcoxon-bracket machinery, for tables that share
#'   `freq`'s shape but not its meaning, functional-marker positivity, or a
#'   derived population ratio.
#' @param title_noun the figure title's subject, e.g. "Population abundance"
#'   or "Functional marker positivity"; " by group" is appended automatically
#'   when 2+ groups are plotted.
#' @param group_noun what the x-axis groups are, completing the title as
#'   "<title_noun> by <group_noun>". `"group"` by default.
#' @param outfile Path to write the figure to.
#' @param reference The group every other group is compared against.
#' @param measure Which abundance measure to use. Default `"auto"`.
#' @param ncol Number of panel columns; NULL computes one that keeps the canvas
#'   roughly square. Default `3L`.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `300`.
#' @param panel_order `"abundance"` orders panels common to rare; `"name"`
#'   groups them by the part of the panel name before the first comma, the cell
#'   type, for callers that name panels `"<population>, <marker>"`, and orders
#'   by abundance within each group. Default `"abundance"`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' s <- stats_group_comparison(x$freq, x$group_of, reference = "control")
#' out <- tempfile(fileext = ".png")
#' fig_group_comparison(
#'     x$freq,
#'     out,
#'     x$group_of,
#'     stats = s,
#'     reference = "control",
#'     dpi = 100
#' )
#' file.exists(out)
#' @export
fig_group_comparison <- function(
    freq,
    outfile,
    group_of,
    stats = NULL,
    reference = NULL,
    p_source = c("raw", "BH"),
    measure = "auto",
    ncol = 3L,
    panel_label = "",
    dpi = 300,
    value_col = NULL,
    value_label = NULL,
    value_caveat = NULL,
    title_noun = "Population abundance",
    group_noun = "group",
    panel_order = c("abundance", "name"),
    colors = fcs_colors()
) {
    p_source <- match.arg(p_source)
    panel_order <- match.arg(panel_order)
    meas <- if (!is.null(value_col)) {
        list(
            col = value_col,
            label = value_label %||% value_col,
            absolute = FALSE,
            caveat = value_caveat
        )
    } else {
        abundance_measure(freq, measure)
    }
    n_ctrl <- if ("is_control" %in% names(freq)) {
        length(unique(freq$sample_id[freq$is_control]))
    } else {
        0L
    }
    d <- freq[!is.na(freq[[meas$col]]), , drop = FALSE]
    d <- qc_pass_rows(d)
    d$group <- unname(group_of[d$sample_id])
    d <- d[!is.na(d$group), , drop = FALSE]
    if (!nrow(d)) {
        log_msg("[fig] no grouped samples, group comparison skipped")
        return(invisible(NULL))
    }
    groups <- sort(unique(d$group))
    # A single group is a valid layout. It is used for the overview of the
    # frequencies.
    if (length(groups) < 2L) {
        stats <- NULL
    }
    if (is.null(reference) || !reference %in% groups) {
        reference <- groups[1]
    }
    # Reference group first on the x-axis, so every bracket reads left-to-right.
    glev <- c(reference, setdiff(groups, reference))
    d$group <- factor(d$group, levels = glev)

    # Reference group unfilled (white), others take hues. Matches the convention
    # in this literature and keeps the reference visually neutral.
    fills <- if (length(glev) == 1L) {
        setNames(colors$reference_fill, glev)
    } else {
        # Pass the reference this figure actually resolved, not the global
        # default. population_colours() only reaches the separated
        # study palette when the reference is one of the levels, and the
        # global default is whatever some earlier call left set, so the
        # same cohort could come out green/red/purple in one run and
        # red/orange/yellow in another, purely on call order.
        population_colours(glev, reference = reference, colors = colors)
    }
    # One group needs no key, it would label a single bar with what the title
    # already says, and a full-width bar reads as a filled panel rather than a
    # bar.
    show_key <- length(glev) > 1L
    bar_w <- if (length(glev) == 1L) 0.30 else 0.62

    # Order panels by overall abundance so the eye moves from common to rare
    # populations rather than alphabetically.
    ord <- stats::aggregate(
        stats::reformulate("population", meas$col),
        d,
        median
    )
    pops <- if (identical(panel_order, "name")) {
        # Grouped by cell type, for panel names of the form "<population>,
        # <marker>". The name is divided at the first comma, so the markers of a
        # cell type stay together. Within a cell type they are ordered by
        # abundance.
        order(sub(",.*$", "", ord$population), -ord[[meas$col]])
    } else {
        order(-ord[[meas$col]])
    }
    pops <- ord$population[pops]

    # ncol = 3 reads well at the population counts this was developed against.
    # fig_functional_markers() can hand this population x marker panels, a
    # full marker panel across several functional blocks easily passes 100,
    # and a fixed 3-wide column would turn that into a page many yards tall.
    # Only auto-widen when the caller left ncol at its default: an explicit
    # ncol is a deliberate choice and stays honoured.
    if (missing(ncol) && length(pops) > 30L) {
        ncol <- ceiling(sqrt(length(pops) * 1.6))
    }

    panels <- list()
    for (i in seq_along(pops)) {
        pop <- pops[i]
        # The panel key is the y-axis title, and a y-axis title is ROTATED, so
        # the space it has is the panel's HEIGHT, not its width. A population
        # name like "CD4 T cells" fits; the key fig_functional_markers()
        # supplies does not, "Homing receptors on T cells: CD8 T cells, CXCR3"
        # is 47 characters and overflowed into the neighbouring panel, landing
        # on its axis numbers and its tag letter. Wrapping trades length for
        # lines, which the panel has room for.
        ylab_wrapped <- wrap_axis_title(pop)
        ylab_lines <- length(strsplit(ylab_wrapped, "\n", fixed = TRUE)[[1]])
        dp <- d[d$population == pop, , drop = FALSE]
        smry <- do.call(
            rbind,
            lapply(glev, function(g) {
                v <- dp[[meas$col]][dp$group == g]
                if (!length(v)) {
                    return(NULL)
                }
                data.frame(
                    group = g,
                    mean = mean(v),
                    sd = stats::sd(v),
                    median = stats::median(v),
                    n = length(v),
                    stringsAsFactors = FALSE
                )
            })
        )
        if (is.null(smry)) {
            next
        }
        smry$group <- factor(smry$group, levels = glev)
        smry$sd[is.na(smry$sd)] <- 0
        ymax <- max(c(dp[[meas$col]], smry$mean + smry$sd), na.rm = TRUE)
        if (!is.finite(ymax) || ymax <= 0) {
            ymax <- 1
        }

        # Brackets: reference vs each other group, only where an annotation
        # exists.
        ann <- NULL
        if (!is.null(stats)) {
            st <- stats[stats$population == pop, , drop = FALSE]
            if (nrow(st)) {
                pv <- if (p_source == "BH") st$p_adj_BH else st$p_value
                lab <- vapply(pv, p_annotation, character(1))
                keep <- which(!is.na(lab))
                if (length(keep)) {
                    ann <- data.frame(
                        x1 = 1L,
                        x2 = match(st$comparison_group[keep], glev),
                        label = lab[keep],
                        stringsAsFactors = FALSE
                    )
                    # Stack brackets so multiple comparisons cannot collide
                    # (section 9.1).
                    ann <- ann[order(ann$x2), , drop = FALSE]
                    ann$y <- ymax * (1.10 + 0.13 * (seq_len(nrow(ann)) - 1L))
                }
            }
        }
        headroom <- if (!is.null(ann)) max(ann$y) * 1.10 else ymax * 1.06

        g <- ggplot(smry, aes(group, mean)) +
            geom_col(
                aes(fill = group),
                colour = colors$bar_outline,
                width = bar_w,
                linewidth = 0.35
            ) +
            geom_errorbar(
                aes(ymin = pmax(0, mean - sd), ymax = mean + sd),
                width = 0.20,
                linewidth = 0.35,
                colour = colors$bar_outline
            ) +
            # Median as a rule that OVERHANGS the bar on both sides. The bar
            # height is the mean, so mean and median are both readable off one
            # panel and their divergence, the signature of a skewed population,
            # or of one outlier dragging the mean, is visible directly instead
            # of having to be inferred. The overhang, not a colour, is what
            # distinguishes it: a hue would risk colliding with a group fill and
            # would vanish under colour-vision deficiency, whereas the geometry
            # reads at any n of groups (section 4.5).
            geom_segment(
                aes(
                    x = as.integer(group) - bar_w * 0.65,
                    xend = as.integer(group) + bar_w * 0.65,
                    y = median,
                    yend = median
                ),
                linewidth = 0.7,
                colour = colors$bracket
            ) +
            # Raw samples on top of the summary; jittered only horizontally so
            # no point's vertical position, its actual value, is distorted.
            geom_point(
                data = dp,
                aes(group, .data[[meas$col]]),
                position = position_jitter(width = 0.13, height = 0),
                size = 1.15,
                colour = colors$bracket,
                inherit.aes = FALSE
            ) +
            scale_fill_manual(values = fills, name = NULL, drop = FALSE) +
            scale_y_continuous(
                labels = sci_labels,
                expand = expansion(mult = c(0, 0.02)),
                limits = c(0, headroom)
            ) +
            labs(x = NULL, y = ylab_wrapped) +
            theme_cyto(colors = colors) +
            theme(
                axis.text.x = element_blank(),
                axis.ticks.x = element_blank(),
                legend.position = "none",
                axis.title.y = element_text(
                    size = 7.5,
                    lineheight = 0.95,
                    margin = margin(r = 3)
                ),
                # A rotated title grows LEFTWARD into whatever sits beside it,
                # so each extra wrapped line needs its own strip of left margin
                # or the text lands on the neighbouring panel's axis numbers and
                # tag.
                plot.margin = margin(2, 5, 2, 2 + 7 * (ylab_lines - 1L))
            )
        if (!is.null(ann)) {
            for (r in seq_len(nrow(ann))) {
                yy <- ann$y[r]
                tick <- ymax * 0.030
                g <- g +
                    annotate(
                        "segment",
                        x = ann$x1[r],
                        xend = ann$x2[r],
                        y = yy,
                        yend = yy,
                        linewidth = 0.3,
                        colour = colors$bracket
                    ) +
                    annotate(
                        "segment",
                        x = ann$x1[r],
                        xend = ann$x1[r],
                        y = yy - tick,
                        yend = yy,
                        linewidth = 0.3,
                        colour = colors$bracket
                    ) +
                    annotate(
                        "segment",
                        x = ann$x2[r],
                        xend = ann$x2[r],
                        y = yy - tick,
                        yend = yy,
                        linewidth = 0.3,
                        colour = colors$bracket
                    ) +
                    annotate(
                        "text",
                        x = (ann$x1[r] + ann$x2[r]) / 2,
                        y = yy + tick * 0.6,
                        label = ann$label[r],
                        size = 2.35,
                        vjust = 0,
                        colour = colors$bracket
                    )
            }
        }
        panels[[length(panels) + 1L]] <- g
    }
    if (!length(panels)) {
        return(invisible(NULL))
    }

    # One shared legend for the whole figure. patchwork collects it from the
    # panels, so it matches the fills that are drawn.
    if (show_key) {
        # On the right, at the top. By default patchwork centres the guide
        # vertically, which puts it far from the first row in a tall figure.
        panels[[1]] <- panels[[1]] +
            theme(
                legend.position = "right",
                legend.justification = "top",
                legend.direction = "vertical",
                legend.key.size = unit(9, "pt"),
                legend.margin = margin(b = 2),
                legend.text = element_text(size = 7)
            )
    }

    nr <- ceiling(length(panels) / ncol)
    fig <- patchwork::wrap_plots(panels, ncol = ncol, guides = "collect") +
        patchwork::plot_annotation(
            tag_levels = "A",
            title = paste0(
                if (length(glev) > 1L) {
                    paste0(title_noun, " by ", group_noun)
                } else {
                    title_noun
                },
                if (nzchar(panel_label)) paste0(", ", panel_label) else ""
            ),
            # The subtitle states the measure and what every mark means, because
            # a bar chart with points is ambiguous otherwise: bar height could
            # be mean, median or sum, and whiskers could be SD, SEM or CI
            # (section 1.3, section 3.2).
            subtitle = paste0(
                meas$label,
                ". Bar: mean; black line: median; whiskers: SD; ",
                "points: samples",
                if (!is.null(stats)) {
                    paste0(
                        ". Brackets: Wilcoxon test against ",
                        reference,
                        if (p_source == "BH") {
                            " (BH-adjusted)"
                        } else {
                            " (not adjusted)"
                        },
                        if (
                            any(
                                (stats$n_samples_reference %||% 0L) >
                                    stats$n_reference |
                                    (stats$n_samples_comparison %||% 0L) >
                                        stats$n_comparison
                            )
                        ) {
                            ", one value per donor"
                        } else {
                            ""
                        }
                    )
                } else {
                    ""
                },
                if (n_ctrl > 0) {
                    sprintf(
                        ". %d unstained control%s left out",
                        n_ctrl,
                        if (n_ctrl > 1) "s" else ""
                    )
                } else {
                    ""
                },
                if (!is.null(meas$caveat)) paste0("\n", meas$caveat) else ""
            ),
            # Each line of the caption is wrapped to the width of the figure,
            # because ggplot2 cuts off a line that is too long.
            caption = local({
                cap_w <- max(60L, floor((2.75 * ncol + 0.6) * 16))
                ln <- c(
                    sprintf(
                        "n = %s samples.",
                        paste(
                            sprintf(
                                "%s: %d",
                                glev,
                                vapply(
                                    glev,
                                    function(g) {
                                        length(unique(d$sample_id[
                                            d$group == g
                                        ]))
                                    },
                                    integer(1)
                                )
                            ),
                            collapse = ", "
                        )
                    ),
                    if (length(glev) > 1L) {
                        paste0(
                            "Bars left to right: ",
                            paste(glev, collapse = ", "),
                            "."
                        )
                    } else {
                        NULL
                    },
                    if (!is.null(stats)) {
                        "* p<0.05   ** p<0.01   *** p<0.001   **** p<0.0001;   0.05 <= p < 0.10 printed as an exact value."
                    } else {
                        NULL
                    }
                )
                paste(
                    unlist(lapply(ln, strwrap, width = cap_w)),
                    collapse = "\n"
                )
            }),
            # legend.position is set here and not only on panels[[1]].
            # `guides = "collect"` draws the guide against the composition, so
            # the setting of a panel no longer applies.
            theme = ggplot2::theme(
                plot.title = element_text(size = 11, face = "bold"),
                plot.subtitle = element_text(size = 8, lineheight = 1.15),
                legend.position = "right",
                legend.justification = "top",
                legend.direction = "vertical",
                legend.margin = margin(b = 2),
                legend.key.size = unit(9, "pt"),
                legend.text = element_text(size = 7),
                plot.caption = element_text(
                    size = 7,
                    hjust = 0,
                    colour = colors$caption_text
                )
            )
        ) &
        ggplot2::theme(plot.tag = element_text(size = 10, face = "bold"))
    safe_ggsave(
        outfile,
        plot = fig,
        width = 2.75 * ncol + 0.6,
        height = 2.15 * nr + 1.1,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg(
        "[fig] wrote ",
        outfile,
        " (",
        length(panels),
        " populations, ",
        length(glev),
        " groups, y = ",
        meas$col,
        ")"
    )
    invisible(fig)
}

#' Wrap a panel's axis title so a long key does not overrun its neighbour
#'
#' The panel key is the title of the y-axis and is rotated, so its length is
#' limited by the height of the panel. The keys of [fig_functional_markers()]
#' ("block: population, marker") can be longer than that.
#'
#' The number of lines is chosen first and the text is then divided into lines
#' of similar length.
#'
#' @param x Character scalar, the title to wrap.
#' @param width Target characters per line before wrapping starts.
#' @param max_lines Ceiling on line count. Beyond this the lines get longer
#'   rather than more numerous, because a title taller than the panel is wide is
#'   worse than a slightly long one.
#' @return `x` with newlines inserted, unchanged when it already fits.
#' @keywords internal
wrap_axis_title <- function(x, width = 30L, max_lines = 3L) {
    x <- as.character(x)
    if (length(x) != 1L || is.na(x) || !nzchar(x)) {
        return(x)
    }
    if (nchar(x) <= width) {
        return(x)
    }
    n <- min(max_lines, ceiling(nchar(x) / width))
    w <- max(width, ceiling(nchar(x) / n))
    paste(strwrap(x, width = w), collapse = "\n")
}

#' Axis labels in the 1x10^7 form
#'
#' Cell concentrations range from 10^3 to 10^7, and full numerals would make the
#' axis too wide. Returns an expression vector, so that the exponent is drawn as
#' a superscript.
#' @param x A vector of values.
#' @return an expression vector, one label per value.
#' @keywords internal
sci_labels <- function(x) {
    txt <- vapply(
        x,
        function(v) {
            if (!is.finite(v)) {
                return("")
            }
            if (v == 0) {
                return("0")
            }
            if (abs(v) < 1000 && abs(v) >= 0.01) {
                return(format(v, trim = TRUE, drop0trailing = TRUE))
            }
            e <- floor(log10(abs(v)))
            m <- v / 10^e
            if (abs(m - 1) < 1e-8) {
                sprintf("10^%d", e)
            } else {
                sprintf(
                    "%s%%*%%10^%d",
                    format(round(m, 1), trim = TRUE, drop0trailing = TRUE),
                    e
                )
            }
        },
        character(1)
    )
    parse(text = ifelse(nzchar(txt), txt, "\"\""))
}

#' Smallest two-sided p a rank-sum test can produce at these group sizes
#'
#' A Wilcoxon rank-sum test has `choose(n1 + n2, n1)` equally likely rank
#' arrangements, so the smallest two-sided p is `2 / choose(n1 + n2, n1)`. For
#' groups of 4 and 5 this is 0.016. After correction for a dozen populations no
#' result can then reach 0.05, however clearly the groups differ. The volcano
#' plot draws this limit.
#' @param n1,n2 group sizes.
#' @return one number, or `NA` when a group is empty.
#' @keywords internal
rank_sum_p_floor <- function(n1, n2) {
    if (!is.finite(n1) || !is.finite(n2) || n1 < 1 || n2 < 1) {
        return(NA_real_)
    }
    min(1, 2 / choose(n1 + n2, n1))
}

#' Between-group differences for every population in one figure
#'
#' One point per population, with the effect on the x-axis and the p-value on
#' the y-axis. Use it to find the populations to look at in
#' `group_comparison.png`, which shows every sample.
#'
#' The default effect is Cliff's delta, the effect size that belongs to the rank
#' test. It lies in `[-1, 1]`. A value of 0.5 means that, without ties, the
#' comparison group is higher in three quarters of the pairs of samples. A fold
#' change has no upper limit and becomes very large when the reference median is
#' near zero; `effect = "log2fc"` draws it.
#'
#' There are two horizontal lines. One is p = 0.05. The other is the smallest p
#' that these group sizes can give (see [rank_sum_p_floor()]). If that limit is
#' larger than 0.05, no population can be significant in this design.
#' @param stats output of [stats_group_comparison()].
#' @param outfile path.
#' @param effect `"cliff"` (default) or `"log2fc"`.
#' @param p_source `"raw"` or `"BH"`, which p-value on the y-axis.
#' @param label_n how many of the strongest populations to name on the figure.
#' @param title_noun the subject of the title, e.g. "Population abundance".
#' @param dpi resolution.
#' @param colors palette.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' s <- stats_group_comparison(x$freq, x$group_of, reference = "control")
#' out <- tempfile(fileext = ".png")
#' fig_group_volcano(s, out, dpi = 100)
#' file.exists(out)
#' @export
fig_group_volcano <- function(
    stats,
    outfile,
    effect = c("cliff", "log2fc"),
    p_source = c("raw", "BH"),
    label_n = 8L,
    title_noun = "Population abundance",
    dpi = 200,
    colors = fcs_colors()
) {
    effect <- match.arg(effect)
    p_source <- match.arg(p_source)
    if (is.null(stats) || !nrow(stats)) {
        return(invisible(NULL))
    }
    d <- stats
    d$.p <- if (p_source == "BH") d$p_adj_BH else d$p_value
    d <- d[is.finite(d$.p), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    if (effect == "cliff") {
        d$.x <- d$cliffs_delta
        xlab <- "Cliff's delta (positive = higher in the comparison group)"
        # Romano's rank-effect conventions: 0.147 small, 0.33 medium, 0.474
        # large. Drawn as guides, not thresholds, nothing in this package
        # filters on them.
        guides_at <- c(-0.474, -0.33, 0.33, 0.474)
    } else {
        d$.x <- suppressWarnings(log2(d$fold_change))
        xlab <- "log2 fold change of medians"
        guides_at <- c(-1, 1)
    }
    d <- d[is.finite(d$.x), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }
    d$.y <- -log10(pmax(d$.p, .Machine$double.xmin))
    d$.sig <- ifelse(
        !is.na(d$significant_BH) & d$significant_BH,
        "BH p < 0.05",
        ifelse(
            !is.na(d$significant_raw) & d$significant_raw,
            "raw p < 0.05",
            "not significant"
        )
    )
    key <- stats::setNames(
        c(
            colors$gate_highlight %||% "#D62728",
            colors$study_palette[3] %||% "#8E44E8",
            colors$axis_ticks %||% "grey30"
        ),
        c("BH p < 0.05", "raw p < 0.05", "not significant")
    )
    # Only the strongest few are named, per comparison and not across the
    # figure, so that every panel has labels.
    .top <- function(g) {
        utils::head(g[order(g$.p), , drop = FALSE], max(0L, label_n))
    }
    lab <- do.call(rbind, lapply(split(d, d$comparison_group), .top))
    # Labels that overlap are moved apart. ggrepel is not a dependency, so
    # within each panel a label that is too close to the one below it is moved
    # up. This is done across the whole panel and not per side of the zero line,
    # because the labels point inward.
    if (nrow(lab) > 1L) {
        span <- diff(range(d$.y, na.rm = TRUE))
        gap <- if (is.finite(span) && span > 0) span * 0.055 else 0.04
        lab$.ty <- lab$.y
        for (grp in unique(lab$comparison_group)) {
            i <- which(lab$comparison_group == grp)
            if (length(i) < 2L) {
                next
            }
            i <- i[order(lab$.ty[i])]
            for (k in seq_along(i)[-1]) {
                prev <- lab$.ty[i[k - 1L]]
                if (lab$.ty[i[k]] - prev < gap) lab$.ty[i[k]] <- prev + gap
            }
        }
    } else {
        lab$.ty <- lab$.y
    }
    # Both columns are assigned even when `lab` has no rows, because ggplot2
    # stops when a column named in aes is missing.
    #
    # The labels point toward the centre of the panel. A label that points
    # outward would be cut off for a point at the edge.
    lab$.hj <- ifelse(lab$.x >= 0, 1.12, -0.12)
    # The limit is drawn per comparison, because it depends on the sizes of the
    # groups: 0.024 for 3 against 6 and 0.0022 for 6 against 6.
    floor_p <- vapply(
        seq_len(nrow(d)),
        function(i) {
            rank_sum_p_floor(d$n_reference[i], d$n_comparison[i])
        },
        numeric(1)
    )
    fl_by <- stats::aggregate(
        list(.fl = floor_p),
        by = list(comparison_group = d$comparison_group),
        FUN = function(v) suppressWarnings(min(v, na.rm = TRUE))
    )
    fl_by <- fl_by[is.finite(fl_by$.fl), , drop = FALSE]
    fl_by$.fly <- -log10(fl_by$.fl)
    ncomp <- length(unique(d$comparison_group))
    # One number is quotable in the subtitle only when every comparison shares
    # it.
    fl <- if (nrow(fl_by) && length(unique(fl_by$.fl)) == 1L) {
        fl_by$.fl[1]
    } else {
        NA_real_
    }

    fig <- ggplot(d, aes(.x, .y)) +
        geom_vline(
            xintercept = 0,
            linewidth = 0.4,
            colour = colors$axis_ticks
        ) +
        geom_vline(
            xintercept = guides_at,
            linetype = "dotted",
            linewidth = 0.3,
            colour = colors$grid_major
        ) +
        geom_hline(
            yintercept = -log10(0.05),
            linetype = "dashed",
            linewidth = 0.4,
            colour = colors$threshold_review %||% "firebrick"
        ) +
        geom_point(
            aes(colour = .sig, size = n_reference + n_comparison),
            alpha = 0.9
        ) +
        # A leader line, because the label may have been lifted off its point.
        geom_segment(
            data = lab,
            aes(xend = .x, y = .ty, yend = .y),
            linewidth = 0.25,
            colour = colors$grid_major
        ) +
        geom_text(
            data = lab,
            aes(y = .ty, label = population, hjust = .hj),
            size = 2.4,
            colour = colors$label_text,
            show.legend = FALSE
        ) +
        scale_colour_manual(values = key, name = NULL) +
        scale_x_continuous(expand = expansion(mult = 0.22)) +
        labs(
            title = paste0(title_noun, ": effect size and p-value"),
            x = xlab,
            y = paste0(
                "-log10(",
                if (p_source == "BH") "BH-adjusted p" else "p",
                ")"
            )
        )
    # The key for the size appears only when the sizes differ, that is, when a
    # population is missing from some samples.
    fig <- fig +
        if (length(unique(d$n_reference + d$n_comparison)) > 1L) {
            scale_size_continuous(range = c(1.4, 3.6), name = "samples tested")
        } else {
            scale_size_continuous(range = c(2.2, 2.2), guide = "none")
        }
    # Drawn from a per-group frame, so facet_wrap places each comparison's own
    # floor in its own panel.
    if (nrow(fl_by)) {
        fig <- fig +
            geom_hline(
                data = fl_by,
                aes(yintercept = .fly),
                linetype = "dotdash",
                linewidth = 0.4,
                colour = colors$study_palette[5] %||% "#0072F0"
            )
    }
    if (ncomp > 1L) {
        fig <- fig + facet_wrap(~comparison_group, ncol = 2)
    }
    fig <- fig +
        labs(
            subtitle = paste0(
                "Dashed red line: p = 0.05",
                if (is.finite(fl)) {
                    sprintf(
                        ". Blue line: p = %.3g, the smallest possible with these group sizes",
                        fl
                    )
                } else if (nrow(fl_by)) {
                    ". Blue line: the smallest p possible with these group sizes"
                } else {
                    ""
                },
                ".\nDotted lines: ",
                if (effect == "cliff") {
                    "medium (0.33) and large (0.47) effect"
                } else {
                    "two-fold change"
                }
            ),
            caption = cap_wrap(
                paste0(
                    "Wilcoxon test with one value per sample. With few ",
                    "samples, also look at large effects that are not ",
                    "significant. All values, with the 95% bootstrap interval ",
                    "of Cliff's delta, are in group_comparison_stats.csv."
                ),
                if (ncomp > 1L) 10.4 else 7.8
            )
        ) +
        theme_cyto(9, colors = colors) +
        theme(
            legend.position = "right",
            legend.justification = "top",
            legend.direction = "vertical",
            panel.border = element_rect(
                colour = colors$axis_ticks,
                fill = NA,
                linewidth = 0.4
            ),
            strip.background = element_rect(
                fill = colors$grid_major,
                colour = NA
            ),
            plot.caption = element_text(
                size = 7,
                hjust = 0,
                colour = colors$caption_text
            )
        )
    safe_ggsave(
        outfile,
        plot = fig,
        width = if (ncomp > 1L) 10.4 else 7.8,
        height = if (ncomp > 1L) 4.4 * ceiling(ncomp / 2) + 1.6 else 5.8,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

#' Population frequencies, one panel per population
#'
#' Drawn with fig_group_comparison(), so it has the same layout as the
#' comparison of the groups. Each panel has its own y-axis, so rare populations
#' can be read as well as frequent ones.
#'
#' @param freq population_frequencies table; rows flagged `is_control` are
#'   DROPPED, because a control's percentages are fractions of a quantile-
#'   fallback slice rather than of a real CD45+ population, plotting them
#'   beside stained samples invites a false comparison.
#'   split by group with tests; when absent all samples form one group and the
#'   panels show the pooled mean/median/SD/points.
#' @param outfile Path to write the figure to.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `300`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' out <- tempfile(fileext = ".png")
#' fig_population_frequencies(x$freq, out, dpi = 100)
#' file.exists(out)
#' @export
fig_population_frequencies <- function(
    freq,
    outfile,
    panel_label = "",
    dpi = 300,
    colors = fcs_colors()
) {
    # Deliberately pooled and always in per-cent, even when a group column and a
    # blood count exist: this figure answers "what does the cohort look like",
    # and group_comparison.png answers "do the groups differ". Splitting this
    # one by group too would emit the same figure twice under two filenames.
    ids <- unique(freq$sample_id)
    group_of <- setNames(rep("All samples", length(ids)), ids)
    fig_group_comparison(
        freq,
        outfile,
        group_of = group_of,
        stats = NULL,
        measure = "frequency",
        panel_label = panel_label,
        dpi = dpi,
        colors = colors
    )
}

#' Collapse functional_markers' (block, population, marker) into one panel
#' key, shared by fig_functional_markers() and the stats call in main() so a
#' figure's bracket always matches the right row in functional_markers_stats.csv
#' @param fx The fx.
#' @return `fx` with the key in its `population` column.
#' @keywords internal
fx_panel_key <- function(fx) {
    fx$population <- paste0(fx$block, ": ", fx$population, ", ", fx$marker)
    fx
}

#' Functional-marker positivity figure
#'
#' Draws functional_markers.csv with fig_group_comparison(), with the same bars,
#' points and Wilcoxon brackets as the abundance of the populations.
#'
#' @param fx functional_markers table (sample_id, block, population, marker,
#'   pct_positive, is_control). Population x marker becomes the panel key,
#'   because a positivity threshold only means something inside the
#'   population it was derived for.
#' @param group_of optional sample_id -> group map; NULL pools every sample
#'   into "All samples" (mirrors fig_population_frequencies()).
#' @param outfile Path to write the figure to.
#' @param stats Statistics table from the matching stats_ function, used to
#'   annotate the figure.
#' @param reference The group every other group is compared against.
#' @param p_source Which p-value the figure annotates: raw or BH-adjusted.
#'   Default `c("raw", "BH")`.
#' @param ncol Number of panel columns; NULL computes one that keeps the canvas
#'   roughly square. Default `3L`.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `300`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @param group_noun what the groups are, completing the title; see
#'   [fig_group_comparison()].
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' cd38 <- x$mfi[x$mfi$marker == "CD38", ]
#' out <- tempfile(fileext = ".png")
#' fig_functional_markers(
#'     cd38,
#'     out,
#'     group_of = x$group_of,
#'     reference = "control",
#'     dpi = 100
#' )
#' file.exists(out)
#' @export
fig_functional_markers <- function(
    fx,
    outfile,
    group_of = NULL,
    stats = NULL,
    reference = NULL,
    p_source = c("raw", "BH"),
    ncol = 3L,
    panel_label = "",
    dpi = 300,
    colors = fcs_colors(),
    group_noun = "group"
) {
    p_source <- match.arg(p_source)
    if (is.null(fx) || !nrow(fx)) {
        return(invisible(NULL))
    }
    d <- fx_panel_key(fx)
    if (is.null(group_of)) {
        ids <- unique(d$sample_id)
        group_of <- setNames(rep("All samples", length(ids)), ids)
        stats <- NULL
    }
    fig_group_comparison(
        d,
        outfile,
        group_of = group_of,
        stats = stats,
        reference = reference,
        p_source = p_source,
        ncol = ncol,
        panel_label = panel_label,
        dpi = dpi,
        value_col = "pct_positive",
        value_label = "% positive",
        value_caveat = paste0(
            "Positive: above the cut of the marker in that population ",
            "(positive_cut in ",
            "functional_markers.csv).\nPopulations with fewer than 10 cells ",
            "are left out."
        ),
        title_noun = "Functional markers, percent positive",
        group_noun = group_noun,
        colors = colors
    )
}

#' Derived abundance ratios (e.g. CD4:CD8), from the config's `ratios:` block
#'
#' Each ratio names its numerator and denominator population. The names are
#' those of the `populations:` block, so ratios can be defined for any
#' configuration.
#'
#' @param freq population_frequencies table (sample_id, population,
#'   pct_of_cd45_pos, is_control)
#' @param ratios named list from cfg$ratios; each entry has `numerator` and
#'   `denominator` (population names from `populations:`) and an optional
#'   `label`
#' @return data.frame(sample_id, ratio, population (=label), numerator,
#'   denominator, numerator_pct, denominator_pct, value, is_control), or NULL
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' ratios <- list(
#'     cd4_cd8 = list(
#'         label = "CD4:CD8 ratio",
#'         numerator = "CD4 T cells",
#'         denominator = "CD8 T cells"
#'     )
#' )
#' compute_population_ratios(x$freq, ratios)
#' @export
compute_population_ratios <- function(freq, ratios) {
    if (!length(ratios) || is.null(freq)) {
        return(NULL)
    }
    d <- qc_pass_rows(freq)
    # sample_id -> panel, so a sample's ratio row can be filtered/split by panel
    # the same way freq/fx already can (a sample belongs to exactly one panel,
    # so numerator and denominator are always scored within the same one).
    panel_of <- if ("panel" %in% names(d)) {
        setNames(d$panel, d$sample_id)
    } else {
        NULL
    }
    rows <- lapply(names(ratios), function(rn) {
        r <- ratios[[rn]]
        num <- d[d$population == r$numerator, c("sample_id", "pct_of_cd45_pos")]
        den <- d[
            d$population == r$denominator,
            c("sample_id", "pct_of_cd45_pos")
        ]
        if (!nrow(num) || !nrow(den)) {
            log_msg(
                "NOTE ratio '",
                rn,
                "' skipped: population '",
                if (!nrow(num)) r$numerator else r$denominator,
                "' was not scored in any sample"
            )
            return(NULL)
        }
        names(num)[2] <- "numerator_pct"
        names(den)[2] <- "denominator_pct"
        m <- merge(num, den, by = "sample_id")
        if (!nrow(m)) {
            return(NULL)
        }
        # Denominator = 0 is a real gate outcome (no CD8 T cells found), not a
        # data error, but a ratio against it is undefined rather than infinite.
        m$value <- ifelse(
            m$denominator_pct > 0,
            m$numerator_pct / m$denominator_pct,
            NA_real_
        )
        data.frame(
            sample_id = m$sample_id,
            panel = if (is.null(panel_of)) {
                NA_character_
            } else {
                panel_of[m$sample_id]
            },
            ratio = rn,
            population = r$label %||% rn,
            numerator = r$numerator,
            denominator = r$denominator,
            numerator_pct = m$numerator_pct,
            denominator_pct = m$denominator_pct,
            value = m$value,
            is_control = FALSE,
            stringsAsFactors = FALSE
        )
    })
    out <- do.call(rbind, rows)
    if (is.null(out) || !nrow(out)) {
        return(NULL)
    }
    out
}

#' Population ratios per group
#' @param rt The rt.
#' @param outfile Path to write the figure to.
#' @param group_of Named character vector mapping sample_id to group label.
#' @param stats Statistics table from the matching stats_ function, used to
#'   annotate the figure.
#' @param reference The group every other group is compared against.
#' @param p_source Which p-value the figure annotates: raw or BH-adjusted.
#'   Default `c("raw", "BH")`.
#' @param ncol Number of panel columns; NULL computes one that keeps the canvas
#'   roughly square. Default `3L`.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `300`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @param group_noun what the groups are, completing the title; see
#'   [fig_group_comparison()].
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' ratios <- list(
#'     cd4_cd8 = list(
#'         label = "CD4:CD8 ratio",
#'         numerator = "CD4 T cells",
#'         denominator = "CD8 T cells"
#'     )
#' )
#' out <- tempfile(fileext = ".png")
#' fig_population_ratios(
#'     compute_population_ratios(x$freq, ratios),
#'     out,
#'     group_of = x$group_of,
#'     dpi = 100
#' )
#' file.exists(out)
#' @export
fig_population_ratios <- function(
    rt,
    outfile,
    group_of = NULL,
    stats = NULL,
    reference = NULL,
    p_source = c("raw", "BH"),
    ncol = 3L,
    panel_label = "",
    dpi = 300,
    colors = fcs_colors(),
    group_noun = "group"
) {
    p_source <- match.arg(p_source)
    if (is.null(rt) || !nrow(rt)) {
        return(invisible(NULL))
    }
    if (is.null(group_of)) {
        ids <- unique(rt$sample_id)
        group_of <- setNames(rep("All samples", length(ids)), ids)
        stats <- NULL
    }
    fig_group_comparison(
        rt,
        outfile,
        group_of = group_of,
        stats = stats,
        reference = reference,
        p_source = p_source,
        ncol = ncol,
        panel_label = panel_label,
        dpi = dpi,
        value_col = "value",
        value_label = "Ratio",
        value_caveat = paste(
            "Ratio of the two percentages of CD45+ cells, per sample.",
            "Samples without one of the populations are left out."
        ),
        title_noun = "Population ratio",
        group_noun = group_noun,
        colors = colors
    )
}

# =============================================================================

# Count model for abundances (--edger)
#
# The rank tests above compare percentages and stay the primary result. A count
# model compares the numbers of cells with the total of each sample as offset,
# as in diffcyt (Weber et al. 2019, Commun Biol 2:183; testDA_edgeR). It is run
# on populations that partition the parent, the exclusive labels of each sample
# (exclusive_label_frequencies()), because nested populations would count a cell
# more than once.
#
# Populations with fewer than 3 cells in more than half the samples are removed.
# The library sizes are the column sums of the remaining counts, without TMM
# normalisation. The dispersions come from estimateDisp() without an abundance
# trend. Each group is tested against the reference with a likelihood-ratio
# test, with Benjamini-Hochberg correction within each comparison.

#' Each population's denominator for the nested count model
#'
#' A population with a declared parent is counted against that parent's count
#' in the same sample; any other population, including Other CD45+ from
#' `--other`, which no `parent:` names, against its CD45+ count
#' (`n_parent_events`).
#'
#' @param fq long table with `sample_id`, `population`, `count`,
#'   `n_parent_events`.
#' @param parents named character vector, population to parent (NA for none),
#'   as `attr(spec, "parents")`, or NULL.
#' @return numeric vector, one denominator per row of `fq`.
#' @keywords internal
nested_parent_denominators <- function(fq, parents) {
    vapply(
        seq_len(nrow(fq)),
        function(i) {
            p <- fq$population[i]
            # `[[` on a name a character vector lacks is an error, not NULL, so
            # the lookup is guarded rather than defaulted
            pp <- if (p %in% names(parents)) parents[[p]] else NA_character_
            if (!is.na(pp)) {
                v <- fq$count[
                    fq$sample_id == fq$sample_id[i] & fq$population == pp
                ]
                if (length(v)) return(as.numeric(v[1]))
            }
            as.numeric(fq$n_parent_events[i])
        },
        numeric(1)
    )
}

#' Count-model differential abundance, as diffcyt-DA-edgeR
#'
#' @param counts long table with `sample_id`, `population`, `count` (exclusive
#'   labels), and optionally `is_control`/`qc_status`.
#' @param group_of named vector, sample id to group.
#' @param reference reference group, or NULL for the first.
#' @param min_cells,min_samples a population is tested when it holds at least
#'   `min_cells` cells in at least `min_samples` samples (default half of them).
#' @param min_n fewest samples per group for a group to be tested.
#' @param test `"lrt"` (glmFit + glmLRT, as diffcyt-DA-edgeR) or `"ql"`
#'   (glmQLFit + glmQLFTest, which carries the uncertainty of the dispersion
#'   estimate and is the edgeR authors' recommendation at small n; Lund et al.
#'   2012, Chen, Lun and Smyth 2016).
#' @param norm `"none"` (library size = column sums, the diffcyt default) or
#'   `"TMM"` (edgeR::calcNormFactors), which one expanding population cannot
#'   move.
#' @param block named vector, sample id to donor, or NULL. When given, the
#'   design is `~ donor + group`, so repeated samples of one donor are compared
#'   within that donor.
#' @param offset_counts matrix, population x sample, of each count's
#'   denominator (a parent population's count), or NULL. Used as the model's
#'   offset, so each population is tested as a share of its parent.
#' @return data.frame, one row per population and comparison, or NULL.
#' @keywords internal
stats_edger_abundance <- function(
    counts,
    group_of,
    reference = NULL,
    min_cells = 3L,
    min_samples = NULL,
    min_n = 3L,
    test = c("lrt", "ql"),
    norm = c("none", "TMM"),
    block = NULL,
    offset_counts = NULL
) {
    test <- match.arg(test)
    norm <- match.arg(norm)
    if (!requireNamespace("edgeR", quietly = TRUE)) {
        stop("--edger needs the Bioconductor package edgeR", call. = FALSE)
    }
    d <- qc_pass_rows(counts)
    if (is.null(d) || !nrow(d)) {
        return(NULL)
    }
    d$group <- unname(group_of[as.character(d$sample_id)])
    d <- d[!is.na(d$group), , drop = FALSE]
    if (!nrow(d)) {
        return(NULL)
    }
    M <- stats::xtabs(count ~ population + sample_id, data = d)
    M <- matrix(as.numeric(M), nrow(M), dimnames = dimnames(M))
    grp <- as.character(group_of[colnames(M)])
    n_by <- table(grp)
    keep_g <- names(n_by)[n_by >= min_n]
    if (length(keep_g) < 2L) {
        return(NULL)
    }
    M <- M[, grp %in% keep_g, drop = FALSE]
    grp <- grp[grp %in% keep_g]
    if (is.null(reference) || !reference %in% grp) {
        reference <- sort(unique(grp))[1]
    }
    g <- stats::relevel(factor(grp), ref = reference)
    if (is.null(min_samples)) {
        min_samples <- ncol(M) / 2
    }
    keep <- rowSums(M >= min_cells) >= min_samples
    if (sum(keep) < 1L) {
        return(NULL)
    }
    M <- M[keep, , drop = FALSE]
    # Donor as a block for repeated measures: ~ donor + group, so the group
    # effect is estimated within donors. Used only when the design can still
    # estimate every group coefficient. Otherwise the model without the block is
    # used and this is reported.
    blocked <- FALSE
    design <- stats::model.matrix(~g)
    if (!is.null(block)) {
        donor <- factor(as.character(block[colnames(M)]))
        if (!anyNA(donor) && nlevels(donor) < ncol(M)) {
            dz <- stats::model.matrix(~ donor + g)
            if (qr(dz)$rank == ncol(dz)) {
                design <- dz
                blocked <- TRUE
            } else {
                log_msg(
                    "  NOTE --edger: the donor-blocked design cannot estimate ",
                    "the group effect on these samples; fitted without the ",
                    "block"
                )
            }
        }
    }
    gcols <- grep("^g", colnames(design))
    # A parent-count offset: each row's count against its own denominator, so a
    # nested population is tested as a share of its parent. A population whose
    # parent count is missing or zero in some sample (not measurable there: a
    # marker absent from the file) cannot take an offset; it is left out and
    # named, rather than the whole test returning nothing.
    if (!is.null(offset_counts)) {
        P <- offset_counts[rownames(M), colnames(M), drop = FALSE]
        P[!is.finite(P) | P <= 0] <- NA
        bad <- rownames(P)[rowSums(is.na(P)) > 0]
        if (length(bad)) {
            log_msg(
                "  NOTE --edger-nested: ",
                length(bad),
                " population(s) left out, their ",
                "parent count is missing or zero in some sample: ",
                paste(utils::head(bad, 8), collapse = ", "),
                if (length(bad) > 8) ", ..."
            )
            M <- M[setdiff(rownames(M), bad), , drop = FALSE]
            P <- P[rownames(M), , drop = FALSE]
        }
        if (!nrow(M)) return(NULL)
    }
    y <- edgeR::DGEList(M)
    if (identical(norm, "TMM")) {
        y <- edgeR::calcNormFactors(y, method = "TMM")
    }
    if (!is.null(offset_counts)) {
        y$offset <- log(P)
    }
    y <- edgeR::estimateDisp(y, design, trend.method = "none")
    fit <- if (identical(test, "ql")) {
        edgeR::glmQLFit(y, design)
    } else {
        edgeR::glmFit(y, design)
    }
    label <- paste0(
        "edgeR negative binomial GLM, ",
        if (identical(test, "ql")) {
            "quasi-likelihood F test (glmQLFTest)"
        } else {
            "likelihood ratio (diffcyt-DA-edgeR)"
        },
        if (blocked) ", donor-blocked" else "",
        if (identical(norm, "TMM")) ", TMM" else "",
        if (!is.null(offset_counts)) ", parent-count offset" else ""
    )
    rows <- list()
    for (j in gcols) {
        tst <- if (identical(test, "ql")) {
            edgeR::glmQLFTest(fit, coef = j)
        } else {
            edgeR::glmLRT(fit, coef = j)
        }
        tt <- edgeR::topTags(
            tst,
            n = Inf,
            adjust.method = "BH",
            sort.by = "none"
        )$table
        lev <- sub("^g", "", colnames(design)[j])
        rows[[length(rows) + 1L]] <- data.frame(
            population = rownames(tt),
            reference_group = reference,
            comparison_group = lev,
            n_reference = sum(g == reference),
            n_comparison = sum(g == lev),
            logFC = round(tt$logFC, 4),
            logCPM = round(tt$logCPM, 4),
            LR = if ("LR" %in% names(tt)) round(tt$LR, 4) else NA_real_,
            F = if ("F" %in% names(tt)) round(tt$F, 4) else NA_real_,
            p_value = tt$PValue,
            p_adj_BH = tt$FDR,
            test = label,
            row.names = NULL,
            stringsAsFactors = FALSE
        )
    }
    out <- do.call(rbind, rows)
    out$significant_BH <- !is.na(out$p_adj_BH) & out$p_adj_BH < 0.05
    out[order(out$comparison_group, out$p_value), , drop = FALSE]
}
