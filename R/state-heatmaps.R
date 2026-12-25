# Differential state, and the phenotype and composition heatmaps
#
# These functions read the tables of the scored populations: whether the level
# of a marker differs between cohorts, whether a population has the phenotype of
# its name, and which cohorts its cells come from. They change no gate, score or
# embedding.
#
# Rules: a statistic that cannot be computed returns NULL. The replicates are
# samples and not cells; results at the level of cells are descriptive and have
# no p-value.

# Differential state: is the level of a marker within a population different
# between cohorts?
#
# subcluster_marker_shifts.csv ranks shifts over pooled cells, where one donor
# with 4,000 cells can produce a large effect alone. For a test, each marker is
# first reduced to one value per sample and population, as in diffcyt (Weber et
# al. 2019, Commun Biol 2:183, calcMedians). population_marker_mfi.csv holds
# these medians, so n is the number of samples.
#
# diffcyt then uses limma, which assumes approximately normal values and shares
# the variance across markers. With a dozen markers and few donors per cohort
# this gains little. The Wilcoxon rank-sum and Kruskal-Wallis tests are used, as
# for the abundances (stats_group_comparison()).

#' Composite panel key for population x marker tables
#'
#' fig_group_comparison() draws one panel per `population`. The intensity of a
#' marker is read within one population, so the panel here is the pair of
#' population and marker. fx_panel_key() does the same for the functional
#' blocks.
#' @param mfi Per-sample x population x marker summary table.
#' @return `mfi` with the key in its `population` column.
#' @keywords internal
mfi_panel_key <- function(mfi) {
    mfi$population <- paste0(mfi$population, ", ", mfi$marker)
    mfi
}

#' Sample-level differential-state test: population x marker x group
#'
#' For every pair of population and marker, compares each group with the
#' reference group on the per-sample values of population_marker_mfi.csv. One
#' row per pair and comparison.
#'
#' Two measures are tested and reported separately:
#'
#' * `median_asinh`, the median intensity of the population. It changes when the
#'   whole population becomes brighter or dimmer.
#' * `pct_positive`, the share of the population above the sample's own
#'   threshold. It changes when a part of the population becomes positive.
#'
#' If 30% of the cells become bright and the rest do not change, `pct_positive`
#' rises clearly and the median hardly at all.
#'
#' Values from fewer than `min_cells` cells are removed before testing, because
#' a rank test would give a median of 12 cells the same weight as one of 4,000.
#'
#' The false discovery rate is controlled over the whole table, since every
#' marker is tested in every population.
#'
#' @param mfi population_marker_mfi table (sample_id, population, marker,
#'   n_cells, median_asinh, pct_positive, and, after the deliverable change
#'   documented in the README, is_control and qc_status)
#' @param group_of named character vector sample_id -> group label
#' @param reference group every other group is compared against
#' @param measures which per-sample quantities to test
#' @param min_cells per-sample floor on the population's cell count
#' @param min_n minimum samples per group for a test to be attempted
#' @param spec the resolved population specification. When given, each
#'   population's own defining markers (its conditions, its parent's, and the
#'   members of an `any_of`) are not tested in it: a marker cannot be read
#'   inside a gate its own cut drew. Its `pct_positive` there is 100% (or 0%) by
#'   construction, and its median is truncated at the cut.
#' @return data.frame, one row per population x marker x comparison x measure,
#'   or NULL when nothing is testable
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' s <- stats_marker_state(x$mfi, x$group_of, reference = "control")
#' s[s$marker == "CD38" & s$population == "CD8 T cells", ]
#' @export
stats_marker_state <- function(
    mfi,
    group_of,
    reference = NULL,
    measures = c("median_asinh", "pct_positive"),
    min_cells = 20L,
    min_n = 3L,
    spec = NULL
) {
    if (is.null(mfi) || !nrow(mfi)) {
        return(NULL)
    }
    need <- c("sample_id", "population", "marker", "n_cells")
    if (!all(need %in% names(mfi))) {
        log_msg(
            "NOTE differential state skipped: population_marker_mfi is ",
            "missing ",
            paste(setdiff(need, names(mfi)), collapse = ", ")
        )
        return(NULL)
    }
    measures <- intersect(measures, names(mfi))
    if (!length(measures)) {
        return(NULL)
    }

    # Controls and staining-QC failures out first, for exactly the reason
    # qc_pass_rows() exists: their marker medians are real numbers describing a
    # tube that was not stained, or was stained and failed.
    d0 <- qc_pass_rows(mfi)
    dropped <- nrow(mfi) - nrow(d0)
    # Markers that define the population are left out. `pct_positive` of CD3 in
    # T cells is 100% in every sample, its test gives p = 1 and enlarges the
    # family of the correction, and the median is truncated at the cut.
    if (!is.null(spec) && length(spec)) {
        defm <- lapply(spec, function(dd) {
            expand_pair_markers(
                unique(c(
                    setdiff(names(dd), c("any_of", "parent")),
                    any_of_markers(dd[["any_of"]])
                )),
                spec
            )
        })
        is_def <- mapply(
            function(pp, mk) mk %in% (defm[[pp]] %||% character(0)),
            as.character(d0$population),
            as.character(d0$marker)
        )
        if (any(is_def)) {
            log_msg(
                "  differential state: ",
                length(unique(paste(d0$population, d0$marker)[is_def])),
                " population x marker pair(s) not tested because the marker ",
                "defines the population"
            )
            d0 <- d0[!is_def, , drop = FALSE]
        }
    }
    d0 <- d0[is.finite(d0$n_cells) & d0$n_cells >= min_cells, , drop = FALSE]
    if (!nrow(d0)) {
        log_msg(
            "NOTE differential state skipped: no population x marker row has ",
            min_cells,
            "+ cells in a QC-passing sample"
        )
        return(NULL)
    }
    d0$group <- unname(group_of[d0$sample_id])
    d0 <- d0[!is.na(d0$group), , drop = FALSE]
    if (!nrow(d0)) {
        return(NULL)
    }
    groups <- sort(unique(d0$group))
    if (length(groups) < 2L) {
        return(NULL)
    }
    if (is.null(reference) || !reference %in% groups) {
        reference <- groups[1]
    }
    others <- setdiff(groups, reference)

    rows <- list()
    for (meas in measures) {
        d <- d0[is.finite(d0[[meas]]), , drop = FALSE]
        # A share above a cut no density supported (a fixed quantile) is the
        # quantile, not the sample: those rows are not tested as positivity.
        if (identical(meas, "pct_positive") && "cut_source" %in% names(d)) {
            blind <- d$cut_source %in% "quantile_fallback"
            if (any(blind)) {
                log_msg(
                    "  differential state: ",
                    sum(blind),
                    " pct_positive row(s) not tested ",
                    "because their cut was a fallback with no density support"
                )
            }
            d <- d[!blind, , drop = FALSE]
        }
        if (!nrow(d)) {
            next
        }
        # A control character as the key separator, not a printable string: a
        # population name that happens to contain the separator would otherwise
        # merge two different population x marker pairs into one test.
        d$pair <- paste(d$population, d$marker, sep = "\r")
        for (pk in sort(unique(d$pair))) {
            dp <- d[d$pair == pk, , drop = FALSE]
            vals <- split(dp[[meas]], dp$group)
            n_by <- vapply(
                groups,
                function(g) length(vals[[g]] %||% numeric(0)),
                integer(1)
            )

            # Omnibus first with 3+ groups, so a reader sees whether any cohort
            # differs before reading pairwise columns, same order of
            # presentation the abundance table uses.
            p_omni <- NA_real_
            if (length(groups) > 2L && all(n_by >= min_n)) {
                kw <- try(kruskal_p(dp[[meas]], dp$group), silent = TRUE)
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
                p <- rank_sum_p(a, b)
                # Cliff's delta over SAMPLES (not cells). Bounded \co-1 to 1,
                # rank-based, and at single-digit n far more stable than a ratio
                # of means.
                cliff <- mean(outer(b, a, ">")) - mean(outer(b, a, "<"))
                ci_d <- cliff_delta_ci(a, b)
                rows[[length(rows) + 1L]] <- data.frame(
                    population = dp$population[1],
                    marker = dp$marker[1],
                    measure = meas,
                    reference_group = reference,
                    comparison_group = g,
                    n_reference = length(a),
                    n_comparison = length(b),
                    median_reference = stats::median(a),
                    median_comparison = stats::median(b),
                    # DIFFERENCE, not ratio. median_asinh is on an arcsinh scale
                    # that runs negative, where a ratio is uninterpretable and
                    # changes sign for no biological reason. pct_positive gets
                    # the same treatment so one column means one thing
                    # throughout the table.
                    delta_median = stats::median(b) - stats::median(a),
                    cells_reference = sum(dp$n_cells[dp$group == reference]),
                    cells_comparison = sum(dp$n_cells[dp$group == g]),
                    cliffs_delta = round(cliff, 3),
                    cliffs_delta_ci_low = round(ci_d[1], 3),
                    cliffs_delta_ci_high = round(ci_d[2], 3),
                    test = "Wilcoxon rank-sum (samples)",
                    p_value = p,
                    p_omnibus_kruskal = p_omni,
                    stringsAsFactors = FALSE
                )
            }
        }
    }
    if (!length(rows)) {
        log_msg(
            "NOTE differential state produced no testable pair (need ",
            min_n,
            "+ samples per group with ",
            min_cells,
            "+ cells)"
        )
        return(NULL)
    }
    out <- do.call(rbind, rows)
    # The false discovery rate is controlled within each measure. median_asinh
    # and pct_positive describe the same cells and are strongly correlated.
    out$p_adj_BH <- NA_real_
    for (meas in unique(out$measure)) {
        i <- out$measure == meas
        out$p_adj_BH[i] <- stats::p.adjust(out$p_value[i], method = "BH")
    }
    out$significant_raw <- !is.na(out$p_value) & out$p_value < 0.05
    out$significant_BH <- !is.na(out$p_adj_BH) & out$p_adj_BH < 0.05
    if (dropped > 0) {
        log_msg(
            "  differential state: ",
            dropped,
            " control/QC-failed row(s) excluded before testing"
        )
    }
    out[order(out$measure, out$p_value), , drop = FALSE]
}

#' Marker expression per population and group
#'
#' Drawn with fig_group_comparison(): one panel per pair of population and
#' marker, with the mean as a bar, the median as a line, the SD as whiskers, one
#' point per sample and brackets for the Wilcoxon tests.
#'
#' The figure shows `pct_positive`. The axis of fig_group_comparison() starts at
#' zero, and transformed medians can be negative. The results for `median_asinh`
#' are in the CSV and in fig_population_marker_heatmap().
#' @param mfi Per-sample x population x marker summary table.
#' @param outfile Path to write the figure to.
#' @param group_of Named character vector mapping sample_id to group label.
#' @param stats Statistics table from the matching stats_ function, used to
#'   annotate the figure.
#' @param reference The group every other group is compared against.
#' @param p_source Which p-value the figure annotates: raw or BH-adjusted.
#'   Default `c("raw", "BH")`.
#' @param min_cells Minimum cells a sample must contribute before it is used.
#'   Default `20L`.
#' @param ncol Number of panel columns; NULL computes one that keeps the canvas
#'   roughly square.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param max_panels Ceiling on the population x marker panel count. Populations
#'   over it are dropped rarest-first, on abundance alone, before any test is
#'   consulted, and whole populations rather than individual pairs, and named
#'   in the log. Without a bound this figure grows as the product of two
#'   independently growing numbers and can exceed what the renderer can build.
#'   Default `400L`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `300`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @param scale_label Name of the scale the intensities are on, the run's
#'   `transform$label` ("asinh intensity", "logicle intensity"). Default
#'   `"asinh intensity"`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' s <- stats_marker_state(x$mfi, x$group_of, reference = "control")
#' out <- tempfile(fileext = ".png")
#' fig_marker_state(
#'     x$mfi[x$mfi$marker == "CD38", ],
#'     out,
#'     group_of = x$group_of,
#'     stats = s,
#'     reference = "control",
#'     dpi = 100
#' )
#' file.exists(out)
#' @export
fig_marker_state <- function(
    mfi,
    outfile,
    group_of = NULL,
    stats = NULL,
    reference = NULL,
    p_source = c("raw", "BH"),
    min_cells = 20L,
    ncol = NULL,
    panel_label = "",
    max_panels = 400L,
    dpi = 300,
    colors = fcs_colors(),
    scale_label = "asinh intensity"
) {
    p_source <- match.arg(p_source)
    if (is.null(mfi) || !nrow(mfi) || !"pct_positive" %in% names(mfi)) {
        return(invisible(NULL))
    }
    d <- mfi[is.finite(mfi$n_cells) & mfi$n_cells >= min_cells, , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }

    # Upper limit for the number of panels. The figure has one panel per pair of
    # population and marker, and more than a thousand panels cannot be rendered.
    #
    # Whole populations are left out, the rarest first, before any test is read,
    # so the content does not depend on the results. The log names them, and
    # marker_state_stats.csv holds every pair.
    npop_all <- length(unique(d$population))
    max_pop <- max(1L, floor(max_panels / max(1L, length(unique(d$marker)))))
    if (npop_all > max_pop) {
        sz <- tapply(d$n_cells, d$population, stats::median, na.rm = TRUE)
        keep <- names(sort(sz, decreasing = TRUE))[seq_len(max_pop)]
        dropped <- setdiff(names(sz), keep)
        d <- d[d$population %in% keep, , drop = FALSE]
        log_msg(
            "  marker_state: ",
            npop_all,
            " populations x ",
            length(unique(d$marker)),
            " markers exceeds the ",
            max_panels,
            "-panel ceiling; drawing the ",
            max_pop,
            " largest and omitting ",
            length(dropped),
            " rarer one(s): ",
            paste(utils::head(dropped, 6), collapse = "; "),
            if (length(dropped) > 6) ", ..." else "",
            ". Dropped on abundance, never on a test result. Every pair is in ",
            "marker_state_stats.csv and population_marker_heatmap.png"
        )
    }
    d <- mfi_panel_key(d)

    # The number of columns is chosen so that the canvas is about square: panels
    # are 2.75in wide and 2.15in high, so it is sqrt(n * 2.15/2.75). With four
    # columns 168 panels would be 65 inches high.
    #
    # Every marker of the populations that remain is drawn. Pairs are not
    # selected by their p-value.
    if (is.null(ncol)) {
        npair <- length(unique(d$population))
        ncol <- max(4L, as.integer(ceiling(sqrt(npair * 2.15 / 2.75))))
    }
    st <- NULL
    if (!is.null(stats)) {
        st <- stats[stats$measure == "pct_positive", , drop = FALSE]
        if (nrow(st)) {
            st$population <- paste0(st$population, ", ", st$marker)
        } else {
            st <- NULL
        }
    }
    if (is.null(group_of)) {
        ids <- unique(d$sample_id)
        group_of <- setNames(rep("All samples", length(ids)), ids)
        st <- NULL
    }
    fig_group_comparison(
        d,
        outfile,
        group_of = group_of,
        stats = st,
        reference = reference,
        p_source = p_source,
        ncol = ncol,
        panel_label = panel_label,
        dpi = dpi,
        value_col = "pct_positive",
        value_label = "% positive",
        value_caveat = paste(
            "Percent of the population above the cut of the marker, one value",
            "per sample.",
            sprintf(
                "Samples with fewer than %d cells of a population are left out.",
                min_cells
            ),
            paste0(
                "Tests of the median ",
                scale_label,
                " are in marker_state_stats.csv."
            )
        ),
        # Panels grouped by cell type. This figure's panel name is
        # "<population>, <marker>", and ordering it by positivity alone put
        # every population's near-saturated markers in the first rows and
        # scattered each cell type's remaining markers across the rest of the
        # grid, so reading one population's phenotype meant hunting it through
        # two hundred panels.
        title_noun = "Marker state",
        panel_order = "name",
        colors = colors
    )
}


# Phenotype heatmaps
#
# Markers in rows, populations in columns, z-scored across the populations. The
# populations come from thresholds, so the heatmap checks them: if the column
# "CD4 T cells" does not show high CD4 and low CD8, the gate is wrong.
#
# The z-score is taken within each marker, because markers differ widely in
# brightness. The medians without scaling are in the CSV.

#' Hard-wrap a title/subtitle/caption to the figure's actual width
#'
#' ggplot2 does not wrap titles, subtitles or captions and cuts off a line that
#' is too long.
#'
#' The mean width of a character of the default sans font is close to 0.52 times
#' the point size, so 72 / (0.52 * pt) characters fit in one inch. `margin_in`
#' is the space taken by the margins. The number is an estimate and set slightly
#' low. Use it with plot.title.position = "plot", which starts the text at the
#' edge of the figure.
#'
#' @param txt the string; any newlines already in it are preserved and each
#'   resulting line is wrapped independently (captions rely on this)
#' @param width_in the figure width being passed to ggsave
#' @param pt point size the text will be rendered at
#' @param margin_in Margin to reserve, in inches. Default `0.35`.
#' @return the text as one string with line breaks.
#' @keywords internal
wrap_plot_text <- function(txt, width_in, pt = 9.5, margin_in = 0.35) {
    if (!length(txt) || !nzchar(txt)) {
        return(txt)
    }
    usable <- max(1, width_in - margin_in)
    n <- max(20L, as.integer(usable * 72 / (0.52 * pt)))
    parts <- strsplit(txt, "\n", fixed = TRUE)[[1]]
    paste(
        vapply(
            parts,
            function(p) {
                paste(strwrap(p, width = n), collapse = "\n")
            },
            character(1)
        ),
        collapse = "\n"
    )
}

#' Pick black or white text per tile, whichever can be read against its fill
#'
#' Computes the fill of each value, takes its WCAG relative luminance and
#' returns white or near-black, whichever has the higher contrast ratio. This
#' works for every palette.
#'
#' @param values numeric vector
#' @param limits the fill scale's limits; must match the scale, so the colour
#'   computed here is the colour ggplot draws
#' @param option viridis option name
#' @param dark the dark ink to use when the fill is light
#' @return a character vector of colours, one per value.
#' @keywords internal
contrast_text_colour <- function(
    values,
    limits,
    option = "D",
    dark = "grey10"
) {
    n <- length(values)
    if (!n) {
        return(character(0))
    }
    if (!requireNamespace("viridisLite", quietly = TRUE)) {
        return(rep(dark, n))
    } # no palette to reason about
    ramp <- viridisLite::viridis(256, option = option)
    frac <- (values - limits[1]) / max(1e-9, diff(limits))
    frac[!is.finite(frac)] <- 0
    fills <- ramp[1L + round(255 * pmin(1, pmax(0, frac)))]

    # WCAG 2.x relative luminance: linearise each sRGB channel, then weight.
    rel_lum <- function(cols) {
        m <- grDevices::col2rgb(cols) / 255
        lin <- ifelse(m <= 0.03928, m / 12.92, ((m + 0.055) / 1.055)^2.4)
        as.numeric(0.2126 * lin[1, ] + 0.7152 * lin[2, ] + 0.0722 * lin[3, ])
    }
    ratio <- function(a, b) (pmax(a, b) + 0.05) / (pmin(a, b) + 0.05)
    L <- rel_lum(fills)
    ifelse(ratio(L, rel_lum("white")) >= ratio(L, rel_lum(dark)), "white", dark)
}

#' Population x marker phenotype heatmap
#'
#' @param mfi population_marker_mfi table
#' @param scale_by "marker" (row z-score, the annotation/validation view),
#'   "none" (raw arcsinh medians, comparable across populations within a marker
#'   but not between markers)
#' @param min_cells per-sample floor before a sample contributes to a cell
#' @param annotate_expected optional named list population -> character vector
#'   of markers the gate definition REQUIRES to be positive. Drawn as an outline
#'   on those cells, turning the figure into an explicit gate audit.
#' @param outfile Path to write the figure to.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `300`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @param scale_label Name of the scale the intensities are on, the run's
#'   `transform$label` ("asinh intensity", "logicle intensity"). Default
#'   `"asinh intensity"`.
#' @return invisibly, the data.frame behind the tiles (one row per population
#'   and marker), or `NULL` when there was nothing to draw. The figure is
#'   written to `outfile`.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' out <- tempfile(fileext = ".png")
#' fig_population_marker_heatmap(
#'     x$mfi,
#'     out,
#'     dpi = 100,
#'     annotate_expected = expected_positive_markers(x$spec)
#' )
#' file.exists(out)
#' @export
fig_population_marker_heatmap <- function(
    mfi,
    outfile,
    scale_by = c("marker", "none"),
    min_cells = 20L,
    annotate_expected = NULL,
    panel_label = "",
    dpi = 300,
    colors = fcs_colors(),
    scale_label = "asinh intensity"
) {
    scale_by <- match.arg(scale_by)
    if (is.null(mfi) || !nrow(mfi)) {
        return(invisible(NULL))
    }
    d <- qc_pass_rows(mfi)
    d <- d[
        is.finite(d$n_cells) &
            d$n_cells >= min_cells &
            is.finite(d$median_asinh),
        ,
        drop = FALSE
    ]
    if (!nrow(d)) {
        log_msg(
            "[fig] no QC-passing population x marker cell with ",
            min_cells,
            "+ cells, phenotype heatmap skipped"
        )
        return(invisible(NULL))
    }

    # Aggregate over samples with the MEDIAN of per-sample medians, not the mean
    # of pooled cells: the latter weights a deeply-acquired sample more heavily,
    # which is the same pooling mistake the DS test above exists to avoid.
    agg <- stats::aggregate(
        median_asinh ~ population + marker,
        d,
        stats::median
    )
    n_s <- stats::aggregate(sample_id ~ population + marker, d, function(x) {
        length(unique(x))
    })
    names(n_s)[3] <- "n_samples"
    agg <- merge(agg, n_s, by = c("population", "marker"), all.x = TRUE)

    agg$value <- agg$median_asinh
    legend_lab <- paste("median", scale_label)
    if (scale_by == "marker") {
        agg$value <- unsplit(
            lapply(split(agg$median_asinh, agg$marker), function(v) {
                s <- stats::sd(v)
                # A marker with no variation between populations is not evidence
                # of anything; centring it and dividing by ~0 would manufacture
                # extreme z-scores out of rounding. Report it flat and let the
                # reader see it is flat.
                if (!is.finite(s) || s < 1e-8) {
                    rep(0, length(v))
                } else {
                    (v - mean(v)) / s
                }
            }),
            agg$marker
        )
        legend_lab <- "z-score\n(within marker)"
    }

    # Order populations by overall brightness so related lineages land near each
    # other, and markers alphabetically so a reader can find one by name.
    pop_ord <- stats::aggregate(value ~ population, agg, mean)
    agg$population <- factor(
        agg$population,
        levels = pop_ord$population[order(-pop_ord$value)]
    )
    agg$marker <- factor(
        agg$marker,
        levels = sort(unique(as.character(agg$marker)))
    )

    lim <- max(abs(agg$value), na.rm = TRUE)
    if (!is.finite(lim) || lim <= 0) {
        lim <- 1
    }

    fig <- ggplot(agg, aes(population, marker, fill = value)) +
        geom_tile(colour = colors$tile_border, linewidth = 0.3)

    # Gate check: outline the cells that the definition requires to be positive.
    # If such a cell is not bright, the gate did not work as declared.
    if (!is.null(annotate_expected) && length(annotate_expected)) {
        exp_df <- do.call(
            rbind,
            lapply(names(annotate_expected), function(p) {
                mk <- intersect(annotate_expected[[p]], levels(agg$marker))
                if (!length(mk) || !p %in% levels(agg$population)) {
                    return(NULL)
                }
                data.frame(
                    population = p,
                    marker = mk,
                    stringsAsFactors = FALSE
                )
            })
        )
        if (!is.null(exp_df) && nrow(exp_df)) {
            exp_df$population <- factor(
                exp_df$population,
                levels = levels(agg$population)
            )
            exp_df$marker <- factor(exp_df$marker, levels = levels(agg$marker))
            fig <- fig +
                geom_tile(
                    data = exp_df,
                    aes(population, marker),
                    fill = NA,
                    colour = colors$gate_highlight,
                    linewidth = 0.8,
                    inherit.aes = FALSE
                )
        }
    }

    # Canvas width first: the subtitle has to be wrapped to a width that is
    # already known (see wrap_plot_text).
    w <- max(6.0, 0.42 * length(levels(agg$population)) + 3.4)
    h <- max(4.0, 0.28 * length(levels(agg$marker)) + 2.6)

    fig <- fig +
        scale_fill_gradient2(
            low = colors$heatmap_low,
            mid = colors$heatmap_mid,
            high = colors$heatmap_high,
            midpoint = if (scale_by == "marker") {
                0
            } else {
                stats::median(agg$value)
            },
            limits = if (scale_by == "marker") c(-lim, lim) else NULL,
            name = legend_lab
        ) +
        labs(
            x = NULL,
            y = NULL,
            title = paste0(
                "Marker intensity per population",
                if (nzchar(panel_label)) paste0(", ", panel_label) else ""
            ),
            subtitle = wrap_plot_text(
                paste0(
                    "Median of the sample medians (",
                    scale_label,
                    ")",
                    if (scale_by == "marker") {
                        ", as z-scores per marker"
                    } else {
                        ""
                    },
                    ".",
                    if (
                        !is.null(annotate_expected) && length(annotate_expected)
                    ) {
                        " Outlined tiles: markers that are positive by definition."
                    } else {
                        ""
                    }
                ),
                w,
                pt = 9.5
            ),
            caption = wrap_plot_text(
                paste0(
                    "Samples that passed QC, with at least ",
                    min_cells,
                    " cells of the population.\n",
                    "If an outlined tile is not bright, check the cut of that ",
                    "marker in ",
                    "thresholds_used.csv."
                ),
                w,
                pt = 7
            )
        ) +
        theme_cyto(colors = colors) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            axis.text.y = element_text(size = 8),
            panel.grid = element_blank(),
            plot.title.position = "plot",
            plot.subtitle = element_text(lineheight = 1.15),
            plot.caption = element_text(
                size = 7,
                hjust = 0,
                lineheight = 1.2,
                colour = colors$caption_text
            ),
            # Beside the heatmap, at its top, as every legend in the package is:
            # a key above the figure pushes the cells down and is read before
            # the thing it explains.
            legend.position = "right",
            legend.justification = "top",
            legend.direction = "vertical",
            legend.key.height = unit(26, "pt"),
            legend.key.width = unit(9, "pt"),
            legend.margin = margin(b = 2)
        )

    h <- h +
        0.16 *
            (lengths(regmatches(
                fig$labels$subtitle,
                gregexpr("\n", fig$labels$subtitle)
            )) +
                lengths(regmatches(
                    fig$labels$caption,
                    gregexpr("\n", fig$labels$caption)
                )))
    safe_ggsave(
        outfile,
        plot = fig,
        width = w,
        height = h,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg(
        "[fig] wrote ",
        outfile,
        " (",
        length(levels(agg$population)),
        " populations x ",
        length(levels(agg$marker)),
        " markers)"
    )
    invisible(agg)
}

#' Cohort composition heatmap ("confusion matrix")
#'
#' For each population, the share of its cells that comes from each cohort,
#' after scaling every cohort to the same number of cells. Without the scaling
#' the cohort with the most cells would dominate every population. With it, a
#' row that is not close to uniform shows a population that differs between
#' cohorts.
#'
#' The cells of all donors in a cohort are combined, so this figure is not a
#' test. The test per sample is shown in group_comparison.png.
#' @param cells Embedded cell table: one row per cell, carrying
#'   `umap_1`/`umap_2`, `sample_id`, `population_label` and one column per
#'   marker.
#' @param outfile Path to write the figure to.
#' @param group_col Name of the column holding the biological grouping (cohort).
#'   Default `"cohort"`.
#' @param pop_col Name of the column holding the population label. Default
#'   `"population_label"`.
#' @param norm_to Notional cell count each group is normalised to before shares
#'   are taken. Default `1000`.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `300`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return invisibly, the data.frame behind the tiles (one row per population
#'   and cohort), or `NULL` when there was nothing to draw. The figure is
#'   written to `outfile`.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' out <- tempfile(fileext = ".png")
#' fig_cohort_confusion(x$cells, out, dpi = 100)
#' file.exists(out)
#' @export
fig_cohort_confusion <- function(
    cells,
    outfile,
    group_col = "cohort",
    pop_col = "population_label",
    norm_to = 1000,
    panel_label = "",
    dpi = 300,
    colors = fcs_colors()
) {
    if (is.null(cells) || !nrow(cells)) {
        return(invisible(NULL))
    }
    if (!all(c(group_col, pop_col) %in% names(cells))) {
        return(invisible(NULL))
    }
    g <- as.character(cells[[group_col]])
    p <- as.character(cells[[pop_col]])
    ok <- !is.na(g) & nzchar(trimws(g)) & !is.na(p) & nzchar(trimws(p))
    if (!any(ok)) {
        return(invisible(NULL))
    }
    tb <- table(p[ok], g[ok])
    # Under --subsample rare the embedded cells carry their inverse inclusion
    # probability, and the shares are of the cells weighted back by it.
    if (
        "sampling_weight" %in%
            names(cells) &&
            all(is.finite(cells$sampling_weight[ok]))
    ) {
        ws <- tapply(
            cells$sampling_weight[ok],
            list(
                factor(p[ok], levels = rownames(tb)),
                factor(g[ok], levels = colnames(tb))
            ),
            sum
        )
        ws[is.na(ws)] <- 0
        tb[] <- ws
    }
    if (nrow(tb) < 1L || ncol(tb) < 2L) {
        log_msg(
            "[fig] fewer than 2 cohorts with labelled cells, confusion ",
            "heatmap skipped"
        )
        return(invisible(NULL))
    }
    # Equalise cohorts, then read each population as a composition over cohorts.
    eq <- sweep(tb, 2, colSums(tb), "/") * norm_to
    pct <- sweep(eq, 1, rowSums(eq), "/") * 100

    d <- as.data.frame(as.table(pct), stringsAsFactors = FALSE)
    names(d) <- c("population", "group", "pct")
    d <- d[is.finite(d$pct), , drop = FALSE]
    if (!nrow(d)) {
        return(invisible(NULL))
    }

    glev <- sort(unique(d$group))
    if (!is.null(reference_group()) && reference_group() %in% glev) {
        glev <- c(reference_group(), setdiff(glev, reference_group()))
    }
    d$group <- factor(d$group, levels = glev)
    # Order populations by how far they depart from an even split, so the most
    # cohort-skewed populations sit at the top where they will be read first.
    even <- 100 / length(glev)
    skew <- stats::aggregate(pct ~ population, d, function(v) {
        max(abs(v - even))
    })
    d$population <- factor(
        d$population,
        levels = skew$population[order(skew$pct)]
    )

    # Canvas size is decided before the plot is built, because the text has to
    # be wrapped to a width that is already known. Building first and sizing
    # after is what let the subtitle run off the edge.
    w <- max(5.0, 1.05 * length(glev) + 3.6)
    h <- max(3.6, 0.30 * length(levels(d$population)) + 2.4)

    # The scale is fixed to 0-100%. The brightest tile is then not read as 100%,
    # and the text colour below can be computed from the fill that ggplot draws.
    vopt <- colors$count_viridis %||% "D"
    d$.txt_col <- contrast_text_colour(d$pct, limits = c(0, 100), option = vopt)

    fig <- ggplot(d, aes(group, population, fill = pct)) +
        geom_tile(colour = colors$tile_border, linewidth = 0.3) +
        geom_text(
            aes(label = sprintf("%.0f", pct), colour = .txt_col),
            size = 2.6,
            fontface = "bold",
            show.legend = FALSE
        ) +
        scale_colour_identity() +
        scale_fill_viridis_c(
            option = vopt,
            limits = c(0, 100),
            name = "% of\npopulation"
        ) +
        labs(
            x = NULL,
            y = NULL,
            title = paste0(
                "Share of each population per group",
                if (nzchar(panel_label)) paste0(", ", panel_label) else ""
            ),
            subtitle = wrap_plot_text(
                paste0(
                    "All groups scaled to ",
                    norm_to,
                    " cells, so group size has no influence. Without a ",
                    "difference between the groups, each share is ",
                    sprintf("%.0f", even),
                    "%."
                ),
                w,
                pt = 9.5
            ),
            caption = wrap_plot_text(
                paste0(
                    "Descriptive, no test: the cells of all samples of a ",
                    "group are pooled.\n",
                    "The tests per sample are in group_comparison_stats.csv."
                ),
                w,
                pt = 7
            )
        ) +
        theme_cyto(colors = colors) +
        theme(
            panel.grid = element_blank(),
            axis.text.x = element_text(angle = 20, hjust = 1, size = 8),
            axis.text.y = element_text(size = 8),
            # Titles anchored to the FIGURE edge, not the panel edge: the y-axis
            # labels here are population names and eat well over an inch, all of
            # which was width the subtitle could not use.
            plot.title.position = "plot",
            plot.caption.position = "plot",
            plot.subtitle = element_text(lineheight = 1.15),
            plot.caption = element_text(
                size = 7,
                hjust = 0,
                lineheight = 1.2,
                colour = colors$caption_text
            )
        )

    # Wrapping adds lines, so the canvas has to grow to hold them or the figure
    # just crops in a different place.
    h <- h +
        0.16 *
            (lengths(regmatches(
                fig$labels$subtitle,
                gregexpr("\n", fig$labels$subtitle)
            )) +
                lengths(regmatches(
                    fig$labels$caption,
                    gregexpr("\n", fig$labels$caption)
                )))
    safe_ggsave(
        outfile,
        plot = fig,
        width = w,
        height = h,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg(
        "[fig] wrote ",
        outfile,
        " (",
        length(levels(d$population)),
        " populations x ",
        length(glev),
        " cohorts)"
    )
    invisible(d)
}

#' Markers that the definition of a population requires to be positive
#'
#' Feeds the heatmap's gate-audit outline. Reads the same `populations:` spec
#' the scoring uses, so the audit cannot drift from the definitions it audits.
#' `any_of` members are included: any one of them being bright satisfies the
#' gate, so all are legitimate places to look.
#' @param spec Population specification mapping population name to marker
#'   directions. See [default_population_spec()].
#' @return a named list with one character vector per population: the markers
#'   it is required to be positive for. Populations without one are left out;
#'   `NULL` for an empty `spec`.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' expected_positive_markers(x$spec)
#' @export
expected_positive_markers <- function(spec) {
    if (!length(spec)) {
        return(NULL)
    }
    out <- lapply(spec, function(rule) {
        if (!is.list(rule)) {
            return(character(0))
        }
        direct <- names(rule)[vapply(
            rule,
            function(v) {
                is.character(v) && length(v) == 1L && identical(v, "above")
            },
            logical(1)
        )]
        anyof <- character(0)
        if (!is.null(rule$any_of) && is.list(rule$any_of)) {
            # a member is one condition or a named set of them; the positive
            # markers of both kinds count
            flat <- unlist(lapply(names(rule$any_of), function(k) {
                v <- rule$any_of[[k]]
                if (is.list(v)) {
                    stats::setNames(as.character(unlist(v)), names(v))
                } else {
                    stats::setNames(as.character(v), k)
                }
            }))
            anyof <- names(flat)[flat == "above"]
        }
        setdiff(unique(c(direct, anyof)), "any_of")
    })
    out[vapply(out, length, integer(1)) > 0L]
}

#' Differential state by a moderated linear model (limma), beside the rank test
#'
#' At three samples per group the smallest exact rank-sum p is 0.10, so
#' no marker-state row can be significant whatever the effect. diffcyt-DS-limma
#' (Weber et al. 2019) instead fits one linear model per population x marker on
#' the per-sample values and moderates each variance towards the others
#' (empirical Bayes; Smyth 2004), which is possible here because there are many
#' population x marker features to borrow from. With a donor block the
#' within-donor correlation is estimated (`duplicateCorrelation`) and used.
#'
#' Two multiplicity adjustments are written: BH over every row of a comparison
#' (`p_adj_BH`), and the two-stage Benjamini-Bogomolov procedure (`p_adj_BB`):
#' populations are selected by BH on their Simes p, then markers are adjusted
#' by BH within each selected population at the level q R / F (R of F
#' populations selected); rows of populations not selected are NA.
#'
#' Opt-in (`--state-test limma`): the rank test stays the primary result until
#' both cohorts have been compared. A population's defining markers are left
#' out (as [stats_marker_state()] does when given the specification).
#'
#' @param mfi population_marker_mfi table.
#' @param group_of named vector, sample id to group.
#' @param reference reference group.
#' @param measure the per-sample value modelled. Default `"median_asinh"`.
#' @param min_cells per-sample floor on the population's cell count.
#' @param spec resolved specification, or NULL.
#' @param block named vector, sample id to donor, or NULL.
#' @return data.frame, or NULL.
#' @keywords internal
stats_marker_state_limma <- function(
    mfi,
    group_of,
    reference = NULL,
    measure = "median_asinh",
    min_cells = 20L,
    spec = NULL,
    block = NULL
) {
    if (!requireNamespace("limma", quietly = TRUE)) {
        stop(
            "--state-test limma needs the Bioconductor package limma",
            call. = FALSE
        )
    }
    d <- qc_pass_rows(mfi)
    if (is.null(d) || !nrow(d) || !measure %in% names(d)) {
        return(NULL)
    }
    d <- d[
        is.finite(d$n_cells) & d$n_cells >= min_cells & is.finite(d[[measure]]),
        ,
        drop = FALSE
    ]
    if (!is.null(spec) && length(spec)) {
        defm <- lapply(spec, function(dd) {
            expand_pair_markers(
                unique(c(
                    setdiff(names(dd), c("any_of", "parent")),
                    any_of_markers(dd[["any_of"]])
                )),
                spec
            )
        })
        is_def <- mapply(
            function(pp, mk) mk %in% (defm[[pp]] %||% character(0)),
            as.character(d$population),
            as.character(d$marker)
        )
        d <- d[!is_def, , drop = FALSE]
    }
    d$group <- unname(group_of[d$sample_id])
    d <- d[!is.na(d$group), , drop = FALSE]
    if (!nrow(d)) {
        return(NULL)
    }
    d$feature <- paste(d$population, d$marker, sep = "\r")
    sids <- sort(unique(d$sample_id))
    Y <- matrix(
        NA_real_,
        length(unique(d$feature)),
        length(sids),
        dimnames = list(sort(unique(d$feature)), sids)
    )
    Y[cbind(match(d$feature, rownames(Y)), match(d$sample_id, sids))] <- d[[
        measure
    ]]
    grp <- as.character(group_of[sids])
    if (length(unique(grp)) < 2L) {
        return(NULL)
    }
    if (is.null(reference) || !reference %in% grp) {
        reference <- sort(unique(grp))[1]
    }
    g <- stats::relevel(factor(grp), ref = reference)
    design <- stats::model.matrix(~g)
    # features with at least two values in each group
    ok <- apply(Y, 1, function(v) all(tapply(is.finite(v), g, sum) >= 2L))
    Y <- Y[ok, , drop = FALSE]
    if (!nrow(Y)) {
        return(NULL)
    }
    corr <- NA_real_
    donor <- NULL
    if (!is.null(block)) {
        donor <- as.character(block[sids])
        if (anyNA(donor) || length(unique(donor)) == length(donor)) {
            donor <- NULL
        }
    }
    fit <- if (!is.null(donor)) {
        dc <- limma::duplicateCorrelation(Y, design, block = donor)
        corr <- dc$consensus.correlation
        limma::lmFit(Y, design, block = donor, correlation = corr)
    } else {
        limma::lmFit(Y, design)
    }
    fit <- limma::eBayes(fit)
    rows <- list()
    for (j in seq(2L, ncol(design))) {
        tt <- limma::topTable(
            fit,
            coef = j,
            number = Inf,
            sort.by = "none",
            adjust.method = "BH"
        )
        pm <- do.call(rbind, strsplit(rownames(tt), "\r", fixed = TRUE))
        lev <- sub("^g", "", colnames(design)[j])
        out <- data.frame(
            population = pm[, 1],
            marker = pm[, 2],
            measure = measure,
            reference_group = reference,
            comparison_group = lev,
            delta = round(tt$logFC, 4),
            t = round(tt$t, 4),
            p_value = tt$P.Value,
            p_adj_BH = tt$adj.P.Val,
            test = paste0(
                "limma moderated t (empirical Bayes)",
                if (!is.null(donor)) {
                    paste0(", donor block, correlation ", round(corr, 3))
                } else {
                    ""
                }
            ),
            stringsAsFactors = FALSE
        )
        out$p_adj_BB <- benjamini_bogomolov(out$p_value, out$population)
        rows[[length(rows) + 1L]] <- out
    }
    res <- do.call(rbind, rows)
    res$significant_BH <- !is.na(res$p_adj_BH) & res$p_adj_BH < 0.05
    res[order(res$comparison_group, res$p_value), , drop = FALSE]
}

#' Two-stage FDR over families: Benjamini and Bogomolov (2014)
#'
#' Each family's Simes p; BH over the families; within each of the R selected
#' families of F, BH-adjusted p-values scaled by F / R (so comparing them with
#' q is BH at q R / F). Rows of unselected families are NA.
#' @param p p-values.
#' @param family family label per p-value.
#' @param q the level the families are selected at. Default 0.05.
#' @return adjusted p-values, NA outside the selected families.
#' @keywords internal
benjamini_bogomolov <- function(p, family, q = 0.05) {
    fams <- split(seq_along(p), family)
    simes <- vapply(
        fams,
        function(i) {
            v <- sort(p[i])
            v <- v[is.finite(v)]
            if (!length(v)) {
                return(NA_real_)
            }
            min(1, min(v * length(v) / seq_along(v)))
        },
        numeric(1)
    )
    sel <- names(simes)[is.finite(simes) & stats::p.adjust(simes, "BH") <= q]
    out <- rep(NA_real_, length(p))
    R <- length(sel)
    Fn <- sum(is.finite(simes))
    for (f in sel) {
        i <- fams[[f]]
        out[i] <- pmin(1, stats::p.adjust(p[i], "BH") * Fn / R)
    }
    out
}
