# 4. FIGURES
# =============================================================================

#' Default colours of the figures
#'
#' All figure functions take their colours from this list through `colors =
#' fcs_colors()`. The `colors:` block of a config replaces any of them; the
#' others keep these defaults.
#' @return a named list of colours: single colours for the parts of a figure
#'   and vectors for the palettes.
#' @examples
#' str(default_colors()[1:3])
#' @export
default_colors <- function() {
    list(
        # Discrete colours for populations, samples and groups; see
        # pop_palette() for how they were chosen. Bright, saturated, one hue
        # each, in the order of the colour wheel from red to pink, without
        # black, violet and grey. The smallest pairwise distance in CIE Lab
        # is 28.2 at full opacity; the closest pair is the two greens (#00B34A
        # / #00E0A0). Beyond nine colours pop_palette() uses hcl.colors().
        population_palette = c(
            "#E8112D",
            "#FF7A00",
            "#FFC800",
            "#8FD400",
            "#00B34A",
            "#00C2D1",
            "#0072F0",
            "#FF3D9E",
            "#00E0A0"
        ),
        # Colour of "Other CD45+". It is not part of population_palette (see
        # population_colours()), so no declared population can have it.
        other_grey = "#7A5C00",
        # Colours of the study groups in the multigraph overlay: the reference
        # first (green), then the other groups. They are fixed, so a colour
        # means the same group in every panel. The hues are far apart on the
        # colour wheel (green, red, purple, amber, blue, pink), because red,
        # orange and yellow are hard to tell apart with red-green colour
        # blindness.
        study_palette = c(
            "#00A651",
            "#E8112D",
            "#8E44E8",
            "#FFC800",
            "#0072F0",
            "#FF3D9E"
        ),
        # Sex, fixed everywhere it is drawn.
        sex_palette = c(male = "#00A651", female = "#E8112D"),
        # unfilled bar for the group_comparison reference
        reference_fill = "white",
        na_fill = "grey85", # tile with no value (fig_absolute_counts_qc)

        # Gating diagnostics (recon_diagnostics.png): leukocyte gate box outline
        # and the CD45 threshold's dashed line, same colour, they're the same
        # kind of "here is the derived cut" annotation. Also the polygon outline
        # in fig_gate_strategy(), which is the same annotation again: a derived
        # boundary drawn over the cells it was derived from.
        gate_highlight = "#D62728",

        # Colours of the learned gates (fig_gate_strategy): the population that
        # is explained, and grey for all other cells. In two strong colours a
        # dense background would hide the target cells.
        gate_target = "#E8112D",
        gate_nontarget = "grey75",

        # Threshold review flag (gating_qc.png): a valley-derived cut vs. one
        # that needed a fallback and should be checked (see
        # resolve_threshold()).
        threshold_ok = "grey20",
        threshold_review = "firebrick",

        # Structural chrome: bar/tile outlines, error bars, significance
        # brackets.
        bar_outline = "grey20",
        bracket = "black",
        tile_border = "white",

        # Theme text and gridlines (theme_cyto()) and figure-level caption text.
        grid_major = "grey90",
        axis_ticks = "grey30",
        subtitle_text = "grey35",
        caption_text = "grey30",
        label_text = "grey25",
        empty_panel_text = "grey40",

        # Continuous scales (viridis option names, see ?viridisLite::viridis).
        # hexbin/density figures: recon scatter, UMAP density
        density_viridis = "mako",
        # marker-intensity / covariate continuous UMAP colouring
        intensity_viridis = "magma",
        # fig_absolute_counts_qc heatmap (viridis default option)
        count_viridis = "D",

        # Diverging scale for values with a meaningful zero: the z-score per
        # marker in the phenotype heatmap, and the batch and threshold drift.
        # Blue and red around white. Not taken from study_palette, so that a
        # colour does not have two meanings.
        heatmap_low = "#0072F0",
        heatmap_mid = "#FFFFFF",
        heatmap_high = "#E8112D"
    )
}

#' Merge a --config `colors:` block over the defaults
#'
#' Colours that the config does not name keep their default.
#' @param cfg_colors The cfg colors.
#' @return the list of [default_colors()] with the colours of the config in
#'   place of the defaults.
#' @keywords internal
apply_color_config <- function(cfg_colors) {
    if (!length(cfg_colors)) {
        return(default_colors())
    }
    utils::modifyList(default_colors(), cfg_colors)
}

#' Discrete palette that stays distinguishable for many populations
#'
#' The colours are ordered so that the first n are well separated for every n.
#' They were compared in CIE Lab space at an opacity of 0.35 over white, as
#' points are drawn in a large UMAP: every pair is at least 9.2 units apart, and
#' every colour at least 16.4 from the grey of the remaining cells. The first
#' six are warm and the next three are bright cool colours. From the tenth
#' population on, colours come from hcl.colors().
#' @param n Number of items.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return a character vector of `n` colours.
#' @keywords internal
pop_palette <- function(n, colors = fcs_colors()) {
    base <- colors$population_palette
    # Spread over the palette for few categories. It is ordered by hue, so the
    # first three entries (red, orange, yellow) are hard to tell apart. Every
    # k-th entry is taken instead. Above about six categories the ordered
    # palette is used.
    if (n <= 0L) {
        return(character(0))
    }
    if (n <= length(base)) {
        if (n <= 6L) {
            idx <- unique(round(seq(1, length(base), length.out = n)))
            # Rounding can collide on small palettes; fall back rather than
            # return fewer colours than asked for.
            if (length(idx) == n) return(base[idx])
        }
        return(base[seq_len(n)])
    }
    c(base, grDevices::hcl.colors(n - length(base), "Dark 3"))
}

#' Fixed colours for sex and study group
#'
#' Sex and study group appear in many figures, so each keeps the same colours in
#' all of them. The reference group is green; it is set by run_cyraven() from
#' `--reference-group` (see set_reference_group()). Returns NULL for other
#' variables, which use pop_palette().
#' @param levels Character vector of factor levels.
#' @param reference The group every other group is compared against. Default
#'   `reference_group()`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return a character vector of colours named by level, or `NULL` when the
#'   labels are not of a known kind.
#' @keywords internal
semantic_colours <- function(
    levels,
    reference = reference_group(),
    colors = fcs_colors()
) {
    lv <- as.character(levels)
    if (!length(lv)) {
        return(NULL)
    }
    nm <- tolower(trimws(lv))
    sp <- colors$sex_palette %||% c(male = "#00A651", female = "#E8112D")
    if (all(nm %in% c("male", "female", "m", "f", "w", "man", "woman"))) {
        male <- unname(sp[["male"]])
        female <- unname(sp[["female"]])
        map <- c(
            male = male,
            m = male,
            man = male,
            female = female,
            f = female,
            w = female,
            woman = female
        )
        return(setNames(unname(map[nm]), lv))
    }
    # Study/cohort: the reference group anchors green, the rest take red then
    # purple in sorted order so the assignment is stable across figures and
    # runs.
    if (!is.null(reference) && length(reference) == 1L && reference %in% lv) {
        stp <- colors$study_palette %||%
            c("#00A651", "#E8112D", "#8E44E8", "#FFC800", "#0072F0", "#FF3D9E")
        ord <- c(reference, sort(setdiff(lv, reference)))
        # Do not recycle colours: two groups would have the same one. Beyond the
        # palette further hues are generated.
        if (length(ord) > length(stp)) {
            stp <- c(
                stp,
                grDevices::hcl.colors(length(ord) - length(stp), "Dark 3")
            )
        }
        return(setNames(stp[seq_along(ord)], ord)[lv])
    }
    NULL
}

population_colours <- function(
    levels,
    other_pattern = "^Other|unclassified",
    reference = reference_group(),
    colors = fcs_colors()
) {
    levels <- as.character(levels)
    # Pinned variables (sex, study) win over the palette, see
    # semantic_colours().
    sem <- semantic_colours(levels, reference = reference, colors = colors)
    if (!is.null(sem)) {
        return(sem)
    }
    is_other <- grepl(other_pattern, levels, ignore.case = TRUE)
    cols <- character(length(levels))
    cols[is_other] <- colors$other_grey
    n_real <- sum(!is_other)
    if (n_real) {
        cols[!is_other] <- pop_palette(n_real, colors = colors)
    }
    setNames(cols, levels)
}

#' Point size and opacity for a given number of cells
#'
#' A size that suits 200,000 cells cannot be seen at 3,000, and the reverse.
#' @param n Number of items.
#' @return a list with `size` and `alpha`.
#' @keywords internal
auto_point_aes <- function(n) {
    if (n <= 5000) {
        list(size = 0.85, alpha = 0.85)
    } else if (n <= 20000) {
        list(size = 0.55, alpha = 0.70)
    } else if (n <= 60000) {
        list(size = 0.35, alpha = 0.55)
    } else if (n <= 150000) {
        list(size = 0.22, alpha = 0.45)
    } else {
        list(size = 0.14, alpha = 0.35)
    }
}

#' UMAP coloured by a discrete variable
#' @param df The df.
#' @param colour_by The colour by.
#' @param title The title.
#' @param subtitle The subtitle.
#' @param point_size The point size.
#' @param alpha Significance threshold.
#' @param legend_rows The legend rows.
#' @param palette The palette.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return a ggplot object.
#' @keywords internal
umap_discrete <- function(
    df,
    colour_by,
    title = NULL,
    subtitle = NULL,
    point_size = NULL,
    alpha = NULL,
    legend_rows = NULL,
    palette = NULL,
    colors = fcs_colors()
) {
    d <- df[!is.na(df[[colour_by]]), ]
    .a <- auto_point_aes(nrow(d))
    if (is.null(point_size)) {
        point_size <- .a$size
    }
    if (is.null(alpha)) {
        alpha <- .a$alpha
    }
    lv <- sort(unique(as.character(d[[colour_by]])))
    # Put the catch-all last so it is drawn UNDER the real populations and sits
    # at the end of the legend: a large unclassified fraction must not paint
    # over the lineages it failed to classify.
    is_other <- grepl("^Other|unclassified", lv, ignore.case = TRUE)
    lv <- c(lv[!is_other], lv[is_other])
    d[[colour_by]] <- factor(as.character(d[[colour_by]]), levels = lv)
    cols <- if (is.null(palette)) {
        population_colours(lv, colors = colors)
    } else {
        palette
    }
    # Draw order: catch-all first (bottom), then real populations over it.
    d <- d[order(match(as.character(d[[colour_by]]), rev(lv))), , drop = FALSE]
    # Discrete colouring needs MORE opacity than a continuous scale: hue
    # identity is what the reader is matching against the legend, and a
    # semi-transparent point over white shifts its apparent hue toward the
    # background. Legend keys are drawn fully opaque and large enough to compare
    # against the plot.
    fig <- ggplot(d, aes(umap_1, umap_2, colour = .data[[colour_by]])) +
        geom_point(
            size = point_size * 1.15,
            alpha = min(1, alpha + 0.25),
            stroke = 0
        ) +
        scale_colour_manual(values = cols, drop = FALSE, name = NULL) +
        guides(
            colour = guide_legend(
                override.aes = list(size = 3.4, alpha = 1),
                nrow = legend_rows
            )
        ) +
        labs(title = title, subtitle = subtitle, x = "UMAP 1", y = "UMAP 2") +
        coord_equal() +
        theme_cyto(colors = colors)
    fig
}

#' UMAP coloured by a continuous variable (marker intensity or covariate)
#' @param df The df.
#' @param colour_by The colour by.
#' @param title The title.
#' @param subtitle The subtitle.
#' @param point_size The point size.
#' @param alpha Significance threshold.
#' @param limits Length-2 numeric vector giving the scale limits.
#' @param legend_name The legend name. Default `"asinh"`.
#' @param compact_bar The compact bar. Default `FALSE`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return a ggplot object.
#' @keywords internal
umap_continuous <- function(
    df,
    colour_by,
    title = NULL,
    subtitle = NULL,
    point_size = NULL,
    alpha = NULL,
    limits = NULL,
    legend_name = "asinh",
    compact_bar = FALSE,
    colors = fcs_colors()
) {
    d <- df[is.finite(df[[colour_by]]), ]
    .a <- auto_point_aes(nrow(d))
    if (is.null(point_size)) {
        point_size <- .a$size
    }
    if (is.null(alpha)) {
        alpha <- .a$alpha
    }
    if (is.null(limits)) {
        limits <- quantile(d[[colour_by]], c(0.01, 0.99), na.rm = TRUE)
    }
    # A colour range of zero width. When a marker is almost constant over the
    # cells drawn, its 1st and 99th percentile are equal, and ggplot stops
    # because `breaks` and `labels` have different lengths. The range is widened
    # by half a unit.
    limits <- as.numeric(limits)
    if (length(limits) != 2L || !all(is.finite(limits))) {
        limits <- c(0, 1)
    }
    if (limits[1L] == limits[2L]) {
        limits <- limits + c(-0.5, 0.5)
    }
    # compact_bar: a short horizontal bar labelled only with its two end values,
    # for use inside a small multi-panel grid where a full legend would not fit.
    # Built here rather than layered on afterwards, so only one colour scale is
    # ever added to the plot.
    sc <- if (compact_bar) {
        scale_colour_viridis_c(
            option = colors$intensity_viridis,
            limits = limits,
            oob = scales::squish,
            name = NULL,
            breaks = as.numeric(limits),
            labels = sprintf("%.1f", as.numeric(limits)),
            guide = guide_colourbar(
                barwidth = unit(2.6, "lines"),
                barheight = unit(0.35, "lines"),
                ticks = FALSE,
                direction = "horizontal",
                label.position = "bottom"
            )
        )
    } else {
        scale_colour_viridis_c(
            option = colors$intensity_viridis,
            limits = limits,
            oob = scales::squish,
            name = legend_name
        )
    }
    fig <- ggplot(d, aes(umap_1, umap_2, colour = .data[[colour_by]])) +
        geom_point(size = point_size, alpha = alpha, stroke = 0) +
        sc +
        labs(title = title, subtitle = subtitle, x = "UMAP 1", y = "UMAP 2") +
        coord_equal() +
        theme_cyto(colors = colors)
    fig
}

#' Population + sample + covariate colouring panel set
#'
#' The main UMAP figure of one panel group: one embedding of all samples,
#' coloured by population, by sample and by each patient covariate.
#' @param cells data.frame with umap_1, umap_2, population_label, sample_id and
#'   optionally covariate columns.
#' @param covariates character vector of covariate column names to render if
#'   present and non-constant.
#' @param outfile Path to write the figure to.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param feature_cols The feature cols. Default `character(0)`.
#' @param width Figure width in inches. Default `15`.
#' @param height Figure height in inches. Default `11`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `300`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return the composed patchwork object (also written to `outfile`).
#' @param covariates NULL (default) to find the covariates in the joined table,
#'   or a character vector that names them.
#'
#'   By default every column of the sample sheet or patient table that varies
#'   between cells is drawn. Coordinates, gate columns and marker intensities
#'   are excluded.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' out <- tempfile(fileext = ".png")
#' p <- fig_umap_overview(
#'     x$cells,
#'     out,
#'     covariates = c("cohort", "day"),
#'     dpi = 100
#' )
#' file.exists(out)
#' @export
fig_umap_overview <- function(
    cells,
    outfile,
    panel_label = "",
    covariates = NULL,
    feature_cols = character(0),
    width = 15,
    height = 11,
    dpi = 300,
    colors = fcs_colors()
) {
    if (is.null(covariates)) {
        structural <- c(
            "umap_1",
            "umap_2",
            "population_label",
            "sample_id",
            "panel",
            "event_index",
            "file_event",
            "file",
            "is_control",
            "patient_id_matched",
            feature_cols
        )
        cand <- setdiff(names(cells), structural)
        # Keep only columns that vary and are not near-unique free text (a
        # per-cell identifier or a comment column produces a legend with one key
        # per sample).
        covariates <- cand[vapply(
            cand,
            function(cv) {
                v <- cells[[cv]]
                u <- unique(v[!is.na(v)])
                length(u) >= 2L && (is.numeric(v) || length(u) <= 12L)
            },
            logical(1)
        )]
        # patient_id last: useful but usually the busiest legend, and it is
        # exempt from the level cap above (many patients is expected, not a sign
        # of free text).
        if (
            "patient_id" %in%
                names(cells) &&
                length(unique(cells$patient_id[!is.na(cells$patient_id)])) >= 2L
        ) {
            covariates <- c(setdiff(covariates, "patient_id"), "patient_id")
        }
        covariates <- unique(covariates)
        log_msg(
            "  covariate panels: ",
            if (length(covariates)) {
                paste(covariates, collapse = ", ")
            } else {
                "none"
            }
        )
    }
    plots <- list()
    if ("population_label" %in% names(cells)) {
        npop <- length(unique(cells$population_label))
        plots[["pop"]] <- umap_discrete(
            cells,
            "population_label",
            title = "Gated population",
            subtitle = paste0(
                format(nrow(cells), big.mark = ","),
                " CD45+ cells, ",
                npop,
                " labels"
            ),
            legend_rows = ceiling(npop / 3),
            colors = colors
        )
    }
    # A one-level discrete panel carries no information (every point one colour)
    # and wastes half the figure. Batches with a single stained sample per panel
    # are common, so skip rather than render it.
    if ("sample_id" %in% names(cells) && length(unique(cells$sample_id)) > 1L) {
        nsmp <- length(unique(cells$sample_id))
        # No key for many samples. patchwork gives every panel an equal share of
        # the canvas including its legend, and a key with a hundred names would
        # leave almost no room for the UMAP. Above this number of samples the
        # key is replaced by the number of samples. The panel still shows
        # whether the samples mix. cells_umap.csv holds the sample of each cell.
        .smp_cap <- 40L
        # Below that number the key has a limited number of rows and grows in
        # columns (ten samples in one, twenty in two), because a key taller than
        # its panel is cut off at the edges of the canvas.
        .cnt <- table(cells$sample_id)
        .per <- if (length(unique(as.integer(.cnt))) == 1L) {
            "equal cells per sample"
        } else {
            sprintf(
                "%s to %s cells per sample",
                format(min(.cnt), big.mark = ","),
                format(max(.cnt), big.mark = ",")
            )
        }
        .p <- umap_discrete(
            cells,
            "sample_id",
            title = "Sample",
            subtitle = if (nsmp > .smp_cap) {
                paste0(
                    format(nsmp, big.mark = ","),
                    " samples, ",
                    .per,
                    "; key omitted at this count, see cells_umap.csv"
                )
            } else {
                .per
            },
            legend_rows = min(10L, nsmp),
            colors = colors
        )
        if (nsmp > .smp_cap) {
            .p <- .p + theme(legend.position = "none")
        }
        plots[["sample"]] <- .p
    }
    for (cv in covariates) {
        if (!cv %in% names(cells)) {
            next
        }
        v <- cells[[cv]]
        if (all(is.na(v)) || length(unique(v[!is.na(v)])) < 2L) {
            next
        }
        plots[[cv]] <- if (is.numeric(v)) {
            umap_continuous(
                cells,
                cv,
                title = pretty_label(cv),
                legend_name = pretty_label(cv),
                colors = colors
            )
        } else {
            # The legend has at most ten rows and continues in further columns,
            # so that it fits the height of the panel.
            umap_discrete(
                cells,
                cv,
                title = pretty_label(cv),
                colors = colors,
                legend_rows = min(
                    10L,
                    length(unique(stats::na.omit(cells[[cv]])))
                )
            )
        }
    }
    if (!length(plots)) {
        warning("[fig] nothing to plot")
        return(invisible(NULL))
    }
    fig <- patchwork::wrap_plots(plots, ncol = min(2L, length(plots))) +
        patchwork::plot_annotation(
            title = paste0(
                "Shared CD45+ UMAP",
                if (nzchar(panel_label)) paste0(", ", panel_label) else ""
            ),
            theme = theme(plot.title = element_text(face = "bold", size = 14))
        )
    safe_ggsave(
        outfile,
        plot = fig,
        width = width,
        height = height,
        dpi = dpi,
        limitsize = FALSE
    )
    message("[fig] wrote ", outfile)
    invisible(fig)
}

#' One large UMAP coloured by population, with the names on the map
#'
#' A single panel. Every population has its own colour and its name at its
#' median position. The key beside the panel gives the share of the embedded
#' cells in each population.
#'
#' @param cells Embedded cell table with `umap_1`, `umap_2`, `population_label`.
#' @param outfile Path to write the figure to.
#' @param panel_label Panel name for the title. Default `""`.
#' @param width,height Size in inches. Defaults `11` and `8.5`.
#' @param dpi Resolution. Default `300`.
#' @param colors Named list of colours. Default `fcs_colors()`.
#' @return The ggplot object, invisibly.
#' @keywords internal
fig_umap_populations <- function(
    cells,
    outfile,
    panel_label = "",
    width = 11,
    height = 8.5,
    dpi = 300,
    colors = fcs_colors()
) {
    if (
        !all(c("umap_1", "umap_2", "population_label") %in% names(cells)) ||
            !nrow(cells)
    ) {
        return(invisible(NULL))
    }
    n <- table(cells$population_label)
    # Shares weighted back under --subsample rare, as umap_composition.png does.
    wtd <- "sampling_weight" %in%
        names(cells) &&
        all(is.finite(cells$sampling_weight))
    sh <- if (wtd) {
        ws <- tapply(
            cells$sampling_weight,
            factor(cells$population_label, levels = names(n)),
            sum
        )
        as.numeric(ws) / sum(ws)
    } else {
        as.numeric(n) / sum(n)
    }
    keylab <- stats::setNames(
        sprintf("%s  (%.1f%%)", names(n), 100 * sh),
        names(n)
    )
    fig <- umap_discrete(
        cells,
        "population_label",
        colors = colors,
        point_size = auto_point_aes(nrow(cells))$size * 1.6,
        title = paste0(
            "Gated populations on the shared CD45+ UMAP",
            if (nzchar(panel_label)) paste0(", ", panel_label) else ""
        ),
        subtitle = paste0(
            format(nrow(cells), big.mark = ","),
            " cells; names at each population's median position, ",
            if (wtd) {
                "share of the cells (weighted back from the rare-enriched draw) in the key"
            } else {
                "share of the embedded cells in the key"
            }
        )
    ) +
        scale_colour_manual(
            values = population_colours(names(n), colors = colors),
            labels = keylab,
            name = NULL,
            drop = FALSE
        ) +
        theme(legend.position = "right", legend.justification = "top")
    # Names at the median, skipping populations too small to place one reliably.
    big <- names(n)[
        as.numeric(n) >= max(30, 0.002 * sum(n)) &
            !grepl("^Other|unclassified", names(n), ignore.case = TRUE)
    ]
    if (length(big)) {
        ctr <- do.call(
            rbind,
            lapply(big, function(l) {
                d <- cells[cells$population_label == l, , drop = FALSE]
                data.frame(
                    lab = l,
                    umap_1 = stats::median(d$umap_1),
                    umap_2 = stats::median(d$umap_2)
                )
            })
        )
        # Nudge labels apart where two would overprint: populations that share
        # an island (dendritic cells inside the monocytes, for example) have
        # medians a few points apart. Each label is moved down, in median order,
        # until it clears every label already placed.
        xr <- diff(range(cells$umap_1))
        yr <- diff(range(cells$umap_2))
        # A name wider than the room beside its median is moved in, or the panel
        # edge cuts it off. A character takes about 1.1% of the panel's width.
        hw <- pmin(0.0055 * nchar(ctr$lab), 0.5) * xr
        lim <- range(cells$umap_1)
        ctr$umap_1 <- pmin(pmax(ctr$umap_1, lim[1] + hw), lim[2] - hw)
        ctr <- ctr[order(-ctr$umap_2), , drop = FALSE]
        for (i in seq_len(nrow(ctr))[-1]) {
            for (j in seq_len(i - 1L)) {
                while (
                    abs(ctr$umap_1[i] - ctr$umap_1[j]) < 0.16 * xr &&
                        abs(ctr$umap_2[i] - ctr$umap_2[j]) < 0.035 * yr
                ) {
                    ctr$umap_2[i] <- ctr$umap_2[i] - 0.01 * yr
                }
            }
        }
        halo <- 0.06 * diff(range(cells$umap_1)) / 20
        for (o in list(c(1, 1), c(1, -1), c(-1, 1), c(-1, -1))) {
            fig <- fig +
                geom_text(
                    data = ctr,
                    aes(
                        umap_1 + o[1] * halo,
                        umap_2 + o[2] * halo,
                        label = lab
                    ),
                    inherit.aes = FALSE,
                    size = 3.4,
                    fontface = "bold",
                    colour = "white"
                )
        }
        fig <- fig +
            geom_text(
                data = ctr,
                aes(umap_1, umap_2, label = lab),
                inherit.aes = FALSE,
                size = 3.4,
                fontface = "bold",
                colour = colors$label_text
            )
    }
    safe_ggsave(outfile, plot = fig, width = width, height = height, dpi = dpi)
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}

#' Combined + per-group UMAP small multiples
#'
#' For each colouring of fig_umap_overview() (gated population, sample and the
#' covariates found, without the group column itself), one row of facets: "All
#' samples" first, then one facet per group with the cells of that group.
#'
#' Each row is one ggplot object with one colour scale and one legend. The cells
#' are repeated under the level "All samples", so a population keeps its colour
#' in every facet, also where it is missing from one group. All facets share the
#' same axes.
#'
#' @param cells data.frame with umap_1, umap_2, population_label, sample_id,
#'   and the resolved group column.
#' @param group_col column in `cells` defining the groups (e.g. "cohort").
#'   Returns NULL (writes nothing) when it resolves to fewer than 2 groups,
#'   there is nothing to compare side by side.
#' @param outfile Path to write the figure to.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param covariates Column names in the patient table to screen as confounders.
#' @param feature_cols The feature cols. Default `character(0)`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `200`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' out <- tempfile(fileext = ".png")
#' fig_umap_overview_by_group(x$cells, out, group_col = "cohort", dpi = 100)
#' file.exists(out)
#' @export
fig_umap_overview_by_group <- function(
    cells,
    outfile,
    group_col,
    panel_label = "",
    covariates = NULL,
    feature_cols = character(0),
    dpi = 200,
    colors = fcs_colors()
) {
    if (!group_col %in% names(cells)) {
        return(invisible(NULL))
    }
    d0 <- cells[
        !is.na(cells[[group_col]]) & nzchar(as.character(cells[[group_col]])),
        ,
        drop = FALSE
    ]
    groups <- sort(unique(as.character(d0[[group_col]])))
    if (length(groups) < 2L) {
        return(invisible(NULL))
    }
    n_facet <- length(groups) + 1L

    d_all <- d0
    d_all[[group_col]] <- "All samples"
    dd <- rbind(d_all, d0)
    dd[[group_col]] <- factor(
        dd[[group_col]],
        levels = c("All samples", groups)
    )
    rm(d_all)

    if (is.null(covariates)) {
        structural <- c(
            "umap_1",
            "umap_2",
            "population_label",
            "sample_id",
            "panel",
            "event_index",
            "file_event",
            "file",
            "is_control",
            "patient_id_matched",
            group_col,
            feature_cols
        )
        cand <- setdiff(names(d0), structural)
        covariates <- cand[vapply(
            cand,
            function(cv) {
                v <- d0[[cv]]
                u <- unique(v[!is.na(v)])
                length(u) >= 2L && (is.numeric(v) || length(u) <= 12L)
            },
            logical(1)
        )]
        if (
            "patient_id" %in%
                names(d0) &&
                length(unique(d0$patient_id[!is.na(d0$patient_id)])) >= 2L
        ) {
            covariates <- c(setdiff(covariates, "patient_id"), "patient_id")
        }
        covariates <- unique(covariates)
    }

    # Long group names wrap onto 2-3 lines
    # inside the facet strip instead of overflowing into neighbouring panels.
    # Appended to whatever umap_discrete()/umap_continuous() already builds,
    # facet is orthogonal to coord/scale/geom, so `+`-ing it on top is safe.
    facet_row <- list(
        facet_wrap(
            vars(.data[[group_col]]),
            nrow = 1,
            labeller = label_wrap_gen(width = 16)
        ),
        theme(
            plot.title = element_text(size = 10, face = "bold"),
            strip.text = element_text(size = 7.5)
        )
    )

    row_plots <- list()
    add_row <- function(key, g) row_plots[[key]] <<- g

    # umap_discrete() and umap_continuous() are used here as well: they remove
    # NA, set the size and opacity of the points for the number of cells, and
    # draw "Other CD45+" below the populations and last in the legend. They
    # receive the rows of all facets, so the colour scale is the same in every
    # facet.
    if ("population_label" %in% names(dd)) {
        add_row(
            "Gated population",
            umap_discrete(
                dd,
                "population_label",
                title = "Gated population",
                colors = colors
            ) +
                facet_row
        )
    }

    if ("sample_id" %in% names(dd) && length(unique(d0$sample_id)) > 1L) {
        # No legend on this row: sample identity is local to whichever group a
        # sample belongs to (colours are assigned once across all samples so
        # they don't collide, but a 20+ entry legend for "which sample is which"
        # is not the question this row answers). It answers "does one sample
        # dominate a cluster inside its own group", visible without one.
        add_row(
            "Sample",
            umap_discrete(dd, "sample_id", title = "Sample", colors = colors) +
                facet_row +
                theme(legend.position = "none")
        )
    }

    for (cv in covariates) {
        if (!cv %in% names(dd)) {
            next
        }
        v <- dd[[cv]]
        if (all(is.na(v)) || length(unique(v[!is.na(v)])) < 2L) {
            next
        }
        add_row(
            pretty_label(cv),
            (if (is.numeric(v)) {
                umap_continuous(
                    dd,
                    cv,
                    title = pretty_label(cv),
                    legend_name = NULL,
                    colors = colors
                )
            } else {
                umap_discrete(dd, cv, title = pretty_label(cv), colors = colors)
            }) +
                facet_row
        )
    }
    if (!length(row_plots)) {
        return(invisible(NULL))
    }

    n_by_group <- table(dd[[group_col]])
    fig <- patchwork::wrap_plots(row_plots, ncol = 1) +
        patchwork::plot_annotation(
            title = paste0(
                "Shared CD45+ UMAP: all samples and per group",
                if (nzchar(panel_label)) paste0(", ", panel_label) else ""
            ),
            subtitle = paste(
                "First column: all groups. Other columns: the cells of one",
                "group, at the same positions."
            ),
            caption = paste0(
                "n = ",
                paste(
                    sprintf(
                        "%s: %s",
                        names(n_by_group),
                        format(as.integer(n_by_group), big.mark = ",")
                    ),
                    collapse = ", "
                ),
                " cells"
            ),
            theme = theme(
                plot.title = element_text(face = "bold", size = 13),
                plot.subtitle = element_text(size = 8),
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
        width = max(7, 2.9 * n_facet + 2.2),
        height = 3.3 * length(row_plots) + 1.4,
        dpi = dpi,
        limitsize = FALSE
    )
    message(
        "[fig] wrote ",
        outfile,
        " (",
        length(row_plots),
        " colouring(s) x ",
        n_facet,
        " facets)"
    )
    invisible(fig)
}

#' Turn a snake_case column name into a readable axis/panel label
#' @param x A vector of values.
#' @return a character vector.
#' @keywords internal
pretty_label <- function(x) {
    x <- gsub("_", " ", x)
    paste0(toupper(substring(x, 1, 1)), substring(x, 2))
}

#' Marker-expression grid over the shared embedding
#'
#' One small UMAP per marker, coloured by the transformed intensity. A lineage
#' marker should be bright in one coherent region. Markers that are spread
#' evenly over the map mean that the embedding is driven by noise.
#' @param cells data.frame with umap_1/umap_2 plus one column per marker.
#' @param markers character vector of marker column names to render.
#' @param outfile Path to write the figure to.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param ncol Number of panel columns; NULL computes one that keeps the canvas
#'   roughly square.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `300`.
#' @param panel_size The panel size. Default `2.5`.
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
#' out <- tempfile(fileext = ".png")
#' fig_marker_grid(x$cells, c("CD3", "CD4", "CD8", "CD19"), out, dpi = 100)
#' file.exists(out)
#' @export
fig_marker_grid <- function(
    cells,
    markers,
    outfile,
    panel_label = "",
    ncol = NULL,
    dpi = 300,
    panel_size = 2.5,
    colors = fcs_colors(),
    scale_label = "asinh intensity"
) {
    markers <- markers[markers %in% names(cells)]
    if (!length(markers)) {
        warning("[fig] no markers to grid")
        return(invisible(NULL))
    }
    ncol <- if (is.null(ncol)) ceiling(sqrt(length(markers))) else ncol
    nrow <- ceiling(length(markers) / ncol)
    # grid panels are small, so shrink one notch below the standalone size
    ps <- auto_point_aes(nrow(cells))$size * 0.7
    # Each panel has its own colour bar with the lowest and highest value of the
    # marker. The panels do not share a scale: each is clipped to its own 1st to
    # 99th percentile, because markers differ widely in brightness.
    plots <- lapply(markers, function(m) {
        umap_continuous(
            cells,
            m,
            title = m,
            point_size = ps,
            compact_bar = TRUE,
            colors = colors
        ) +
            theme(
                legend.position = "right",
                legend.margin = margin(t = -4, b = 0),
                legend.text = element_text(size = 6),
                axis.title = element_blank(),
                axis.text = element_blank(),
                plot.title = element_text(size = 9)
            )
    })
    fig <- patchwork::wrap_plots(plots, ncol = ncol) +
        patchwork::plot_annotation(
            title = paste0(
                "Marker intensity on the shared UMAP",
                if (nzchar(panel_label)) paste0(", ", panel_label) else ""
            ),
            subtitle = paste0(
                scale_label,
                ". Each panel has its own colour scale (1st to 99th ",
                "percentile of the marker).\nDo not compare colours between ",
                "panels."
            ),
            theme = theme(
                plot.title = element_text(face = "bold", size = 13),
                plot.subtitle = element_text(size = 9)
            )
        )
    safe_ggsave(
        outfile,
        plot = fig,
        width = ncol * panel_size + 0.5,
        height = nrow * (panel_size + 0.28) + 1.2,
        dpi = dpi,
        limitsize = FALSE
    )
    message("[fig] wrote ", outfile, " (", length(markers), " markers)")
    invisible(fig)
}

#' Categorical columns worth splitting a per-marker UMAP by
#'
#' A cohort usually has several categories of interest, such as timepoint,
#' phenotype and sex, so all of them are used and not only `--group-column`.
#'
#' Left out are numeric columns (an age would give one facet per value),
#' identifiers (`sample_id`, `patient_id`, `file`), and columns with more than
#' `max_levels` levels, whose facets would be too narrow to read.
#'
#' @param cells Embedded cell table.
#' @param feature_cols Marker columns, excluded from consideration.
#' @param max_levels Most distinct values a column may have and still be split
#'   by.
#' @param max_cols The largest number of categories to draw. The ones left out
#'   are returned in the `skipped` attribute.
#' @return Character vector of column names, with a `skipped` attribute.
#' @keywords internal
marker_facet_cols <- function(
    cells,
    feature_cols = character(0),
    max_levels = 8L,
    max_cols = 4L
) {
    structural <- c(
        "umap_1",
        "umap_2",
        "population_label",
        "sample_id",
        "panel",
        "event_index",
        "file_event",
        "file",
        "is_control",
        "patient_id_matched",
        "patient_id",
        feature_cols
    )
    cand <- setdiff(names(cells), structural)
    ok <- cand[vapply(
        cand,
        function(cv) {
            v <- cells[[cv]]
            if (is.numeric(v)) {
                return(FALSE)
            }
            u <- unique(v[!is.na(v)])
            length(u) >= 2L && length(u) <= max_levels
        },
        logical(1)
    )]
    skipped <- if (length(ok) > max_cols) {
        ok[-seq_len(max_cols)]
    } else {
        character(0)
    }
    structure(utils::head(ok, max_cols), skipped = skipped)
}

#' One UMAP per marker, pooled and split by every category present
#'
#' Shows whether a marker is brighter, or located elsewhere, in one group.
#' `umap_<marker>.png` pools every sample, and `umap_<marker>_by_<category>.png`
#' splits it by one category. Every category in the table is drawn, not only the
#' group column; see [marker_facet_cols()].
#'
#' Within a file all facets share one colour scale, clipped to the 1st to 99th
#' percentile of the cells drawn, so a difference in colour is a difference in
#' intensity. The scale is not shared between files. The density of points can
#' be compared between facets because the embedding draws the same number of
#' cells from every sample where enough are available; see [plan_subsample()].
#' @param cells Data frame of embedded cells with `umap_1`, `umap_2`, the marker
#'   columns and any category columns.
#' @param markers Character vector of marker columns to draw.
#' @param outdir Directory to write into; created if absent.
#' @param group_col Category column to draw first, normally the run's
#'   `--group-column`. Further categories are detected automatically. NULL is
#'   fine: detection still runs. A column resolving to one level is skipped.
#' @param panel_label Marker-panel name added to each title; empty for none.
#'   Default `""`.
#' @param dpi Resolution in dots per inch. Default `170`.
#' @param colors Named list of colours; defaults to the package palette. Default
#'   `fcs_colors()`.
#' @param scale_label Name of the scale the intensities are on, the run's
#'   `transform$label` ("asinh intensity", "logicle intensity"). Default
#'   `"asinh intensity"`.
#' @return Character vector of the files written, invisibly.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' files <- fig_marker_umaps_by_group(
#'     x$cells,
#'     c("CD3", "CD38"),
#'     tempfile("umaps"),
#'     group_col = "cohort",
#'     dpi = 100
#' )
#' basename(files)
#' @export
fig_marker_umaps_by_group <- function(
    cells,
    markers,
    outdir,
    group_col = NULL,
    panel_label = "",
    dpi = 170,
    colors = fcs_colors(),
    scale_label = "asinh intensity"
) {
    markers <- markers[markers %in% names(cells)]
    if (!length(markers) || !nrow(cells)) {
        return(invisible(character(0)))
    }

    # Every category, not only --group-column. The group column comes first if
    # it has more than one level; the others are detected. A column that is
    # absent, all NA or has one level is left out.
    .cap <- 4L
    auto <- marker_facet_cols(cells, feature_cols = markers, max_cols = .cap)
    cats <- unique(c(
        if (!is.null(group_col) && group_col %in% names(cells)) group_col,
        as.character(auto),
        attr(auto, "skipped")
    ))
    cats <- cats[vapply(
        cats,
        function(cv) {
            length(unique(stats::na.omit(cells[[cv]]))) > 1L
        },
        logical(1)
    )]
    # Cap after the group column is prepended, not before, or a run naming a
    # category that detection ranked fifth would draw five and quietly exceed
    # it. The group column keeps its place at the front either way.
    dropped <- if (length(cats) > .cap) cats[-seq_len(.cap)] else character(0)
    cats <- utils::head(cats, .cap)
    if (length(dropped)) {
        log_msg(
            "  NOTE marker UMAPs: ",
            length(cats),
            " categor(y/ies) drawn (",
            paste(cats, collapse = ", "),
            "); not splitting by ",
            paste(dropped, collapse = ", "),
            " -- past the cap of ",
            .cap,
            ". Name one with --group-column to move it to the front."
        )
    }

    dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
    # The pooled figure is faceted by a constant, so it has the same strip and
    # border as the split ones. Added after `cats` is resolved, so it is not
    # taken for a category.
    cells$.pooled <- "All samples"
    ps <- auto_point_aes(nrow(cells))$size * 0.8
    written <- character(0)
    # Keep subtitles short: they are not wrapped and are cut off at the edge (96
    # characters did not fit 6.2 inches).
    #
    # The number of columns is computed here and passed to facet_wrap(), so that
    # the layout and the size of the canvas agree. Up to five levels are drawn
    # in one row; beyond that rows are added.
    .grid <- function(nlev) {
        nc <- if (nlev <= 5L) nlev else ceiling(nlev / 2L)
        list(ncol = nc, nrow = ceiling(nlev / nc))
    }
    .draw <- function(m, by) {
        ttl <- paste0(
            m,
            if (!is.null(by)) paste0(" by ", by) else "",
            if (nzchar(panel_label)) paste0(", ", panel_label) else ""
        )
        sub <- if (!is.null(by)) {
            "one embedding split by group; colour scale shared across panels"
        } else {
            # The strip now says "All samples", so repeating it here would label
            # the same fact twice; what is left is the part the strip cannot
            # carry.
            paste0(
                "colour is ",
                scale_label,
                ", clipped to the 1st-99th percentile"
            )
        }
        p <- umap_continuous(
            cells,
            m,
            title = ttl,
            subtitle = sub,
            point_size = ps,
            legend_name = m,
            colors = colors
        )
        # A border between the panels and a title on each. All facets show the
        # same embedding, and without a border they can look like one plot. The
        # border is not part of theme_cyto(), because it would then apply to
        # every figure.
        fby <- if (is.null(by)) ".pooled" else by
        nlev <- if (is.null(by)) {
            1L
        } else {
            length(unique(stats::na.omit(cells[[by]])))
        }
        p +
            facet_wrap(vars(.data[[fby]]), ncol = .grid(nlev)$ncol) +
            theme(
                panel.border = element_rect(
                    colour = colors$axis_ticks,
                    fill = NA,
                    linewidth = 0.4
                ),
                panel.spacing = grid::unit(0.7, "lines"),
                strip.background = element_rect(
                    fill = colors$grid_major,
                    colour = NA
                )
            )
    }
    written <- c(
        written,
        unlist(
            figure_lapply(markers, function(m) {
                written <- character(0)
                msafe <- gsub("[^A-Za-z0-9]+", "_", m)
                # The pooled panel is always written. Each facet of a split
                # figure holds a part of the cells, and umap_markers.png shows
                # every marker at a small size.
                f1 <- out_file(outdir, sprintf("umap_%s.png", msafe))
                safe_ggsave(
                    f1,
                    plot = .draw(m, NULL),
                    width = 7,
                    height = 4.2,
                    dpi = dpi,
                    limitsize = FALSE
                )
                written <- c(written, f1)
                for (cv in cats) {
                    nlev <- length(unique(stats::na.omit(cells[[cv]])))
                    f2 <- out_file(
                        outdir,
                        sprintf(
                            "umap_%s_by_%s.png",
                            msafe,
                            gsub("[^A-Za-z0-9]+", "_", cv)
                        )
                    )
                    .g <- .grid(nlev)
                    # The single-row height is pinned to the value it has always
                    # had, so every split that fits in one row, which is every
                    # cohort this package has been run on, keeps exactly the
                    # geometry it had before the grid was made to agree with the
                    # canvas. Only a split that needs a second row gets a taller
                    # figure, and before this change those were the ones being
                    # drawn wrong.
                    safe_ggsave(
                        f2,
                        plot = .draw(m, cv),
                        width = max(7.6, 3.1 * .g$ncol + 1.4),
                        height = if (.g$nrow == 1L) {
                            4.2
                        } else {
                            3.4 * .g$nrow + 0.9
                        },
                        dpi = dpi,
                        limitsize = FALSE
                    )
                    written <- c(written, f2)
                }
                written
            }),
            use.names = FALSE
        )
    )
    log_msg(
        "  [fig] ",
        basename(outdir),
        "/: ",
        length(markers),
        " marker(s) pooled",
        if (length(cats)) {
            paste0(
                " + split by ",
                paste(
                    sprintf(
                        "%s (%d)",
                        cats,
                        vapply(
                            cats,
                            function(cv) {
                                length(unique(stats::na.omit(cells[[cv]])))
                            },
                            integer(1)
                        )
                    ),
                    collapse = ", "
                )
            )
        } else {
            "; no category resolved"
        },
        "; ",
        length(written),
        " file(s)"
    )
    invisible(written)
}

#' Per-sample (or per-group) density comparison over the shared embedding
#'
#' The two-dimensional density of the same embedding, side by side, shows where
#' a sample or group has more or fewer cells. `facet_by = "sample_id"` (the
#' default) gives the QC figure per sample; the group column gives the
#' comparison of the groups.
#' @param facet_by any column present in `cells`, sample_id, cohort, or any
#'   other covariate the patient table carried through.
#' @param cells Embedded cell table: one row per cell, carrying
#'   `umap_1`/`umap_2`, `sample_id`, `population_label` and one column per
#'   marker.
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
#' fig_density_by_sample(x$cells, out, facet_by = "cohort", dpi = 100)
#' file.exists(out)
#' @export
fig_density_by_sample <- function(
    cells,
    outfile,
    panel_label = "",
    facet_by = "sample_id",
    dpi = 300,
    colors = fcs_colors()
) {
    if (!facet_by %in% names(cells)) {
        return(invisible(NULL))
    }
    # A cell with no value for facet_by (e.g. an unmatched patient_id) would
    # otherwise draw its own "NA" panel, which isn't a group and would confuse
    # the comparison this figure exists to support.
    d <- cells[
        !is.na(cells[[facet_by]]) & nzchar(as.character(cells[[facet_by]])),
        ,
        drop = FALSE
    ]
    n <- length(unique(d[[facet_by]]))
    if (!n) {
        return(invisible(NULL))
    }
    # One row for a few facets. Beyond max_row they are arranged in a grid close
    # to square, so the width does not grow with the number of samples.
    max_row <- 12L
    ncol <- if (n <= max_row) n else ceiling(sqrt(n))
    nrow <- ceiling(n / ncol)
    # Under --subsample rare each embedded cell carries its inverse inclusion
    # probability; unweighted, the bins would count the rare-enriched draw.
    wtd <- "sampling_weight" %in% names(d) && all(is.finite(d$sampling_weight))
    fig <- ggplot(d, aes(umap_1, umap_2)) +
        (if (wtd) {
            stat_bin_hex(
                bins = 70,
                aes(fill = after_stat(count), weight = .data$sampling_weight)
            )
        } else {
            stat_bin_hex(bins = 70, aes(fill = after_stat(count)))
        }) +
        scale_fill_viridis_c(
            option = colors$density_viridis,
            trans = "log10",
            name = "cells",
            labels = scales::label_number(accuracy = 1)
        ) +
        facet_wrap(vars(.data[[facet_by]]), ncol = ncol) +
        labs(
            title = paste0(
                "Cell density per ",
                pretty_label(facet_by),
                if (nzchar(panel_label)) paste0(", ", panel_label) else ""
            ),
            subtitle = if (wtd) {
                "shared embedding, log-scaled counts weighted back from the rare-enriched draw"
            } else {
                "shared embedding, log-scaled counts"
            },
            x = "UMAP 1",
            y = "UMAP 2"
        ) +
        coord_equal() +
        theme_cyto(colors = colors)
    safe_ggsave(
        outfile,
        plot = fig,
        width = max(5, 3.6 * ncol),
        height = max(4.2, 3.3 * nrow + 0.8),
        dpi = dpi,
        limitsize = FALSE
    )
    message("[fig] wrote ", outfile)
    invisible(fig)
}

#' Scatter gate and main marker densities of every sample
#'
#' Three rows across all input files:
#'
#' * log10 FSC-A against log10 SSC-A with the leukocyte gate;
#' * CD45 (transformed) against log10 SSC-A with the CD45 cut;
#' * the densities of the lineage markers within the CD45+ parent.
#'
#' Check this figure before using any result. It shows three common faults:
#' debris gated as leukocytes (a dense group at low FSC with background CD45), a
#' CD45 cut in the wrong place, and files that are unstained or whose staining
#' failed (marker densities with a single background peak).
#'
#' @param recon list of per-file diagnostic records, each a list with:
#'   sample_id, panel, fsc_log10, ssc_log10 (numeric vectors, may be
#'   subsampled), cd45 (asinh vector or NULL), gate (list with
#'   fsc_lo/fsc_hi/ssc_lo/ssc_hi), cd45_threshold (numeric or NA),
#'   marker_densities (named list of asinh vectors within the CD45+ parent),
#'   verdict (character, from staining QC).
#' @param outfile Path to write the figure to.
#' @param max_points The max points. Default `40000L`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `300`.
#' @param dens_markers The dens markers.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @param scale_label Name of the scale the intensities are on, the run's
#'   `transform$label` ("asinh intensity", "logicle intensity"). Default
#'   `"asinh intensity"`.
#' @return the composed patchwork object (also written to `outfile`).
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2)
#' out <- tempfile(fileext = ".png")
#' p <- fig_recon_diagnostics(x$recon, out, dpi = 100)
#' file.exists(out)
#' @export
fig_recon_diagnostics <- function(
    recon,
    outfile,
    max_points = 40000L,
    dpi = 300,
    dens_markers = NULL,
    colors = fcs_colors(),
    scale_label = "asinh intensity"
) {
    if (!length(recon)) {
        warning("[fig] no recon records")
        return(invisible(NULL))
    }
    # Fixed seed so the thinning below picks the same cells on a re-run, and the
    # stream put back afterwards so drawing a figure cannot change which cells
    # the embedding samples. Same guard, and the same reason, as
    # fig_gating_qc().
    local_draws(1L)
    thin <- function(x, n = max_points) {
        if (length(x) > n) x[sort(sample.int(length(x), n))] else x
    }

    row1 <- row2 <- row3 <- list()
    for (r in recon) {
        lab <- paste0(
            r$sample_id,
            if (!is.null(r$panel)) paste0("  [", r$panel, "]") else ""
        )
        # verdict strings run to ~70 chars; unwrapped they overrun the panel
        # width and collide with the neighbouring column's title.
        sub <- if (!is.null(r$verdict)) {
            paste(strwrap(r$verdict, width = 38), collapse = "\n")
        } else {
            NULL
        }
        idx <- if (length(r$fsc_log10) > max_points) {
            sort(sample.int(length(r$fsc_log10), max_points))
        } else {
            seq_along(r$fsc_log10)
        }

        # --- row 1: scatter occupancy + derived leukocyte gate
        d1 <- data.frame(fsc = r$fsc_log10[idx], ssc = r$ssc_log10[idx])
        # A file without one of the two axes (a mass cytometry file with no
        # event length, say) has nothing to bin; stat_bin_hex() would fail with
        # a warning and leave an empty panel without saying why.
        if (!hex_drawable(d1$fsc, d1$ssc)) {
            row1[[length(row1) + 1L]] <- empty_panel(
                paste0(lab, "\nno values on one of the two axes"),
                colors = colors
            )
        } else {
            p1 <- ggplot(d1, aes(fsc, ssc)) +
                stat_bin_hex(bins = 80, aes(fill = after_stat(count))) +
                scale_fill_viridis_c(
                    option = colors$density_viridis,
                    trans = "log10",
                    guide = "none"
                ) +
                labs(
                    title = lab,
                    subtitle = sub,
                    x = r$axis_labels[1] %||% expression(log[10] ~ "FSC-A"),
                    y = r$axis_labels[2] %||% expression(log[10] ~ "SSC-A")
                ) +
                theme_cyto(10, colors = colors)
            g <- r$gate
            if (!is.null(g)) {
                p1 <- p1 +
                    annotate(
                        "rect",
                        xmin = g$fsc_lo,
                        xmax = g$fsc_hi,
                        ymin = g$ssc_lo,
                        ymax = g$ssc_hi,
                        fill = NA,
                        colour = colors$gate_highlight,
                        linewidth = 0.7
                    )
            }
            row1[[length(row1) + 1L]] <- p1
        }

        # --- row 2: CD45 vs SSC with the derived cutoff
        if (
            !is.null(r$cd45) &&
                length(r$cd45) &&
                !hex_drawable(r$cd45[idx], r$ssc_log10[idx])
        ) {
            row2[[length(row2) + 1L]] <- empty_panel(
                "CD45 or the second axis has no values",
                colors = colors
            )
        } else if (!is.null(r$cd45) && length(r$cd45)) {
            d2 <- data.frame(cd45 = r$cd45[idx], ssc = r$ssc_log10[idx])
            p2 <- ggplot(d2, aes(cd45, ssc)) +
                stat_bin_hex(bins = 80, aes(fill = after_stat(count))) +
                scale_fill_viridis_c(
                    option = colors$density_viridis,
                    trans = "log10",
                    guide = "none"
                ) +
                labs(
                    x = paste0("CD45 (", scale_label, ")"),
                    y = r$axis_labels[2] %||% expression(log[10] ~ "SSC-A")
                ) +
                theme_cyto(10, colors = colors)
            if (is.finite(r$cd45_threshold %||% NA)) {
                p2 <- p2 +
                    geom_vline(
                        xintercept = r$cd45_threshold,
                        colour = colors$gate_highlight,
                        linetype = "22",
                        linewidth = 0.7
                    )
            }
            row2[[length(row2) + 1L]] <- p2
        } else {
            row2[[length(row2) + 1L]] <- empty_panel(
                "CD45 not in panel",
                colors = colors
            )
        }

        # --- row 3: lineage marker densities within CD45+
        md <- r$marker_densities
        if (!is.null(dens_markers)) {
            md <- md[intersect(dens_markers, names(md))]
        }
        # The guard is on the ASSEMBLED frame, not on md. md can hold an entry
        # per lineage marker and still yield nothing to draw, every entry drops
        # out when the parent gate selected no cells, or when a marker is
        # present but all-NA, and rbind over a list of NULLs returns NULL, not a
        # zero-row frame. Testing length(md) alone then hands ggplot a NULL data
        # argument and the run dies several frames later with "object 'value'
        # not found", which names an aesthetic and points nowhere near the empty
        # gate that caused it.
        d3 <- if (length(md)) {
            do.call(
                rbind,
                lapply(names(md), function(m) {
                    v <- md[[m]]
                    v <- v[is.finite(v)]
                    if (!length(v)) {
                        return(NULL)
                    }
                    data.frame(marker = m, value = thin(v, 20000L))
                })
            )
        } else {
            NULL
        }
        if (!is.null(d3) && nrow(d3)) {
            p3 <- ggplot(d3, aes(value, colour = marker)) +
                geom_density(linewidth = 0.5, adjust = 1.2) +
                scale_colour_manual(
                    values = pop_palette(
                        length(unique(d3$marker)),
                        colors = colors
                    ),
                    name = NULL
                ) +
                guides(
                    colour = guide_legend(
                        ncol = 2,
                        override.aes = list(linewidth = 1.2)
                    )
                ) +
                labs(
                    x = scale_label,
                    y = "density",
                    # For a control the "CD45+" parent is a quantile-fallback
                    # slice, so any apparent bimodality here is the cut, not
                    # real staining. Say so on the panel rather than letting the
                    # reader infer staining.
                    caption = if (
                        identical(r$cd45_source, "quantile_fallback")
                    ) {
                        "no CD45 valley: brightest cells used instead of a CD45+ gate"
                    } else {
                        NULL
                    }
                ) +
                theme_cyto(10, colors = colors) +
                theme(
                    legend.text = element_text(size = 6.5),
                    legend.key.size = unit(0.6, "lines"),
                    plot.caption = element_text(
                        size = 6,
                        colour = colors$caption_text,
                        hjust = 0
                    )
                )
            row3[[length(row3) + 1L]] <- p3
        } else {
            row3[[length(row3) + 1L]] <- empty_panel(
                "no CD45+ cells to profile",
                colors = colors
            )
        }
    }

    # One sample per COLUMN, 3 rows, was fine at cohort sizes this was
    # developed against but scales the canvas width linearly and without bound
    # (a few hundred samples in one row is a page many yards wide). Past
    # max_col samples, wrap into BANDS instead: each band is its own 3-row x
    # max_col grid, stacked vertically. patchwork's byrow fill is sequential
    # and has no notion of "band", so a short final band is padded with blank
    # panels up to max_col, otherwise its few real panels would bleed into
    # what should be the next row's cells.
    n <- length(recon)
    # Without CD45 in any sample the middle row holds nothing, so it is left
    # out.
    has_cd45 <- any(vapply(recon, function(r) length(r$cd45) > 0L, logical(1)))
    if (!has_cd45) {
        row2 <- list()
    }
    n_row <- if (has_cd45) 3L else 2L
    max_col <- 20L
    n_bands <- ceiling(n / max_col)
    if (n_bands <= 1L) {
        # A single row needs no padding: the grid has n columns. Padding to
        # max_col would not match the number of columns given to wrap_plots().
        ncol_grid <- n
        panels_ordered <- c(row1, row2, row3)
    } else {
        ncol_grid <- max_col
        pad_to <- n_bands * max_col
        pad_row <- function(lst) {
            c(
                lst,
                if (pad_to > length(lst)) {
                    replicate(
                        pad_to - length(lst),
                        patchwork::plot_spacer(),
                        simplify = FALSE
                    )
                }
            )
        }
        row1 <- pad_row(row1)
        row3 <- pad_row(row3)
        if (has_cd45) {
            row2 <- pad_row(row2)
        }
        panels_ordered <- do.call(
            c,
            lapply(seq_len(n_bands), function(b) {
                idx <- ((b - 1L) * max_col + 1L):(b * max_col)
                c(row1[idx], if (has_cd45) row2[idx], row3[idx])
            })
        )
    }
    fig <- patchwork::wrap_plots(
        panels_ordered,
        ncol = ncol_grid,
        nrow = n_row * n_bands,
        byrow = TRUE
    ) +
        patchwork::plot_annotation(
            title = "Initial quality control",
            subtitle = paste(
                if (is.null(recon[[1]]$axis_labels)) {
                    "Row 1: FSC and SSC with the leukocyte gate (outline)."
                } else {
                    "Row 1: DNA and event length with the cell gate (outline)."
                },
                if (!has_cd45) {
                    NULL
                } else if (is.null(recon[[1]]$axis_labels)) {
                    "Row 2: CD45 and SSC-A with the CD45 cut (dashed)."
                } else {
                    "Row 2: CD45 and event length with the CD45 cut (dashed)."
                },
                if (has_cd45) {
                    "Row 3: lineage markers in CD45+ cells."
                } else {
                    "Row 2: lineage markers. CD45 is not in the panel."
                },
                if (n_bands > 1) {
                    paste0(
                        "\n",
                        n,
                        " samples in ",
                        n_bands,
                        " blocks of up to ",
                        max_col,
                        "."
                    )
                } else {
                    NULL
                }
            ),
            theme = theme(
                plot.title = element_text(face = "bold", size = 14),
                plot.subtitle = element_text(
                    size = 9,
                    colour = colors$subtitle_text
                )
            )
        )
    safe_ggsave(
        outfile,
        plot = fig,
        width = max(9, 4.2 * ncol_grid),
        height = (if (has_cd45) 11.5 else 8) * n_bands,
        dpi = dpi,
        limitsize = FALSE
    )
    message(
        "[fig] wrote ",
        outfile,
        " (",
        n,
        " sample(s)",
        if (n_bands > 1) paste0(" in ", n_bands, " band(s)") else "",
        ")"
    )
    invisible(fig)
}

#' Whether two vectors give a hexbin anything to bin
#' @param x,y numeric vectors of equal length.
#' @return TRUE where both have at least two distinct finite values on rows
#'   where both are finite.
#' @keywords internal
hex_drawable <- function(x, y) {
    if (is.null(x) || is.null(y) || length(x) != length(y)) {
        return(FALSE)
    }
    ok <- is.finite(x) & is.finite(y)
    sum(ok) >= 2L && length(unique(x[ok])) >= 2L && length(unique(y[ok])) >= 2L
}

#' Placeholder panel used when a diagnostic cannot be drawn
#' @param msg The msg.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @return a ggplot object showing `msg`.
#' @keywords internal
empty_panel <- function(msg, colors = fcs_colors()) {
    ggplot() +
        annotate(
            "text",
            x = 0,
            y = 0,
            label = msg,
            size = 3,
            colour = colors$empty_panel_text
        ) +
        theme_void()
}

#' Per-gate QC figure: every applied gate shown per sample with its threshold
#'
#' Draws every cut on the distribution it was derived from, so that the gating
#' can be checked without running anything again.
#'
#' The density curves are computed here from every cell with stats::density()
#' (512 points, bandwidth `bw.nrd0`, as geom_density() uses), and only the
#' curves are passed to ggplot. Passing the cells instead needs about ten
#' million rows for 25 samples and 13 markers and exhausts the memory. Drawing a
#' subsample of 5,000 cells changes the height of the curve by up to 21% of its
#' peak and usually hides a population of 2%. No random numbers are used.
#' @param recon The recon.
#' @param outfile Path to write the figure to.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `200`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @param x_label Axis label naming the scale the cuts are on, e.g. the run's
#'   `transform$label`. Default `"transformed intensity"`.
#' @param per_sample Also write one page per sample into a folder named after
#'   `outfile` (`gating_qc/` for `gating_qc.png`). Default `TRUE`.
#' @return invisibly, the figure (a ggplot or patchwork object) that was
#'   written to `outfile`, or `NULL` when there was nothing to draw.
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 4)
#' out <- tempfile(fileext = ".png")
#' fig_gating_qc(x$recon, out, dpi = 100)
#' file.exists(out)
#' @export
fig_gating_qc <- function(
    recon,
    outfile,
    dpi = 200,
    colors = fcs_colors(),
    x_label = "transformed intensity",
    per_sample = TRUE
) {
    curves <- list()
    labs <- list()
    for (r in recon) {
        thr <- r$thresholds %||% list()
        for (mk in names(thr)) {
            x <- r$marker_densities[[mk]]
            if (is.null(x) || !length(x)) {
                next
            }
            x <- as.numeric(x)
            x <- x[is.finite(x)]
            # density() cannot pick a bandwidth from a single point.
            if (length(x) < 2L) {
                next
            }
            # from/to are pinned to the data range on purpose, and n = 512
            # matches stat_density's default, so the curve is the one
            # geom_density drew.
            dk <- stats::density(x, n = 512, from = min(x), to = max(x))
            # Each curve is scaled to its own panel. facet_grid() shares the y
            # axis along a row, and the tallest marker would flatten the others.
            # The position of a cut depends on the shape of the density and not
            # on its height.
            curves[[length(curves) + 1L]] <- data.frame(
                sample_id = r$sample_id,
                marker = mk,
                value = dk$x,
                density = dk$y / max(dk$y),
                stringsAsFactors = FALSE
            )
            labs[[length(labs) + 1L]] <- data.frame(
                sample_id = r$sample_id,
                marker = mk,
                threshold = thr[[mk]]$threshold %||% NA_real_,
                source = thr[[mk]]$source %||% "unknown",
                needs_review = isTRUE(thr[[mk]]$needs_review),
                stringsAsFactors = FALSE
            )
        }
    }
    if (!length(curves)) {
        log_msg("[fig] no gate QC data, skipped")
        return(invisible(NULL))
    }
    d <- do.call(rbind, curves)
    lab <- do.call(rbind, labs)
    lab$tag <- ifelse(
        lab$needs_review,
        paste0(lab$source, " (REVIEW)"),
        lab$source
    )
    fills <- stats::setNames(
        pop_palette(length(unique(d$sample_id)), colors = colors),
        sort(unique(d$sample_id))
    )

    # The label is placed right of its line, and left of it when the cut lies in
    # the right half of the panel, where it would be cut off. The x range of a
    # panel covers the values of the marker and its cuts (scales = "free_x").
    label_side <- function(ll, dd) {
        ll$hj <- vapply(
            seq_len(nrow(ll)),
            function(i) {
                v <- c(
                    dd$value[dd$marker == ll$marker[i]],
                    ll$threshold[ll$marker == ll$marker[i]]
                )
                v <- v[is.finite(v)]
                if (!length(v) || !is.finite(ll$threshold[i])) {
                    return(-0.05)
                }
                if (ll$threshold[i] > mean(range(v))) 1.05 else -0.05
            },
            numeric(1)
        )
        ll
    }

    layers <- function(dd, ll, text_size) {
        list(
            # position = "identity": every panel holds one sample, so
            # geom_area()'s default stacking has nothing to stack, and computing
            # it per x per panel was most of this figure's run time (24.4
            # s -> 3.0 s, identical pixels).
            geom_area(
                data = dd,
                aes(fill = sample_id),
                colour = NA,
                alpha = 0.55,
                position = "identity"
            ),
            geom_vline(
                data = ll,
                aes(xintercept = threshold, colour = needs_review),
                linewidth = 0.6,
                linetype = "dashed",
                show.legend = FALSE
            ),
            geom_text(
                data = ll,
                aes(x = threshold, y = Inf, label = tag, hjust = hj),
                vjust = 1.5,
                size = text_size,
                colour = colors$label_text
            ),
            scale_colour_manual(
                values = c(
                    `FALSE` = colors$threshold_ok,
                    `TRUE` = colors$threshold_review
                )
            ),
            scale_fill_manual(values = fills, guide = "none"),
            scale_y_continuous(
                breaks = NULL,
                expand = expansion(mult = c(0, 0.18))
            ),
            labs(x = x_label, y = "density, scaled to each panel")
        )
    }

    fig <- ggplot(d, aes(value, density)) +
        layers(d, label_side(lab, d), 2.6) +
        facet_grid(sample_id ~ marker, scales = "free_x") +
        labs(
            title = "Cut of each marker per sample",
            subtitle = paste(
                "Dashed line: applied cut, with the way it was placed.",
                "Red: no density minimum, please check.",
                "gating_qc/ has one page per sample"
            )
        ) +
        theme_cyto(10, colors = colors) +
        theme(
            legend.position = "none",
            strip.text.y = element_text(angle = 0, size = 8),
            strip.text.x = element_text(size = 9, face = "bold"),
            axis.text = element_text(size = 7)
        )
    nmk <- length(unique(d$marker))
    nsm <- length(unique(d$sample_id))
    # facet_grid(sample_id ~ marker) is a true 2D cross-tabulation, so it cannot
    # wrap without breaking the marker-column alignment across samples. It is
    # the overview; the per-sample pages below are the version meant for
    # reading.
    safe_ggsave(
        outfile,
        plot = fig,
        width = max(8, 1.9 * nmk),
        height = max(4, 1.5 * nsm),
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)

    # One page per sample, with one panel and one axis per marker.
    if (isTRUE(per_sample)) {
        page_dir <- file.path(
            dirname(outfile),
            sub("\\.png$", "", basename(outfile))
        )
        dir.create(page_dir, showWarnings = FALSE, recursive = TRUE)
        ncol <- min(5L, nmk)
        nrow <- ceiling(nmk / ncol)
        invisible(figure_lapply(unique(d$sample_id), function(sid) {
            dd <- d[d$sample_id == sid, , drop = FALSE]
            ll <- lab[lab$sample_id == sid, , drop = FALSE]
            ll$tag <- sprintf("%s\n%.2f", ll$tag, ll$threshold)
            pg <- ggplot(dd, aes(value, density)) +
                layers(dd, label_side(ll, dd), 3.1) +
                facet_wrap(~marker, scales = "free_x", ncol = ncol) +
                labs(
                    title = paste0("Cuts of sample ", sid),
                    subtitle = "Dashed line: applied cut, with the way it was placed and its value. Red: please check"
                ) +
                theme_cyto(11, colors = colors) +
                theme(
                    legend.position = "none",
                    strip.text = element_text(face = "bold")
                )
            safe_ggsave(
                out_file(page_dir, paste0(split_dir_name(sid), ".png")),
                plot = pg,
                width = 3 * ncol,
                height = 2.3 * nrow + 0.8,
                dpi = dpi
            )
            NULL
        }))
        log_msg(
            "[fig] wrote ",
            length(unique(d$sample_id)),
            " per-sample page(s) in ",
            basename(page_dir),
            "/"
        )
    }
    invisible(fig)
}

#' Split clusters into subclusters defined on the reference group
#'
#' k-means is fitted to the cells of the reference group only, and the cells of
#' all groups are assigned to the nearest centroid. If all cells were clustered
#' together, the other groups would influence the boundaries they are then
#' compared on.
#'
#' A group can then differ from the reference in two ways, and the figure and
#' the table report both:
#'
#' * occupancy: a subcluster holds a different share of the cells of the
#'   cluster;
#' * intensity: the cells in a subcluster express a marker differently.
#'
#' A cluster with too few reference cells is not divided (subcluster 1).
#'
#' @param reference the group whose cells define the subclusters (e.g. controls)
#' @param k maximum subclusters per cluster; reduced when the reference is small
#' @param cells Embedded cell table: one row per cell, carrying
#'   `umap_1`/`umap_2`, `sample_id`, `population_label` and one column per
#'   marker.
#' @param markers Character vector of marker names to use.
#' @param group_col Name of the column holding the biological grouping (cohort).
#'   Default `"cohort"`.
#' @param min_ref Minimum reference-group cells required to fit. Default `150L`.
#' @param min_cell Minimum cells a population must have before it is split.
#'   Default `20L`.
#' @param seed Random seed. The RNG stream is restored afterwards, so this
#'   cannot perturb later sampling. Default `42L`.
#' @return integer vector, one subcluster id per row of `cells`
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' sub <- subcluster_by_reference(
#'     x$cells,
#'     c("CD3", "CD4", "CD8", "CD38"),
#'     reference = "control",
#'     k = 2
#' )
#' table(x$cells$population_label, sub)
#' @export
subcluster_by_reference <- function(
    cells,
    markers,
    group_col = "cohort",
    reference = NULL,
    k = 3L,
    min_ref = 150L,
    min_cell = 20L,
    seed = 42L
) {
    n <- nrow(cells)
    sub <- rep(1L, n)
    if (!group_col %in% names(cells) || !"population_label" %in% names(cells)) {
        return(sub)
    }
    markers <- intersect(markers, names(cells))
    markers <- markers[vapply(cells[markers], is.numeric, logical(1))]
    if (length(markers) < 2L) {
        return(sub)
    }
    grp <- as.character(cells[[group_col]])
    if (is.null(reference) || !any(grp == reference, na.rm = TRUE)) {
        return(sub)
    }

    # RNG hygiene, for the reason documented above fig_gating_qc: kmeans() draws
    # from the global stream, and STEP 6 picks UMAP cells with sample() for
    # every later panel. Consuming draws here would silently change which cells
    # get embedded in a multi-panel run. Save the stream and put it back.
    local_draws(seed)

    M <- as.matrix(cells[, markers, drop = FALSE])
    for (pp in unique(as.character(cells$population_label))) {
        idx <- which(
            !is.na(cells$population_label) & cells$population_label == pp
        )
        if (length(idx) < min_cell) {
            next
        }
        r <- idx[!is.na(grp[idx]) & grp[idx] == reference]
        Xr <- M[r, , drop = FALSE]
        Xr <- Xr[stats::complete.cases(Xr), , drop = FALSE]
        if (nrow(Xr) < min_ref) {
            next
        }
        # `k` may be a single number (the default, every population split the
        # same way) OR a named vector population -> k, as produced by
        # choose_subcluster_k() under --auto-subcluster-k. A population absent
        # from a named vector falls back to the scalar default, so a
        # partially-populated vector cannot silently leave a population unsplit.
        k_pp <- if (!is.null(names(k)) && pp %in% names(k)) k[[pp]] else k[[1]]
        kk <- max(2L, min(as.integer(k_pp), floor(nrow(Xr) / 75)))
        km <- try(
            stats::kmeans(Xr, centers = kk, nstart = 5L, iter.max = 50L),
            silent = TRUE
        )
        if (inherits(km, "try-error")) {
            next
        }
        # Order the centroids so subcluster 1 is always the same compartment
        # between runs; k-means labels are arbitrary and would otherwise permute
        # per run, making "cluster 4 subcluster 2" mean something different each
        # time.
        cen <- km$centers[order(km$centers[, 1]), , drop = FALSE]
        X <- M[idx, , drop = FALSE]
        dm <- vapply(
            seq_len(nrow(cen)),
            function(j) {
                rowSums(
                    (X - matrix(cen[j, ], nrow(X), ncol(X), byrow = TRUE))^2
                )
            },
            numeric(nrow(X))
        )
        a <- max.col(-dm, ties.method = "first")
        a[!stats::complete.cases(X)] <- 1L
        # The subclusters are lettered from left to right by their median
        # UMAP-1. The order of k-means centroids is arbitrary.
        if (all(c("umap_1", "umap_2") %in% names(cells))) {
            lv_a <- sort(unique(a))
            pos <- vapply(
                lv_a,
                function(s) {
                    stats::median(cells$umap_1[idx][a == s], na.rm = TRUE)
                },
                numeric(1)
            )
            pos[!is.finite(pos)] <- Inf
            a <- unname(setNames(
                rank(pos, ties.method = "first"),
                lv_a
            )[as.character(a)])
        }
        sub[idx] <- a
    }
    sub
}

#' Cliff's delta of `b` against `a` with per-cell weights
#'
#' The sum over pairs of w_a w_b sign(b - a), over the sum of the weights'
#' products: P(b > a) - P(b < a) for weighted samples, as the unweighted delta
#' is for equal weights. Sorted once, so no pair is enumerated.
#' @param a,b numeric vectors.
#' @param wa,wb their non-negative weights.
#' @return numeric in \code{[-1, 1]}.
#' @keywords internal
weighted_cliff <- function(a, b, wa, wb) {
    o <- order(a)
    a <- a[o]
    cw <- c(0, cumsum(wa[o]))
    W <- cw[length(cw)]
    below <- cw[findInterval(b, a, left.open = TRUE) + 1L]
    above <- W - cw[findInterval(b, a) + 1L]
    sum(wb * (below - above)) / (W * sum(wb))
}

#' Marker shifts of each group against the reference, per subcluster
#'
#' The table behind the figure, with the occupancy of each subcluster and the
#' intensity of each marker in it.
#'
#' The effect size is the difference of the medians in transformed units and
#' Cliff's delta, which is rank-based and lies between -1 and 1, so single
#' outliers have little influence.
#' @param cells Embedded cell table: one row per cell, carrying
#'   `umap_1`/`umap_2`, `sample_id`, `population_label` and one column per
#'   marker.
#' @param markers Character vector of marker names to use.
#' @param subcluster Integer vector of subcluster assignments, one per cell.
#' @param group_col Name of the column holding the biological grouping (cohort).
#'   Default `"cohort"`.
#' @param reference The group every other group is compared against.
#' @param min_cells Minimum cells a sample must contribute before it is used.
#'   Default `20L`.
#' @return a data.frame with one row per population, subcluster, marker and
#'   group compared with the reference: the occupancy of the subcluster and the
#'   median of the marker in both groups, their differences and Cliff's delta,
#'   sorted by the size of Cliff's delta. `NULL` when nothing could be compared.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' markers <- c("CD3", "CD4", "CD8", "CD38")
#' sub <- subcluster_by_reference(
#'     x$cells,
#'     markers,
#'     reference = "control",
#'     k = 2
#' )
#' head(stats_subcluster_shifts(x$cells, markers, sub, reference = "control"))
#' @export
stats_subcluster_shifts <- function(
    cells,
    markers,
    subcluster,
    group_col = "cohort",
    reference = NULL,
    min_cells = 20L
) {
    grp <- as.character(cells[[group_col]])
    ok <- !is.na(grp) & nzchar(trimws(grp)) & !is.na(cells$population_label)
    if (is.null(reference) || !any(grp == reference, na.rm = TRUE)) {
        return(NULL)
    }
    others <- setdiff(sort(unique(grp[ok])), reference)
    if (!length(others)) {
        return(NULL)
    }
    markers <- intersect(markers, names(cells))
    sub <- as.integer(subcluster)
    # Exact, from the ranks of all cells: O(n log n), so no subsample is needed,
    # and none is drawn. A subsample spent draws from the global RNG stream
    # inside the per-panel loop and moved the next panel's UMAP cell draw.
    cliff <- function(a, b) {
        if (!length(a) || !length(b)) {
            return(NA_real_)
        }
        r <- rank(c(a, b))
        (2 *
            (sum(r[seq_along(a)]) - length(a) * (length(a) + 1) / 2) /
            (length(a) * length(b))) -
            1
    }
    # Under --subsample rare the cells were drawn by inverse density, and every
    # share, median and delta below is weighted back by sampling_weight
    # (Horvitz-Thompson); a uniform draw carries no weights and is unchanged.
    w <- if (
        "sampling_weight" %in%
            names(cells) &&
            all(is.finite(cells$sampling_weight))
    ) {
        cells$sampling_weight
    } else {
        NULL
    }
    wmed <- function(x, wx) {
        o <- order(x)
        cw <- cumsum(wx[o]) / sum(wx)
        x[o][which(cw >= 0.5)[1]]
    }
    out <- list()
    for (pp in sort(unique(as.character(cells$population_label[ok])))) {
        inp <- ok & cells$population_label == pp
        for (sb in sort(unique(sub[inp]))) {
            sel <- inp & sub == sb
            for (g in c(reference, others)) {
                if (g == reference) {
                    next
                }
                a <- sel & grp == reference
                b <- sel & grp == g
                if (sum(a) < min_cells || sum(b) < min_cells) {
                    next
                }
                # occupancy: share of this study's cells in the cluster that
                # land here
                tot <- function(m) if (is.null(w)) sum(m) else sum(w[m])
                occ_r <- tot(a) / max(1e-12, tot(inp & grp == reference)) * 100
                occ_g <- tot(b) / max(1e-12, tot(inp & grp == g)) * 100
                for (mk in markers) {
                    xa <- as.numeric(cells[[mk]][a])
                    fa <- is.finite(xa)
                    xa <- xa[fa]
                    xb <- as.numeric(cells[[mk]][b])
                    fb <- is.finite(xb)
                    xb <- xb[fb]
                    if (length(xa) < min_cells || length(xb) < min_cells) {
                        next
                    }
                    if (is.null(w)) {
                        ma <- stats::median(xa)
                        mb <- stats::median(xb)
                        cd <- cliff(xb, xa)
                    } else {
                        wa <- w[a][fa]
                        wb <- w[b][fb]
                        ma <- wmed(xa, wa)
                        mb <- wmed(xb, wb)
                        cd <- weighted_cliff(xa, xb, wa, wb)
                    }
                    out[[length(out) + 1L]] <- data.frame(
                        population = pp,
                        subcluster = letters[pmin(as.integer(sb), 26L)],
                        marker = mk,
                        study = g,
                        n_reference = length(xa),
                        n_study = length(xb),
                        occupancy_pct_reference = round(occ_r, 3),
                        occupancy_pct_study = round(occ_g, 3),
                        occupancy_pct_delta = round(occ_g - occ_r, 3),
                        median_reference = round(ma, 4),
                        median_study = round(mb, 4),
                        median_delta = round(mb - ma, 4),
                        cliffs_delta = round(cd, 4),
                        stringsAsFactors = FALSE
                    )
                }
            }
        }
    }
    if (!length(out)) {
        return(NULL)
    }
    res <- do.call(rbind, out)
    res[order(-abs(res$cliffs_delta)), , drop = FALSE]
}

#' FlowJo-style Multigraph Overlay: every cluster x every marker, one peak per
#' group
#'
#' One row per cluster, one column per marker, and one density curve per study
#' group, like the "Make Multigraph Overlay" histograms of the FlowJo Layout
#' Editor (docs.flowjo.com/flowjo/graphical-reports/graph-options-and-
#' annotation/le-mgo/). A panel shows whether a marker has the same intensity in
#' every group within one cluster, which figures of abundance cannot show.
#'
#' Each curve is scaled to a maximum of 100, so the shapes and positions can be
#' compared between groups of different size. Abundance is shown in
#' population_frequencies.png and group_comparison.png.
#'
#' The curves are computed with stats::density() before plotting, for the reason
#' given in fig_gating_qc().
#'
#' @param cells embedding cell table (population_label, group_col, marker cols)
#' @param markers marker columns to draw, normally the UMAP feature set
#' @param min_cells a group needs at least this many cells in a population
#'   before its curve is drawn; below it a KDE is noise shaped like a result.
#' @param outfile Path to write the figure to.
#' @param group_col Name of the column holding the biological grouping (cohort).
#'   Default `"cohort"`.
#' @param panel_label Marker-panel name added to the figure title; empty for
#'   none. Default `""`.
#' @param dpi Resolution in dots per inch. May be reduced automatically to
#'   respect the raster ceiling; see [safe_ggsave()]. Default `200`.
#' @param subcluster Integer vector of subcluster assignments, one per cell.
#' @param reference The group every other group is compared against.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `fcs_colors()`.
#' @param scale_label Name of the scale the intensities are on, the run's
#'   `transform$label` ("asinh intensity", "logicle intensity"). Default
#'   `"asinh intensity"`.
#' @return invisibly, a list with the two parts of the figure as ggplot
#'   objects, `umap` and `peaks`, or `NULL` when there was nothing to draw. The
#'   figure is written to `outfile`.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' out <- tempfile(fileext = ".png")
#' fig_multigraph_overlay(
#'     x$cells,
#'     out,
#'     markers = c("CD3", "CD8", "CD38"),
#'     dpi = 100
#' )
#' file.exists(out)
#' @export
fig_multigraph_overlay <- function(
    cells,
    outfile,
    markers,
    group_col = "cohort",
    min_cells = 20L,
    panel_label = "",
    dpi = 200,
    subcluster = NULL,
    reference = NULL,
    colors = fcs_colors(),
    scale_label = "asinh intensity"
) {
    if (!group_col %in% names(cells) || !"population_label" %in% names(cells)) {
        return(invisible(NULL))
    }
    markers <- intersect(markers, names(cells))
    markers <- markers[vapply(cells[markers], is.numeric, logical(1))]
    if (!length(markers)) {
        log_msg("[fig] multigraph overlay: no numeric markers, skipped")
        return(invisible(NULL))
    }

    grp <- as.character(cells[[group_col]])
    ok <- !is.na(grp) & nzchar(trimws(grp))
    groups <- sort(unique(grp[ok]))
    if (length(groups) < 2L) {
        log_msg("[fig] multigraph overlay: needs 2+ groups, skipped")
        return(invisible(NULL))
    }

    sub_of <- if (is.null(subcluster)) {
        rep(1L, nrow(cells))
    } else {
        as.integer(subcluster)
    }
    pop_all <- sort(unique(as.character(cells$population_label)))
    curves <- list()
    n_skip <- 0L
    for (pp in pop_all) {
        in_pop0 <- ok &
            !is.na(cells$population_label) &
            cells$population_label == pp
        if (!any(in_pop0)) {
            next
        }
        for (sb in sort(unique(sub_of[in_pop0]))) {
            in_pop <- in_pop0 & sub_of == sb
            if (sum(in_pop) < min_cells) {
                next
            }
            for (mk in markers) {
                # one shared grid per panel, spanning every group's cells:
                # curves drawn on per-group ranges would each be stretched to
                # the panel width and a real shift between cohorts would vanish
                # into the axis.
                xs <- as.numeric(cells[[mk]][in_pop])
                xs <- xs[is.finite(xs)]
                if (length(xs) < 2L) {
                    next
                }
                rng <- range(xs)
                if (!all(is.finite(rng)) || diff(rng) <= 0) {
                    next
                }
                for (g in groups) {
                    x <- as.numeric(cells[[mk]][in_pop & grp == g])
                    # Under --subsample rare each embedded cell carries its
                    # inverse inclusion probability, and the curve is of the
                    # cells weighted back.
                    wx <- if ("sampling_weight" %in% names(cells)) {
                        cells$sampling_weight[in_pop & grp == g]
                    } else {
                        NULL
                    }
                    fin <- is.finite(x)
                    if (!is.null(wx)) {
                        fin <- fin & is.finite(wx)
                    }
                    x <- x[fin]
                    if (length(x) < min_cells) {
                        n_skip <- n_skip + 1L
                        next
                    }
                    dk <- if (is.null(wx)) {
                        stats::density(x, n = 256, from = rng[1], to = rng[2])
                    } else {
                        stats::density(
                            x,
                            n = 256,
                            from = rng[1],
                            to = rng[2],
                            weights = wx[fin] / sum(wx[fin])
                        )
                    }
                    pk <- max(dk$y)
                    if (!is.finite(pk) || pk <= 0) {
                        next
                    }
                    curves[[length(curves) + 1L]] <- data.frame(
                        population = pp,
                        sub = sb,
                        marker = mk,
                        group = g,
                        value = dk$x,
                        pct = dk$y / pk * 100,
                        stringsAsFactors = FALSE
                    )
                }
            }
        }
    }
    if (!length(curves)) {
        log_msg(
            "[fig] multigraph overlay: no population had ",
            min_cells,
            "+ cells in 2 groups, skipped"
        )
        return(invisible(NULL))
    }
    d <- do.call(rbind, curves)

    # Cluster numbers over the sorted population names. Deliberately the same
    # scheme export_flowjo_fcs.R's code_of() uses for its Population channel, so
    # cluster 4 in this figure is code 4 in population_codes.csv and code 4
    # inside the exported FCS files, one numbering across figures, tables and
    # the GUI.
    lv <- sort(unique(as.character(cells$population_label)))
    num <- setNames(seq_along(lv), lv)
    cells$.num <- unname(num[as.character(cells$population_label)])
    d$num <- unname(num[d$population])
    keylab <- setNames(sprintf("%d \u00b7 %s", num, names(num)), names(num))
    pal_pop <- population_colours(lv, colors = colors)

    # The key sits BESIDE the panels, at their top, in as many columns as it
    # needs to fit the UMAP row's height: a single column of one entry per
    # cluster can be taller than the row, and then it is clipped. About 14
    # entries fit one column.
    lg_ncol <- max(1L, ceiling(length(lv) / 14L))

    # UMAP row: pooled, then one panel per study group. All panels show the same
    # embedding with different cells.
    cells$.sub <- sub_of
    cells$.panel <- "All samples"
    gsub_cells <- cells[ok, , drop = FALSE]
    gsub_cells$.panel <- grp[ok]
    dd <- rbind(cells, gsub_cells)
    dd$.panel <- factor(dd$.panel, levels = c("All samples", groups))

    # One label per (cluster, subcluster), "4a", "4b", so the compartments the
    # peaks below are keyed to are locatable on the map, not just their parent.
    centroids <- do.call(
        rbind,
        lapply(
            split(
                dd,
                list(dd$.panel, dd$population_label, dd$.sub),
                drop = TRUE
            ),
            function(s) {
                if (nrow(s) < min_cells) {
                    return(NULL)
                }
                data.frame(
                    .panel = s$.panel[1],
                    num = s$.num[1],
                    sub = s$.sub[1],
                    umap_1 = stats::median(s$umap_1, na.rm = TRUE),
                    umap_2 = stats::median(s$umap_2, na.rm = TRUE),
                    stringsAsFactors = FALSE
                )
            }
        )
    )

    if (!is.null(centroids) && nrow(centroids)) {
        centroids$lab <- sprintf(
            "%d%s",
            centroids$num,
            letters[pmin(centroids$sub, 26L)]
        )
        # Labels of subclusters. Their median positions are close together and
        # the labels would overlap. Pairs that are too close are moved apart
        # along the line between them, repeatedly until none is left, because
        # separating one pair can move a label onto a third.
        #
        # The distance is elliptical, since text is wider than it is high:
        # about 0.6 units vertically and 1.6 horizontally.
        #
        # No random numbers are used (a fixed offset for ties). The gap of the
        # caller is in pixels and is converted to UMAP units here from the width
        # of the figure, the number of panels and `dpi`.
        .W_est <- max(15, 1.95 * length(markers) + 2.4)
        .pan_in <- max(1, (.W_est - 2.6) / (length(groups) + 1L))
        .px_unit <- (.pan_in * dpi) /
            max(1e-6, diff(range(cells$umap_1, na.rm = TRUE)))
        .pad <- 2 / .px_unit # 2 px, in UMAP units
        spread_labels <- function(
            cc,
            min_dx = 1.65 + .pad,
            min_dy = 0.62 + .pad,
            iters = 400L
        ) {
            n <- nrow(cc)
            if (n < 2L) {
                return(cc)
            }
            cc <- cc[order(cc$umap_1, cc$umap_2), , drop = FALSE]
            x <- cc$umap_1
            y <- cc$umap_2
            for (it in seq_len(iters)) {
                moved <- FALSE
                for (i in seq_len(n - 1L)) {
                    for (j in (i + 1L):n) {
                        dx <- (x[j] - x[i]) / min_dx
                        dy <- (y[j] - y[i]) / min_dy
                        d <- sqrt(dx * dx + dy * dy)
                        if (d >= 1) {
                            next
                        }
                        if (d < 1e-8) {
                            dx <- cos(i + j)
                            dy <- sin(i + j)
                            d <- 1e-8
                        }
                        ux <- dx / max(d, 1e-8)
                        uy <- dy / max(d, 1e-8)
                        push <- (1 - d) / 2 * 1.05
                        x[i] <- x[i] - ux * push * min_dx
                        y[i] <- y[i] - uy * push * min_dy
                        x[j] <- x[j] + ux * push * min_dx
                        y[j] <- y[j] + uy * push * min_dy
                        moved <- TRUE
                    }
                }
                if (!moved) break
            }
            cc$umap_1 <- x
            cc$umap_2 <- y
            cc
        }
        centroids <- do.call(
            rbind,
            lapply(
                split(centroids, centroids$.panel, drop = TRUE),
                spread_labels
            )
        )
    }

    ap <- auto_point_aes(nrow(cells))
    p_umap <- ggplot(dd, aes(umap_1, umap_2, colour = population_label)) +
        geom_point(size = ap$size, alpha = ap$alpha, stroke = 0) +
        scale_colour_manual(
            values = pal_pop,
            labels = keylab,
            name = "Cluster",
            guide = guide_legend(
                override.aes = list(size = 2.5, alpha = 1),
                ncol = lg_ncol
            )
        ) +
        facet_wrap(~.panel, nrow = 1) +
        labs(
            title = "Shared CD45+ UMAP: all samples, then per group",
            subtitle = paste(
                "Labels: cluster and subcluster (4a, 4b, ...), at the same",
                "position in every panel. The curves below use the same labels"
            ),
            x = "UMAP 1",
            y = "UMAP 2"
        ) +
        theme_cyto(9, colors = colors) +
        # On the right and justified to the top of the panel row. Centred
        # vertically, a key on this tall figure would sit far down its own pane,
        # away from the panels it describes.
        theme(
            legend.position = "right",
            legend.justification = "top",
            legend.direction = "vertical",
            legend.margin = margin(b = 2),
            strip.text = element_text(size = 8)
        )
    # Plain text, no box. The boxes were opaque enough to hide the very points
    # they sat on, and with one label per subcluster there are three times as
    # many of them. A short halo, the same string drawn in the background colour
    # at four small offsets underneath, keeps the text readable over dense
    # points without occluding anything.
    if (!is.null(centroids) && nrow(centroids)) {
        halo <- 0.055
        for (o in list(c(1, 1), c(1, -1), c(-1, 1), c(-1, -1))) {
            p_umap <- p_umap +
                geom_text(
                    data = centroids,
                    aes(
                        umap_1 + o[1] * halo,
                        umap_2 + o[2] * halo,
                        label = lab
                    ),
                    inherit.aes = FALSE,
                    size = 2.6,
                    fontface = "bold",
                    colour = colors$reference_fill,
                    show.legend = FALSE
                )
        }
        p_umap <- p_umap +
            geom_text(
                data = centroids,
                aes(umap_1, umap_2, label = lab),
                inherit.aes = FALSE,
                size = 2.6,
                fontface = "bold",
                colour = colors$label_text,
                show.legend = FALSE
            )
    }

    # --- peak row: a panel per (cluster, marker), titled "<cluster> - <marker>"
    # Panel titles are "cluster-subcluster-marker" (e.g. 4-2-CD3). Levels are
    # laid out cluster-major then subcluster then marker, so with ncol =
    # one-per-marker the grid still reads as a table: a row is one (cluster,
    # subcluster), a column is one marker, and consecutive rows are the
    # subclusters of the same cluster. Subclusters are lettered so a panel title
    # cannot be misread: "4-2-CD3" has two numbers meaning different things,
    # "4-b-CD3" reads as cluster 4, subcluster b, marker CD3 at a glance.
    sub_ltr <- function(i) letters[pmin(as.integer(i), 26L)]
    mk_lv <- intersect(markers, unique(d$marker))
    key <- unique(d[, c("num", "sub")])
    key <- key[order(key$num, key$sub), , drop = FALSE]
    d$lab <- factor(
        sprintf("%d-%s-%s", d$num, sub_ltr(d$sub), d$marker),
        levels = unlist(lapply(seq_len(nrow(key)), function(i) {
            sprintf("%d-%s-%s", key$num[i], sub_ltr(key$sub[i]), mk_lv)
        }))
    )
    d$lab <- droplevels(d$lab)
    # Fixed colours for the study groups: the reference is green, the others red
    # and then purple in sorted order, so a colour means the same group in every
    # panel and every run.
    sp <- colors$study_palette %||%
        c("#00A651", "#E8112D", "#8E44E8", "#FFC800", "#0072F0", "#FF3D9E")
    ord <- c(intersect(reference, groups), setdiff(groups, reference))
    # Same recycling trap as semantic_colours(): rep_len() would draw the fourth
    # study in the reference's green, and on overlaid curves two studies sharing
    # a colour is unreadable rather than merely ambiguous.
    if (length(ord) > length(sp)) {
        sp <- c(sp, grDevices::hcl.colors(length(ord) - length(sp), "Dark 3"))
    }
    pal <- setNames(sp[seq_along(ord)], ord)

    # npp counts cluster-subcluster rows, not clusters: with subclustering on,
    # the grid has one row per compartment (37 here, not 12), and sizing off the
    # cluster count alone collapses the peak panels to nothing.
    nmk <- length(mk_lv)
    npp <- nrow(key)
    p_pk <- ggplot(d, aes(value, pct, colour = group)) +
        geom_line(linewidth = 0.5) +
        facet_wrap(~lab, ncol = nmk, scales = "free_x") +
        scale_colour_manual(values = pal, name = "Study") +
        labs(
            title = "Marker distribution per cluster and group",
            subtitle = paste(
                "One curve per group, each scaled to the same height (FlowJo",
                "\"Count (%)\"). Compare the position and shape of the",
                "curves, not their height. Abundance is in",
                "group_comparison.png"
            ),
            x = scale_label,
            y = "% of mode"
        ) +
        theme_cyto(9, colors = colors) +
        theme(
            legend.position = "right",
            legend.justification = "top",
            legend.direction = "vertical",
            legend.margin = margin(b = 2),
            strip.text = element_text(size = 6.5),
            axis.text = element_text(size = 5.5)
        )

    # Composed with grid and not with patchwork's `/`. With subclusters the
    # peaks plot has several hundred facets, and patchwork then leaves its
    # region blank without an error. Two gtables in a grid layout are drawn
    # correctly.
    h_umap <- 4.8
    h_pk <- max(4, 1.30 * npp)
    W <- max(15, 1.95 * nmk + 2.4) + 1.6 * lg_ncol
    H <- h_umap + h_pk + 1.15
    # Same raster ceiling safe_ggsave enforces, applied here since we drive the
    # device directly.
    dpi_use <- max(
        36L,
        min(
            as.integer(dpi),
            floor(getOption("cyRAVEN.max_raster_px", 30000L) / max(W, H))
        )
    )
    ttl <- paste0(
        "Marker distribution per cluster",
        if (nzchar(panel_label)) paste0(", ", panel_label) else ""
    )
    cap <- paste0(
        "Panels: cluster, subcluster (letter) and marker. Subclusters were ",
        "fitted on the reference group; cells of the other groups were ",
        "assigned to the nearest one. Cluster numbers are those of ",
        "population_codes.csv and of the FlowJo export. Curves with fewer ",
        "than ",
        min_cells,
        " cells are not shown."
    )

    # bg = "white" for the reason given in safe_ggsave(): this figure is drawn
    # on a raw device rather than through ggsave(), and the cairo default leaves
    # the ground transparent, so the labels vanish against a dark viewer.
    grDevices::png(
        outfile,
        width = W,
        height = H,
        units = "in",
        res = dpi_use,
        type = "cairo",
        bg = "white"
    )
    ok_dev <- TRUE
    tryCatch(
        {
            grid::grid.newpage()
            grid::pushViewport(grid::viewport(
                layout = grid::grid.layout(
                    4,
                    1,
                    heights = grid::unit(
                        c(0.42, h_umap, h_pk, 0.46),
                        c("in", "null", "null", "in")
                    )
                )
            ))
            grid::pushViewport(grid::viewport(layout.pos.row = 1))
            grid::grid.text(
                ttl,
                x = grid::unit(0.006, "npc"),
                hjust = 0,
                gp = grid::gpar(fontface = "bold", cex = 1.35)
            )
            grid::popViewport()
            grid::pushViewport(grid::viewport(layout.pos.row = 2))
            grid::grid.draw(ggplotGrob(p_umap))
            grid::popViewport()
            grid::pushViewport(grid::viewport(layout.pos.row = 3))
            grid::grid.draw(ggplotGrob(p_pk))
            grid::popViewport()
            grid::pushViewport(grid::viewport(layout.pos.row = 4))
            grid::grid.text(
                paste(strwrap(cap, width = 200), collapse = "\n"),
                x = grid::unit(0.006, "npc"),
                hjust = 0,
                gp = grid::gpar(cex = 0.62, col = colors$caption_text)
            )
            grid::popViewport(2)
        },
        error = function(e) {
            ok_dev <<- FALSE
            log_msg(
                "[fig] multigraph overlay: compose failed: ",
                conditionMessage(e)
            )
        }
    )
    grDevices::dev.off()
    if (!ok_dev) {
        return(invisible(NULL))
    }

    log_msg(
        "[fig] wrote ",
        outfile,
        " (",
        npp,
        " cluster-subcluster compartment(s) x ",
        nmk,
        " marker(s) x ",
        length(groups),
        " study/studies; UMAP panels: pooled + ",
        length(groups),
        "; ",
        dpi_use,
        " dpi",
        if (n_skip) {
            paste0(
                "; ",
                n_skip,
                " curve(s) below the ",
                min_cells,
                "-cell floor"
            )
        } else {
            ""
        },
        ")"
    )
    invisible(list(umap = p_umap, peaks = p_pk))
}

# =============================================================================

#' Draw independent figure pages on several cores
#'
#' `lapply()` over pages that share nothing, forked over
#' `getOption("cyraven.figure_cores", 1L)` workers on Unix, serially otherwise.
#' The pipeline leaves it at 1: forked children deadlocked on a font lock once
#' the parent had drawn with cairo, so forking is safe only in a process that
#' has not drawn yet. Each page is the same file either way. The workers are
#' capped by [memory_safe_cores()], as each forked one can grow to the
#' parent's resident size.
#' @param X pages.
#' @param FUN function drawing one page.
#' @return the list of FUN's results, in the order of X.
#' @keywords internal
figure_lapply <- function(X, FUN) {
    cores <- suppressWarnings(as.integer(getOption("cyraven.figure_cores", 1L)))
    if (
        is.na(cores) ||
            cores < 2L ||
            length(X) < 2L ||
            .Platform$OS.type != "unix"
    ) {
        return(lapply(X, FUN))
    }
    res <- parallel::mclapply(
        X,
        FUN,
        mc.cores = memory_safe_cores(min(cores, length(X)), "figure pages"),
        mc.preschedule = FALSE
    )
    bad <- vapply(res, inherits, logical(1), "try-error")
    if (any(bad)) {
        stop("figure page failed: ", as.character(res[bad][[1]]))
    }
    res
}
