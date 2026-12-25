# Samples whose compensation or unmixing looks wrong
#
# residual_spillover_pairs.csv judges a pair by its median over the samples.
# This finds an error that all samples share and misses one in a single sample,
# such as another matrix, controls of another day, or a fault of the staining.
# This function looks for the latter in the same table per sample.
#
# A pair is specific to a sample when it carries a residual there (by
# residual_spillover_verdict()) and its slope among the source positives lies
# more than 3.5 scaled MAD from the median slope of the panel's samples, in the
# direction of the residual. 3.5 is the usual limit of a modified z-score
# (Iglewicz and Hoaglin, 1993). A cell type with a lower background, or
# co-expression, deviates in all samples and is not counted.
#
# With hundreds of pairs a few exceed both limits by chance. A sample is named
# only with at least `min_pairs` such pairs and more of them than 3.5 scaled MAD
# above the median number of its panel.
#
# An error in most samples moves the median and is found in the pair table.
# Fewer than five samples give no usable spread. A deviation below the median
# cannot be expression, one above it can, so the two directions are counted
# separately.

#' Name the samples with sample-specific residual spillover
#'
#' @param per_sample the `per_sample` table of [run_residual_spillover_report()]
#' @param min_samples fewest samples of a panel with a measured slope for a
#'   pair to be compared between samples
#' @param z limit in scaled MAD, for a pair's slope and for a sample's count
#' @param min_pairs fewest sample-specific pairs that name a sample
#' @param dates optional named `Date` vector, sample id to acquisition date
#' @return list(samples, per_sample), or NULL. `samples` has one row per
#'   sample; `per_sample` is the input with `trend_z`, `verdict`,
#'   `slope_deviation` and `sample_specific` added
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' # in S03, 3% of CD8 is left in CD19 and CD14, and 3% of CD4 in CD38
#' p <- x$pops$S03$tmat
#' linear <- function(m) x$transform$inv(p[, m], m)
#' for (pair in list(c("CD8", "CD19"), c("CD8", "CD14"), c("CD4", "CD38"))) {
#'     y <- linear(pair[2]) + 0.03 * linear(pair[1])
#'     x$pops$S03$tmat[, pair[2]] <- x$transform$fn(y, pair[2])
#' }
#' r <- run_residual_spillover_report(
#'     x$pops,
#'     x$gates,
#'     list(panel_1 = x$transform),
#'     x$panel_of
#' )
#' v <- sample_unmixing_verdict(r$per_sample)
#' v$samples
#' @export
sample_unmixing_verdict <- function(
    per_sample,
    min_samples = 5L,
    z = 3.5,
    min_pairs = 3L,
    dates = NULL
) {
    if (is.null(per_sample) || !nrow(per_sample)) {
        return(NULL)
    }
    d <- per_sample
    d$panel[is.na(d$panel)] <- ""
    d$trend_z <- round(
        d$slope_within_positives / d$slope_within_positives_se,
        2
    )
    d$verdict <- residual_spillover_verdict(
        d$ssi_last_segment,
        d$coverage,
        d$trend_z
    )
    key <- paste(d$panel, d$source, d$receiver, sep = "\r")
    d$slope_deviation <- stats::ave(
        d$slope_within_positives,
        key,
        FUN = function(v) {
            ok <- is.finite(v)
            if (sum(ok) < min_samples) {
                return(rep(NA_real_, length(v)))
            }
            s <- stats::mad(v[ok])
            if (!(s > 0)) {
                return(rep(NA_real_, length(v)))
            }
            (v - stats::median(v[ok])) / s
        }
    )
    far <- is.finite(d$slope_deviation) & abs(d$slope_deviation) > z
    d$sample_specific <- ""
    d$sample_specific[
        far & d$slope_deviation < 0 & d$verdict == "too much subtracted"
    ] <- "over"
    d$sample_specific[
        far &
            d$slope_deviation > 0 &
            d$verdict == "too little subtracted, or co-expression"
    ] <- "under"
    d$slope_deviation <- round(d$slope_deviation, 2)

    worst <- function(x, what) {
        x <- x[x$sample_specific == what, , drop = FALSE]
        if (!nrow(x)) {
            return("")
        }
        x <- x[order(-abs(x$slope_deviation)), , drop = FALSE]
        paste(
            utils::head(paste(x$source, "->", x$receiver), 5L),
            collapse = "; "
        )
    }
    s <- do.call(
        rbind,
        lapply(split(d, d$sample_id), function(x) {
            data.frame(
                sample_id = x$sample_id[1],
                panel = x$panel[1],
                n_pairs_measured = sum(
                    is.finite(x$ssi_last_segment) |
                        is.finite(x$slope_within_positives)
                ),
                n_pairs_compared = sum(is.finite(x$slope_deviation)),
                n_over_subtracted = sum(x$verdict == "too much subtracted"),
                n_over_sample_specific = sum(x$sample_specific == "over"),
                n_under_sample_specific = sum(x$sample_specific == "under"),
                worst_over = worst(x, "over"),
                worst_under = worst(x, "under"),
                stringsAsFactors = FALSE
            )
        })
    )
    rownames(s) <- NULL
    outlying <- function(n) {
        stats::ave(as.numeric(n), s$panel, FUN = function(v) {
            as.numeric(
                v >= min_pairs & v > stats::median(v) + z * stats::mad(v)
            )
        }) ==
            1
    }
    over <- outlying(s$n_over_sample_specific)
    under <- outlying(s$n_under_sample_specific)
    s$verdict <- ifelse(
        s$n_pairs_compared == 0L,
        "not assessed: too few samples to compare",
        ifelse(
            over & under,
            "check: too much and too little subtracted in several pairs",
            ifelse(
                over,
                "check: too much subtracted in several pairs",
                ifelse(
                    under,
                    "check: too little subtracted in several pairs, or co-expression",
                    "no sample-specific residual"
                )
            )
        )
    )
    if (!is.null(dates)) {
        s$acquisition_date <- format(dates[s$sample_id])
    }
    s <- s[
        order(
            !(over | under),
            -(s$n_over_sample_specific + s$n_under_sample_specific)
        ),
        ,
        drop = FALSE
    ]
    rownames(s) <- NULL
    list(samples = s, per_sample = d)
}

#' Heatmap of each sample's slopes against the panel's
#'
#' One row per sample, the most deviating first, and one column per marker pair
#' that is sample-specific somewhere. Colour is the slope's distance from the
#' pair's median in scaled MAD, clipped at 10; a dot marks the pairs that are
#' sample-specific by `sample_unmixing_verdict()`.
#'
#' @param v result of `sample_unmixing_verdict()`
#' @param outfile PNG to write
#' @param max_pairs most pairs drawn, those deviating furthest
#' @param dpi resolution
#' @param colors palette from [fcs_colors()]
#' @param sep the word for what was done to the data: "unmixing",
#'   "compensation" or "compensation or unmixing"
#' @return the plot, invisibly, or NULL when no pair is sample-specific
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' # in S03, 3% of CD8 is left in CD19 and CD14, and 3% of CD4 in CD38
#' p <- x$pops$S03$tmat
#' linear <- function(m) x$transform$inv(p[, m], m)
#' for (pair in list(c("CD8", "CD19"), c("CD8", "CD14"), c("CD4", "CD38"))) {
#'     y <- linear(pair[2]) + 0.03 * linear(pair[1])
#'     x$pops$S03$tmat[, pair[2]] <- x$transform$fn(y, pair[2])
#' }
#' r <- run_residual_spillover_report(
#'     x$pops,
#'     x$gates,
#'     list(panel_1 = x$transform),
#'     x$panel_of
#' )
#' out <- tempfile(fileext = ".png")
#' fig_unmixing_qc(sample_unmixing_verdict(r$per_sample), out, dpi = 100)
#' file.exists(out)
#' @export
fig_unmixing_qc <- function(
    v,
    outfile,
    max_pairs = 45L,
    dpi = 200,
    colors = fcs_colors(),
    sep = separation_word(NULL)
) {
    if (is.null(v)) {
        return(invisible(NULL))
    }
    d <- v$per_sample
    d$pair <- paste(d$source, "->", d$receiver)
    hit <- d[nzchar(d$sample_specific), , drop = FALSE]
    if (!nrow(hit)) {
        return(invisible(NULL))
    }
    top <- sort(
        tapply(abs(hit$slope_deviation), hit$pair, max),
        decreasing = TRUE
    )
    n_all <- length(top)
    keep <- utils::head(names(top), max_pairs)
    d <- d[d$pair %in% keep & is.finite(d$slope_deviation), , drop = FALSE]
    d$x <- factor(d$pair, levels = sort(keep))
    d$y <- factor(d$sample_id, levels = rev(v$samples$sample_id))
    d$dev <- pmax(-10, pmin(10, d$slope_deviation))
    named <- v$samples$sample_id[grepl("^check", v$samples$verdict)]
    p <- ggplot(d, aes(x, y, fill = dev)) +
        geom_tile(colour = colors$tile_border, linewidth = 0.25) +
        geom_point(
            data = d[nzchar(d$sample_specific), , drop = FALSE],
            size = 0.9,
            colour = "black"
        ) +
        scale_fill_gradient2(
            low = "#2166AC",
            mid = "white",
            high = "#B2182B",
            midpoint = 0,
            limits = c(-10, 10),
            breaks = c(-10, 0, 10),
            labels = c("more subtracted", "as the others", "less subtracted"),
            name = "difference from\nthe other samples"
        ) +
        scale_y_discrete(drop = FALSE) +
        labs(
            x = "bright dye -> affected channel",
            y = NULL,
            title = paste0(
                "Check of the ",
                sep,
                ": remaining spillover per sample"
            ),
            subtitle = wrap_to(
                paste0(
                    "Dots: remaining spillover that the other samples do not ",
                    "show. Grey: not measured. ",
                    if (length(named)) {
                        paste0("To check: ", paste(named, collapse = ", "), ".")
                    } else {
                        "No sample stands out."
                    },
                    if (n_all > length(keep)) {
                        paste0(
                            " The ",
                            length(keep),
                            " furthest of ",
                            n_all,
                            " pairs are shown."
                        )
                    }
                ),
                9
            )
        ) +
        theme_cyto(colors = colors) +
        theme(
            axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
            axis.text.y = element_text(size = 7),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.background = element_rect(fill = "grey88", colour = NA),
            legend.position = "bottom",
            legend.key.height = grid::unit(0.35, "lines"),
            legend.key.width = grid::unit(3.4, "lines")
        ) +
        legend_title_on_top()
    if (length(unique(v$samples$panel)) > 1L) {
        p <- p + facet_grid(panel ~ ., scales = "free_y", space = "free_y")
    }
    safe_ggsave(
        outfile,
        plot = p,
        width = max(8, 0.19 * length(keep) + 3),
        height = max(4.4, 0.17 * nlevels(d$y) + 3.4),
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile)
    invisible(p)
}

#' Marker shifts of one flagged sample
#'
#' Top: one row per marker pair. The large dot is this sample, the small grey
#' dots are the panel's other samples. The position is the median of the
#' receiver in the cells brightest for the source, minus its median in cells
#' negative for the source, in standard deviations of the negatives. With right
#' compensation it is 0. The white band is within 2 standard deviations,
#' CompensAID's limit (an index of 1).
#'
#' Below, the three pairs that deviate most: the distribution of the receiver in
#' cells negative for the source and in dim, middle and bright positives, in
#' this sample and in the one closest to the panel's median. The bright ones are
#' the brightest segment of [ssi_pair()], the cells the upper panel is measured
#' on; the other positives are halved into dim and middle. With right
#' compensation the four stand above each other. A row of them stepping to the
#' left means too much was subtracted. Stepping to the right means too little
#' was. A second, separate hump is usually a cell type that carries both
#' markers, not an error.
#'
#' The layout follows what others found readable: one mismatch number in units
#' of the negatives' spread (Bhowmick and others, 2023, ImmunoHorizons 7:819),
#' steps of source brightness (CompensAID; Olsman and others, 2026, Cytometry A
#' 109:124) and a reference line for perfect compensation (AutoSpill; Roca and
#' others, 2021, Nature Communications 12:2890).
#'
#' The pairs are the sample-specific ones of `sample_unmixing_verdict()`,
#' furthest first. A sample without any, drawn because its matrix was flagged,
#' shows the pairs that deviate most.
#'
#' @param v result of `sample_unmixing_verdict()`
#' @param sample sample id
#' @param pops,gates per-sample scoring results and gate objects
#' @param outfile PNG to write
#' @param max_pairs most pairs listed
#' @param max_detail most pairs shown with their distributions
#' @param reason text for the subtitle, such as the sample's verdict
#' @param dpi resolution
#' @param colors palette from [fcs_colors()]
#' @param sep the word for what was done to the data: "unmixing",
#'   "compensation" or "compensation or unmixing"
#' @return the plot, invisibly, or NULL when no pair can be compared
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' # in S03, 3% of CD8 is left in CD19 and CD14, and 3% of CD4 in CD38
#' p <- x$pops$S03$tmat
#' linear <- function(m) x$transform$inv(p[, m], m)
#' for (pair in list(c("CD8", "CD19"), c("CD8", "CD14"), c("CD4", "CD38"))) {
#'     y <- linear(pair[2]) + 0.03 * linear(pair[1])
#'     x$pops$S03$tmat[, pair[2]] <- x$transform$fn(y, pair[2])
#' }
#' r <- run_residual_spillover_report(
#'     x$pops,
#'     x$gates,
#'     list(panel_1 = x$transform),
#'     x$panel_of
#' )
#' out <- tempfile(fileext = ".png")
#' fig_unmixing_sample(
#'     sample_unmixing_verdict(r$per_sample),
#'     "S03",
#'     x$pops,
#'     x$gates,
#'     out,
#'     dpi = 100
#' )
#' file.exists(out)
#' @export
fig_unmixing_sample <- function(
    v,
    sample,
    pops,
    gates,
    outfile,
    max_pairs = 8L,
    max_detail = 3L,
    reason = NULL,
    dpi = 200,
    colors = fcs_colors(),
    sep = separation_word(NULL)
) {
    d <- v$per_sample
    own <- d[
        d$sample_id == sample &
            is.finite(d$slope_deviation) &
            is.finite(d$ssi_last_segment),
        ,
        drop = FALSE
    ]
    own <- own[
        order(!nzchar(own$sample_specific), -abs(own$slope_deviation)),
        ,
        drop = FALSE
    ]
    if (any(nzchar(own$sample_specific))) {
        own <- own[nzchar(own$sample_specific), , drop = FALSE]
    }
    if (!nrow(own)) {
        return(invisible(NULL))
    }
    n_all <- sum(nzchar(own$sample_specific))
    own <- utils::head(own, max_pairs)
    named <- v$samples$sample_id[grepl("^check", v$samples$verdict)]
    hue <- c(down = "#2166AC", up = "#B2182B", none = "grey25")
    side_of <- function(ssi) {
        ifelse(ssi < -1, "down", ifelse(ssi > 1, "up", "none"))
    }

    # ---- how far, against everyone ------------------------------------------
    key <- function(x) paste(x$panel, x$source, x$receiver, sep = "\r")
    a <- d[key(d) %in% key(own) & is.finite(d$ssi_last_segment), , drop = FALSE]
    a$row <- factor(
        match(key(a), key(own)),
        levels = rev(seq_len(nrow(own))),
        labels = rev(paste0(own$receiver, " in ", own$source, "+ cells"))
    )
    a$shift <- 2 * a$ssi_last_segment
    top <- max(4, abs(a$shift[a$sample_id == sample])) * 1.15
    a$shift <- pmax(-top, pmin(top, a$shift))
    mine <- a[a$sample_id == sample, , drop = FALSE]
    mine$side <- side_of(mine$ssi_last_segment)
    p1 <- ggplot(a, aes(shift, row)) +
        annotate(
            "rect",
            xmin = -Inf,
            xmax = -2,
            ymin = -Inf,
            ymax = Inf,
            fill = hue[["down"]],
            alpha = 0.07
        ) +
        annotate(
            "rect",
            xmin = 2,
            xmax = Inf,
            ymin = -Inf,
            ymax = Inf,
            fill = hue[["up"]],
            alpha = 0.07
        ) +
        geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.6) +
        geom_point(
            data = a[a$sample_id != sample, , drop = FALSE],
            colour = "grey60",
            size = 1.4,
            alpha = 0.7
        ) +
        geom_point(data = mine, aes(colour = side), size = 4) +
        scale_colour_manual(values = hue, guide = "none") +
        scale_x_continuous(
            limits = c(-top, top),
            expand = c(0.01, 0),
            breaks = scales::breaks_pretty(7)
        ) +
        labs(
            title = "How far each marker shifts in cells bright for the other",
            subtitle = paste0(
                "Large dot: ",
                sample,
                ". Grey: the other samples. White band: below the limit."
            ),
            x = "<-  too much subtracted      0 = right      too little, or cells carry both  ->\n(standard deviations of the negative cells)",
            y = NULL
        ) +
        theme_cyto(10, colors = colors) +
        theme(
            panel.grid.major.y = element_line(colour = "grey90"),
            axis.text.y = element_text(size = 9.5),
            panel.grid.major.x = element_blank()
        )

    # ---- what it looks like -------------------------------------------------
    steps <- function(s, src, rec, who, band) {
        P <- pops[[s]]
        i <- which(gates[[s]]$masks$cd45_pos)
        x <- P$tmat[i, src]
        y <- P$tmat[i, rec]
        ok <- is.finite(x) & is.finite(y)
        x <- x[ok]
        y <- y[ok]
        cx <- P$thresholds[[src]]
        cy <- P$thresholds[[rec]]
        from <- ssi_pair(x, y, cx, cy, band)$bright_from
        if (is.null(from)) {
            return(NULL)
        }
        rest <- x >= cx + band & x < from
        g <- ifelse(x <= cx - band, 1L, ifelse(x >= from, 4L, NA_integer_))
        if (any(rest)) {
            g[rest] <- ifelse(x[rest] <= stats::median(x[rest]), 2L, 3L)
        }
        rng <- stats::quantile(y, c(0.002, 0.998), names = FALSE)
        out <- lapply(which(tabulate(g, 4L) >= 20L), function(k) {
            z <- y[which(g == k)]
            e <- stats::density(z, from = rng[1], to = rng[2], n = 256)
            below <- z[z <= cy]
            list(
                h = data.frame(
                    who = who,
                    step = k,
                    x = e$x,
                    h = 0.85 * e$y / max(e$y)
                ),
                m = data.frame(
                    who = who,
                    step = k,
                    cut = cy,
                    med = if (length(below) >= 10L) {
                        stats::median(below)
                    } else {
                        NA_real_
                    }
                )
            )
        })
        list(
            h = do.call(rbind, lapply(out, `[[`, "h")),
            m = do.call(rbind, lapply(out, `[[`, "m"))
        )
    }
    one_pair <- function(k) {
        src <- own$source[k]
        rec <- own$receiver[k]
        peers <- d[
            key(d) == key(own)[k] &
                is.finite(d$slope_deviation) &
                d$sample_id != sample,
            ,
            drop = FALSE
        ]
        if (any(!peers$sample_id %in% named)) {
            peers <- peers[!peers$sample_id %in% named, , drop = FALSE]
        }
        ref <- peers$sample_id[order(abs(peers$slope_deviation))]
        who <- c("this sample", "a typical sample")
        b <- list(steps(sample, src, rec, who[1], own$band[k]))
        for (r in ref) {
            typical <- steps(
                r,
                src,
                rec,
                who[2],
                peers$band[match(r, peers$sample_id)]
            )
            if (!is.null(typical)) {
                b[[2]] <- typical
                break
            }
        }
        b <- b[!vapply(b, is.null, logical(1))]
        if (!length(b)) {
            return(NULL)
        }
        h <- do.call(rbind, lapply(b, `[[`, "h"))
        m <- do.call(rbind, lapply(b, `[[`, "m"))
        h$who <- factor(h$who, who)
        m$who <- factor(m$who, who)
        zero <- m[m$step == 1L, , drop = FALSE]
        side <- side_of(own$ssi_last_segment[k])
        # Colour marks this sample's shift only.
        h$fill <- ifelse(h$step == 1L | h$who != who[1], "none", side)
        ggplot(h) +
            geom_vline(
                data = zero,
                aes(xintercept = med),
                colour = "grey30",
                linewidth = 0.5
            ) +
            geom_vline(
                data = zero,
                aes(xintercept = cut),
                colour = "grey55",
                linetype = 3,
                linewidth = 0.4
            ) +
            geom_ribbon(
                aes(
                    x,
                    ymin = step,
                    ymax = step + h,
                    group = step,
                    fill = fill,
                    alpha = factor(step)
                ),
                colour = "grey25",
                linewidth = 0.25
            ) +
            geom_segment(
                data = m[is.finite(m$med), , drop = FALSE],
                aes(x = med, xend = med, y = step, yend = step + 0.85),
                colour = "black",
                linewidth = 0.9
            ) +
            scale_fill_manual(
                values = c(hue[c("down", "up")], none = "grey60"),
                guide = "none"
            ) +
            scale_alpha_manual(
                values = c(0.35, 0.4, 0.6, 0.85),
                guide = "none"
            ) +
            scale_y_continuous(
                breaks = 1:4 + 0.25,
                labels = paste0(
                    src,
                    c(" negative", " dim", " middle", " bright")
                ),
                limits = c(1, 5),
                expand = c(0.01, 0)
            ) +
            facet_wrap(~who) +
            labs(
                x = paste0(rec, " signal"),
                y = NULL,
                title = switch(
                    side,
                    down = paste0(
                        rec,
                        " falls as ",
                        src,
                        " gets brighter: too much subtracted"
                    ),
                    up = paste0(
                        rec,
                        " rises as ",
                        src,
                        " gets brighter: too little subtracted, or cells ",
                        "carry both"
                    ),
                    none = paste0(
                        rec,
                        " in ",
                        src,
                        "+ cells: shift below the limit"
                    )
                )
            ) +
            theme_cyto(10, colors = colors) +
            theme(
                panel.grid.major = element_blank(),
                plot.title = element_text(size = 10.5),
                plot.title.position = "plot"
            )
    }
    ps <- lapply(seq_len(min(max_detail, nrow(own))), one_pair)
    ps <- ps[!vapply(ps, is.null, logical(1))]
    h1 <- 1.5 + 0.28 * nrow(own)
    fig <- patchwork::wrap_plots(
        c(list(p1), ps),
        ncol = 1,
        heights = c(h1 - 0.9, rep(1.75, length(ps)))
    ) +
        patchwork::plot_annotation(
            title = paste0(sample, ": check of the ", sep),
            subtitle = wrap_to(
                paste0(
                    if (!is.null(reason) && nzchar(reason)) {
                        paste0(
                            toupper(substr(reason, 1, 1)),
                            substring(reason, 2),
                            ". "
                        )
                    },
                    if (n_all > nrow(own)) {
                        paste0(
                            "The ",
                            nrow(own),
                            " furthest of ",
                            n_all,
                            " pairs. "
                        )
                    },
                    "Lower panels: black ticks are the medians of the cells ",
                    "below the cut (dotted). If the ",
                    sep,
                    " is right, all ticks are on the vertical line. Empty ",
                    "rows have too few cells. A second peak is usually a cell ",
                    "type that carries both markers, not an error."
                ),
                8
            ),
            theme = theme(
                plot.title = element_text(size = 13, face = "bold"),
                plot.subtitle = element_text(size = 9.5)
            )
        )
    safe_ggsave(
        outfile,
        plot = fig,
        width = 8,
        height = h1 + 2.6 * length(ps) + 1,
        dpi = dpi
    )
    log_msg("[fig] wrote ", outfile)
    invisible(fig)
}
