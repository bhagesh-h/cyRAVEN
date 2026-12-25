# A cut on a diagonal of two markers
#
# Cuts on single markers describe a rectangle. Two populations that overlap on
# each marker and separate only along a diagonal, such as monocyte subsets on
# CD14 x CD16, cannot be separated by a rectangle.
#
# In the specification,
#
#   Classical monocytes:
#     parent: Monocytes
#     pair:
#       markers: [CD14, CD16]
#       toward: [high, low]
#
# selects the cells on the CD14-high, CD16-low side of a straight line in the
# CD14 x CD16 plane, placed in each sample where the data show a valley. It
# becomes a condition on a derived channel, the projection of each cell onto the
# direction across the line, written `pair(CD14,-CD16) in Monocytes: above`
# (without " in ..." when there is no parent; the other side is `below`). The
# channel is then treated like a marker: the cut is a density valley with the
# usual fallbacks and flags (resolve_threshold()), `parent:` derives it on the
# cells of the parent, it is listed in thresholds_used.csv, drawn in the gating
# QC and resampled for the uncertainty.
#
# Position of the line. Per sample and scope (the CD45+ cells, or the cells of
# the parent), each marker is centred on its median and scaled by its MAD, so
# the angle does not depend on the units. The direction given by `toward` is 45
# degrees in that plane. Directions within `span` degrees of it are tried, each
# projection is searched for a valley (density_valley()), and the direction with
# the deepest valley is used. Without a valley the declared direction is used,
# and the cut falls back as for one marker and is flagged for review.
#
# The search over angles is specific to cyRAVEN and not a published method.
# Gates on two markers per sample are established (openCyto's gate_flowclust_2d
# fits a mixture; see contour-gates.R). The projection is used here because
# every later step of a one-marker cut then applies.

#' The derived channel name of a pair condition
#'
#' Markers in alphabetical order; a minus sign before the second when the two
#' point in opposite directions. The direction of the condition is `above` when
#' the declared side has the first marker high, `below` otherwise, so the two
#' sides of one line share one channel and one cut.
#'
#' @param markers two marker names.
#' @param toward `"high"`/`"low"` for each marker.
#' @return list(key, direction, markers (sorted), sign (first is +1)).
#' @keywords internal
pair_key <- function(markers, toward) {
    markers <- as.character(unlist(markers))
    toward <- tolower(as.character(unlist(toward)))
    if (length(markers) != 2L || anyDuplicated(markers)) {
        stop(
            "pair: needs two different markers, got '",
            paste(markers, collapse = ", "),
            "'",
            call. = FALSE
        )
    }
    if (length(toward) != 2L || !all(toward %in% c("high", "low"))) {
        stop(
            "pair: toward must give high or low for each marker, got '",
            paste(toward, collapse = ", "),
            "'",
            call. = FALSE
        )
    }
    o <- order(markers)
    m <- markers[o]
    s <- ifelse(toward[o] == "high", 1, -1)
    direction <- if (s[1] > 0) "above" else "below"
    s <- s * s[1]
    list(
        key = paste0("pair(", m[1], ",", if (s[2] < 0) "-" else "", m[2], ")"),
        direction = direction,
        markers = m,
        sign = s
    )
}

#' Is this condition name a pair channel?
#' @param x character vector.
#' @return logical vector.
#' @keywords internal
is_pair_key <- function(x) grepl("^pair\\(", as.character(x))

#' Replace pair and contour channels by the markers they are built from
#' @param x character vector of condition names.
#' @param spec the resolved specification (attributes `pairs`, `contours`).
#' @return character vector, unique.
#' @keywords internal
expand_pair_markers <- function(x, spec) {
    pr <- c(attr(spec, "pairs") %||% list(), attr(spec, "contours") %||% list())
    unique(unlist(lapply(x, function(k) {
        if (is_derived_key(k) && !is.null(pr[[k]])) {
            pr[[k]]$markers
        } else {
            k
        }
    })))
}

#' Every marker a population specification reads
#'
#' @param spec resolved population specification
#' @return character vector of marker names
#' @keywords internal
spec_marker_names <- function(spec) {
    expand_pair_markers(
        unique(unlist(lapply(spec, function(d) {
            c(setdiff(names(d), "any_of"), any_of_markers(d[["any_of"]]))
        }))),
        spec
    )
}

#' Turn `pair:` keys of a specification into conditions on derived channels
#'
#' Called by [resolve_population_parents()]. Each `pair:` becomes the key
#' [pair_key()] names, with direction `above` or `below`; the markers and
#' signs of every pair channel are kept in attribute `pairs`.
#' @param spec population specification as read from YAML.
#' @return the specification with `pair:` keys replaced, attribute `pairs`.
#' @keywords internal
translate_pair_conditions <- function(spec) {
    pairs <- list()
    for (nm in names(spec)) {
        d <- spec[[nm]]
        if (!is.list(d)) {
            next
        }
        if (
            !is.null(d[["any_of"]]) &&
                any(vapply(
                    d[["any_of"]],
                    function(v) {
                        is.list(v) && !is.null(v[["pair"]])
                    },
                    logical(1)
                )) ||
                "pair" %in% names(d[["any_of"]])
        ) {
            stop(
                "population '",
                nm,
                "': pair: cannot sit inside any_of",
                call. = FALSE
            )
        }
        p <- d[["pair"]]
        if (is.null(p)) {
            next
        }
        if (!is.list(p) || is.null(p$markers) || is.null(p$toward)) {
            stop(
                "population '",
                nm,
                "': pair: needs markers: [A, B] and toward: [high|low, ",
                "high|low]",
                call. = FALSE
            )
        }
        k <- pair_key(p$markers, p$toward)
        # Cut within the declared parent: a channel of its own, since the same
        # two markers can be split again in another place (classical monocytes
        # from the CD16+ ones within Monocytes, then intermediate from
        # non-classical within the CD16+ ones), and one channel holds one line
        # per sample.
        par <- d[["parent"]]
        if (!is.null(par)) {
            k$key <- paste0(k$key, " in ", as.character(par)[1])
        }
        d[["pair"]] <- NULL
        if (!is.null(d[[k$key]]) && !identical(d[[k$key]], k$direction)) {
            stop(
                "population '",
                nm,
                "' declares both sides of ",
                k$key,
                call. = FALSE
            )
        }
        d[[k$key]] <- k$direction
        spec[[nm]] <- d
        pairs[[k$key]] <- list(markers = k$markers, sign = k$sign)
    }
    attr(spec, "pairs") <- if (length(pairs)) pairs else NULL
    spec
}

#' Choose the direction across a two-marker boundary and project onto it
#'
#' See the header of `R/pair-gates.R`.
#'
#' @param x,y values of the two markers (analysis scale) for every cell.
#' @param scope logical mask of the cells the direction is chosen on.
#' @param sign signs of the two markers in the declared direction (first +1).
#' @param span degrees either side of the declared direction to try.
#'   Default 40.
#' @param step degrees between tried directions. Default 5.
#' @param ... passed to [density_valley()].
#' @return list(values (projection of every cell), angle_deg (in the scaled
#'   plane, 0 = first marker), declared_deg, at_limit (the chosen direction
#'   is at the edge of the range tried: the deepest valley lies along one
#'   marker more than along the declared diagonal, and a single-marker cut
#'   may serve), rel_depth (of the chosen valley, NA when none),
#'   n_angles_with_valley, centre, scale).
#' @keywords internal
pair_projection <- function(
    x,
    y,
    scope = rep(TRUE, length(x)),
    sign = c(1, 1),
    span = 40,
    step = 5,
    ...
) {
    xs <- x[scope]
    ys <- y[scope]
    ctr <- c(stats::median(xs, na.rm = TRUE), stats::median(ys, na.rm = TRUE))
    scl <- c(stats::mad(xs, na.rm = TRUE), stats::mad(ys, na.rm = TRUE))
    sds <- c(stats::sd(xs, na.rm = TRUE), stats::sd(ys, na.rm = TRUE))
    bad <- !is.finite(scl) | scl <= 0
    scl[bad] <- sds[bad]
    scl[!is.finite(scl) | scl <= 0] <- 1
    zx <- (x - ctr[1]) / scl[1]
    zy <- (y - ctr[2]) / scl[2]
    base <- atan2(sign[2], sign[1]) * 180 / pi
    angles <- seq(base - span, base + span, by = step)
    depth <- vapply(
        angles,
        function(a) {
            th <- a * pi / 180
            v <- suppressWarnings(density_valley(
                cos(th) * zx[scope] + sin(th) * zy[scope],
                spike = -Inf,
                details = TRUE,
                ...
            ))
            if (is.finite(v$cut)) v$rel_depth else NA_real_
        },
        numeric(1)
    )
    ok <- is.finite(depth)
    a <- if (any(ok)) angles[ok][which.max(depth[ok])] else base
    th <- a * pi / 180
    list(
        values = cos(th) * zx + sin(th) * zy,
        angle_deg = a,
        declared_deg = base,
        at_limit = any(ok) && abs(a - base) >= span,
        rel_depth = if (any(ok)) max(depth[ok]) else NA_real_,
        n_angles_with_valley = sum(ok),
        centre = ctr,
        scale = scl
    )
}

#' The line of a pair cut in the two markers' own analysis units
#'
#' The cut `t` on the projection is the line a x + b y = c.
#' @param pp a [pair_projection()] result.
#' @param t the cut on the projection.
#' @return named numeric: a, b, c, and the line as y = intercept + slope x
#'   (`slope`, `intercept`; NA when the line is vertical).
#' @keywords internal
pair_line <- function(pp, t) {
    th <- pp$angle_deg * pi / 180
    a <- cos(th) / pp$scale[1]
    b <- sin(th) / pp$scale[2]
    cc <- t + a * pp$centre[1] + b * pp$centre[2]
    c(
        a = a,
        b = b,
        c = cc,
        slope = if (abs(b) > 1e-12) -a / b else NA_real_,
        intercept = if (abs(b) > 1e-12) cc / b else NA_real_
    )
}

#' A pair cut without a valley: the line through the two markers' own cuts
#'
#' The tail rule and the quantile fallback describe the edge of a negative
#' population, and a projection across two markers has none: on monocytes
#' alone, the tail of the projection lies beyond every cell, and every
#' classical monocyte lands on the CD16+ side. Where the projection shows no
#' valley, the cut is instead the line at the chosen angle through the corner
#' where the two markers' CD45+ cuts meet, the corner of the quadrant gate
#' the two single-marker cuts would draw, turned to the declared diagonal. It
#' is still flagged for review: no density minimum placed it.
#' @param rr the cut resolved on the projection ([resolve_threshold()]).
#' @param pp the [pair_projection()] result.
#' @param tx,ty the two markers' CD45+ cuts.
#' @return `rr`, with `threshold` and `source` ("pair_corner") replaced when
#'   `rr` came from the tail rule or the quantile fallback and both cuts are
#'   finite; otherwise `rr` unchanged.
#' @keywords internal
pair_fallback <- function(rr, pp, tx, ty) {
    if (
        !isTRUE(grepl("^(tailgate|quantile_fallback)", rr$source)) ||
            !is.finite(tx) ||
            !is.finite(ty)
    ) {
        return(rr)
    }
    th <- pp$angle_deg * pi / 180
    rr$derived_threshold <- rr$threshold
    rr$derived_source <- rr$source
    rr$threshold <- cos(th) *
        (tx - pp$centre[1]) /
        pp$scale[1] +
        sin(th) * (ty - pp$centre[2]) / pp$scale[2]
    rr$source <- "pair_corner"
    rr$needs_review <- TRUE
    rr
}

#' Bootstrap spread of the direction a pair cut chose
#'
#' The direction is chosen from the data, so a bootstrap that resamples only
#' the projection at that direction leaves out a step of the estimator; the
#' bootstrap has to repeat every data-dependent step (Efron & Tibshirani 1993,
#' An Introduction to the Bootstrap, ch. 6). Each replicate resamples the
#' parent's cells and runs [pair_projection()] again, centring and scaling
#' included. With more than `max_events` parent cells the replicates hold
#' `max_events` cells and the spread is not rescaled: how fast the chosen
#' direction settles with the number of cells is not known, so the reported
#' spread is the one at `max_events` cells, which overstates it for larger
#' parents.
#' @param x,y the two markers' values for every cell.
#' @param scope logical mask of the parent's cells.
#' @param sign the declared direction's signs, as in [pair_projection()].
#' @param B replicates. Default 100.
#' @param seed seed of the local stream.
#' @param max_events cells per replicate at most. Default 20000.
#' @return list(u_angle (degrees), valley_rate (share of replicates in which
#'   some direction had a valley), n_events, basis).
#' @keywords internal
pair_angle_uncertainty <- function(
    x,
    y,
    scope,
    sign,
    B = 100L,
    seed = 42L,
    max_events = 20000L
) {
    idx <- which(scope & is.finite(x) & is.finite(y))
    n <- length(idx)
    out <- list(
        u_angle = NA_real_,
        valley_rate = NA_real_,
        n_events = n,
        basis = NA_character_
    )
    if (n < 500L) {
        out$basis <- "fewer than 500 parent events"
        return(out)
    }
    m <- min(n, as.integer(max_events))
    r <- withr::with_seed(
        seed,
        vapply(
            seq_len(B),
            function(b) {
                i <- idx[sample.int(n, m, replace = TRUE)]
                pp <- pair_projection(x[i], y[i], sign = sign)
                c(pp$angle_deg, pp$n_angles_with_valley > 0)
            },
            numeric(2)
        )
    )
    out$u_angle <- stats::sd(r[1, ])
    out$valley_rate <- mean(r[2, ])
    out$basis <- if (m < n) {
        sprintf(
            "direction, degrees; bootstrap of %d of %d cells, not rescaled",
            m,
            n
        )
    } else {
        "direction, degrees; bootstrap"
    }
    out
}

#' The point a pair line turns about when its direction is varied
#'
#' A `pair_corner` line passes through the corner of the two markers' cuts by
#' construction, and keeps doing so at any direction. Any other line turns
#' about its point nearest the parent's median, the origin of the scaled plane.
#' @param pp the [pair_projection()] result (without values is fine).
#' @param t the cut on the projection.
#' @param source the cut's source.
#' @param tx,ty the two markers' CD45+ cuts (used for `pair_corner`).
#' @return the anchor in the scaled plane, numeric(2).
#' @keywords internal
pair_anchor <- function(pp, t, source, tx = NA_real_, ty = NA_real_) {
    if (identical(source, "pair_corner") && is.finite(tx) && is.finite(ty)) {
        return(c(
            (tx - pp$centre[1]) / pp$scale[1],
            (ty - pp$centre[2]) / pp$scale[2]
        ))
    }
    th <- pp$angle_deg * pi / 180
    t * c(cos(th), sin(th))
}

#' A pair line turned by `delta` degrees about its anchor
#' @param pp the [pair_projection()] result.
#' @param x,y the two markers' values for every cell.
#' @param anchor from [pair_anchor()].
#' @param delta degrees to add to the chosen direction.
#' @return list(values (projection of every cell at the new direction),
#'   threshold (the cut through the anchor)).
#' @keywords internal
pair_rotated <- function(pp, x, y, anchor, delta) {
    th <- (pp$angle_deg + delta) * pi / 180
    zx <- (x - pp$centre[1]) / pp$scale[1]
    zy <- (y - pp$centre[2]) / pp$scale[2]
    list(
        values = cos(th) * zx + sin(th) * zy,
        threshold = cos(th) * anchor[1] + sin(th) * anchor[2]
    )
}

#' Standard uncertainty of a `pair_corner` cut, from the two markers' cuts
#'
#' The corner cut is t = cos(a) (tx - cx) / sx + sin(a) (ty - cy) / sy, a
#' linear function of the two cuts, so its standard uncertainty follows from
#' theirs by the law of propagation for independent inputs (JCGM 100:2008, the
#' GUM, eq. 10). Resampling the projection would treat it as a valley cut,
#' which it is not.
#' @param pp the [pair_projection()] result.
#' @param ux,uy standard uncertainties of the two markers' cuts.
#' @return numeric(1), NA when either is not finite.
#' @keywords internal
pair_corner_u <- function(pp, ux, uy) {
    if (!is.finite(ux) || !is.finite(uy)) {
        return(NA_real_)
    }
    th <- pp$angle_deg * pi / 180
    sqrt((cos(th) / pp$scale[1])^2 * ux^2 + (sin(th) / pp$scale[2])^2 * uy^2)
}

#' Where a pair channel is cut: on the CD45+ cells, or within one parent
#'
#' A channel has one direction per sample, so every population using it must
#' cut it in the same place; otherwise the specification is refused.
#' @param k pair channel name.
#' @param spec the resolved specification.
#' @return the parent population's name, or NA for the CD45+ cells.
#' @keywords internal
pair_scope <- function(k, spec) {
    cs <- attr(spec, "cut_scope")
    users <- names(spec)[vapply(spec, function(d) k %in% names(d), logical(1))]
    sc <- unique(vapply(
        users,
        function(u) {
            v <- cs[[u]]
            if (is.null(v) || !k %in% names(v)) {
                NA_character_
            } else {
                as.character(v[[k]])
            }
        },
        ""
    ))
    if (length(sc) > 1L) {
        stop(
            "the pair condition ",
            k,
            " is cut in more than one place (",
            paste(ifelse(is.na(sc), "CD45+", sc), collapse = ", "),
            "); give every population using it the same parent",
            call. = FALSE
        )
    }
    if (length(sc)) sc[1] else NA_character_
}

#' Each sample's two-marker line, drawn over its cells
#'
#' One page per pair channel: a panel per sample with the cells the line was
#' placed on (the CD45+ cells, or the parent's), at most `max_points` of them
#' taken evenly, and the line. Red when the cut needs review (no valley along
#' any direction tried, so the cut is a fallback).
#' @param pops per-sample scoring results (`tmat`, `scored$masks`).
#' @param gates per-sample gates (`masks$cd45_pos`).
#' @param rows the `pair_cuts.csv` rows.
#' @param outdir output directory; writes `pair_gates_<channel>.png`.
#' @param max_points cells drawn per sample. Default 2000.
#' @param dpi resolution. Default 150.
#' @return the files written, invisibly.
#' @keywords internal
fig_pair_gates <- function(
    pops,
    gates,
    rows,
    outdir,
    max_points = 2000L,
    dpi = 150
) {
    out <- character(0)
    for (k in unique(rows$pair)) {
        r <- rows[rows$pair == k, , drop = FALSE]
        pts <- do.call(
            rbind,
            lapply(seq_len(nrow(r)), function(i) {
                s <- r$sample_id[i]
                P <- pops[[s]]
                ax <- c(r$marker_x[i], r$marker_y[i])
                if (is.null(P$tmat) || !all(ax %in% colnames(P$tmat))) {
                    return(NULL)
                }
                m <- if (r$within[i] == "CD45+") {
                    gates[[s]]$masks$cd45_pos
                } else {
                    P$scored$masks[[r$within[i]]]
                }
                idx <- which(m %in% TRUE)
                if (!length(idx)) {
                    return(NULL)
                }
                if (length(idx) > max_points) {
                    idx <- idx[unique(round(seq(
                        1,
                        length(idx),
                        length.out = max_points
                    )))]
                }
                data.frame(
                    sample_id = s,
                    x = P$tmat[idx, ax[1]],
                    y = P$tmat[idx, ax[2]]
                )
            })
        )
        if (is.null(pts) || !nrow(pts)) {
            next
        }
        ln <- r[is.finite(r$line_slope), , drop = FALSE]
        ln$colour <- ifelse(ln$needs_review, "needs review", "valley")
        fig <- ggplot2::ggplot(pts, ggplot2::aes(x = .data$x, y = .data$y)) +
            ggplot2::geom_point(size = 0.15, alpha = 0.25, colour = "grey30") +
            ggplot2::geom_abline(
                data = ln,
                ggplot2::aes(
                    slope = .data$line_slope,
                    intercept = .data$line_intercept,
                    colour = .data$colour
                ),
                linewidth = 0.6
            ) +
            ggplot2::scale_colour_manual(
                values = c(valley = "#2166AC", `needs review` = "#B2182B"),
                name = NULL
            ) +
            ggplot2::facet_wrap(~sample_id) +
            ggplot2::labs(
                x = r$marker_x[1],
                y = r$marker_y[1],
                title = paste0(k, ", cut within ", r$within[1]),
                subtitle = paste(
                    "One line per sample, placed in the density valley.",
                    "Red: no valley found, fallback cut"
                )
            ) +
            theme_cyto(9)
        nc <- ceiling(sqrt(length(unique(pts$sample_id))))
        f <- out_file(
            outdir,
            paste0(
                "pair_gates_",
                gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", k)),
                ".png"
            )
        )
        safe_ggsave(
            f,
            plot = fig,
            width = 2.2 * nc + 1,
            height = 2.2 * ceiling(length(unique(pts$sample_id)) / nc) + 1.2,
            dpi = dpi,
            limitsize = FALSE
        )
        log_msg("[fig] wrote ", f)
        out <- c(out, f)
    }
    invisible(out)
}
