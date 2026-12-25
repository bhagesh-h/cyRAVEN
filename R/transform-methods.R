# The intensity transform
#
# Thresholds, medians and the distances of the embedding are computed on
# transformed intensities, so the transform affects every result.
#
# arcsinh with a cofactor derived from the data is the convention of mass
# cytometry and is also used for flow data. In flow cytometry the logicle
# (biexponential) is common. Compensated fluorescence has negative values, which
# a log axis cannot show. The logicle is linear near zero and logarithmic above.
#
# The parameters are derived once per panel from pooled files. Fitted per file,
# every sample would have its own scale, and medians, thresholds and the shared
# embedding could not be compared. derive_cofactor_pooled() does the same for
# arcsinh.

#' Estimate logicle parameters for one marker
#'
#' The automatic logicle rule (Parks, Roederer & Moore 2006; Moore &
#' Parks 2012). `t` is the top of the scale, `m` the number of decades and `w`
#' the width of the linear region, chosen so that it covers the spread of the
#' negative population:
#'
#'     w = (m - log10(t / |r|)) / 2
#'
#' where `r` is a low quantile of the values below zero, by default their 5th
#' percentile. The minimum is not used because it is a single event.
#'
#' Returns `w = 0` when a channel has no negative values; the logicle is then
#' close to a logarithm.
#'
#' `t` is the declared range of the channel (`t_range`, from `$PnR`, linearised
#' where the channel was log-amplified, see [linearise_channels()]). It is a
#' property of the instrument and the same for every file. The maximum of the
#' data depends on single bright cells and is used only where no usable range
#' was declared.
#'
#' @param x numeric vector of raw intensities for one marker
#' @param m decades on the display scale
#' @param a additional negative decades to display
#' @param neg_q quantile of the negative values used as `r`
#' @param t_range top of the channel's declared range, or NA. Default NA.
#' @return list(w, t, m, a)
#' @keywords internal
logicle_params_one <- function(
    x,
    m = 4.5,
    a = 0,
    neg_q = 0.05,
    t_range = NA_real_
) {
    x <- x[is.finite(x)]
    if (!length(x)) {
        return(list(w = 0.5, t = 262144, m = m, a = a))
    }
    t <- if (length(t_range) == 1L && is.finite(t_range) && t_range > 0) {
        t_range
    } else {
        max(x, na.rm = TRUE)
    }
    if (!is.finite(t) || t <= 0) {
        t <- 262144
    }
    neg <- x[x < 0]
    if (!length(neg)) {
        return(list(w = 0, t = t, m = m, a = a))
    }
    r <- stats::quantile(neg, neg_q, na.rm = TRUE, names = FALSE)
    if (!is.finite(r) || r >= 0) {
        return(list(w = 0, t = t, m = m, a = a))
    }
    w <- (m - log10(t / abs(r))) / 2
    # Clamp: w < 0 means the negatives are narrower than the display can resolve
    # (nothing to widen), w > m/2 would consume the whole scale with linear
    # region and leave no decades. Both are the documented bounds of the method.
    w <- max(0, min(w, m / 2))
    list(w = w, t = t, m = m, a = a)
}


#' Derive one set of transform parameters for a panel
#'
#' Pooled across up to `max_samples` files so that every sample in a panel is
#' transformed on the same scale. See the note at the top of this file for why
#' that matters more than fitting each file well.
#'
#' @param reads list of read_fcs_resolved() results
#' @param sids sample ids belonging to one panel
#' @param markers marker names to parameterise
#' @param m,a logicle display parameters
#' @param max_samples files pooled
#' @param max_events events drawn per file
#' @param seed RNG seed; the stream is restored on exit
#' @return named list of per-marker logicle parameters
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' p <- derive_logicle_pooled(
#'     x$reads,
#'     names(x$reads),
#'     markers = c("CD3", "CD4")
#' )
#' str(p)
#' @export
derive_logicle_pooled <- function(
    reads,
    sids,
    markers = NULL,
    m = 4.5,
    a = 0,
    max_samples = 8L,
    max_events = 50000L,
    seed = 42L
) {
    sids <- intersect(sids, names(reads))
    if (!length(sids)) {
        return(NULL)
    }
    local_draws(seed)

    pick <- function(x) {
        if (length(x) > max_samples) {
            x[round(seq(1, length(x), length.out = max_samples))]
        } else {
            x
        }
    }
    use <- pick(sids)
    # Every marker of the panel, pooled from the files that carry it. With
    # --panel-optional-markers some files lack a marker. marker_cols is a named
    # integer vector, for which [[ stops when a name is absent.
    has_mk <- function(s, mk) mk %in% names(reads[[s]]$marker_cols)
    if (is.null(markers)) {
        markers <- unique(unlist(lapply(sids, function(s) {
            names(reads[[s]]$marker_cols)
        })))
    }

    out <- list()
    for (mk in markers) {
        carriers <- sids[vapply(sids, has_mk, logical(1), mk = mk)]
        from <- if (length(carriers) == length(sids)) use else pick(carriers)
        vals <- unlist(
            lapply(from, function(s) {
                rd <- reads[[s]]
                if (is.null(rd$exprs) || !has_mk(s, mk)) {
                    return(NULL)
                }
                v <- rd$exprs[, rd$marker_cols[[mk]]]
                if (length(v) > max_events) {
                    v <- v[sort(sample(length(v), max_events))]
                }
                v
            }),
            use.names = FALSE
        )
        if (!length(vals)) {
            next
        }
        # The widest declared range among the files pooled, so no file's data
        # sit above the top of the shared scale.
        tops <- vapply(
            from,
            function(s) {
                rd <- reads[[s]]
                if (!has_mk(s, mk) || is.null(rd$channel_range)) {
                    return(NA_real_)
                }
                as.numeric(rd$channel_range[rd$marker_cols[[mk]]])
            },
            numeric(1)
        )
        t_rng <- if (all(is.finite(tops))) max(tops) else NA_real_
        out[[mk]] <- logicle_params_one(vals, m = m, a = a, t_range = t_rng)
    }
    if (!length(out)) {
        return(NULL)
    }
    attr(out, "n_samples_pooled") <- length(use)
    out
}


#' Build the intensity transform of a run
#'
#' Returns an object with `fn(x, marker)`. All steps apply the transform through
#' this function, so they do not depend on the method.
#'
#' @param method "arcsinh", "logicle" or "none"
#' @param cofactor arcsinh cofactor (required for method = "arcsinh")
#' @param logicle named list of per-marker parameters from
#'   [derive_logicle_pooled()] (required for method = "logicle")
#' @param per_marker named numeric vector of arcsinh cofactors by marker, or
#'   NULL. A marker named here is transformed with its own cofactor; any other,
#'   and scatter, with `cofactor`. See [derive_cofactor()].
#' @return list(method, fn, params, label)
#' @examples
#' tr <- make_transform("arcsinh", cofactor = 150)
#' tr$label
#' y <- tr$fn(c(0, 150, 10000), "CD3")
#' y
#' tr$inv(y, "CD3")
#' @export
make_transform <- function(
    method = c("arcsinh", "logicle", "none"),
    cofactor = NULL,
    logicle = NULL,
    per_marker = NULL
) {
    method <- match.arg(method)

    if (method == "arcsinh") {
        if (!is.numeric(cofactor) || !is.finite(cofactor) || cofactor <= 0) {
            stop(
                "arcsinh needs a positive cofactor, got: ",
                paste(utils::capture.output(str(cofactor)), collapse = " "),
                call. = FALSE
            )
        }
        if (!is.null(per_marker)) {
            per_marker <- per_marker[is.finite(per_marker) & per_marker > 0]
            if (!length(per_marker)) per_marker <- NULL
        }
        cof <- function(marker) {
            if (
                !is.null(marker) &&
                    !is.null(per_marker) &&
                    marker %in% names(per_marker)
            ) {
                per_marker[[marker]]
            } else {
                cofactor
            }
        }
        return(list(
            method = "arcsinh",
            params = list(cofactor = cofactor, per_marker = per_marker),
            label = "asinh intensity",
            cofactor_of = cof,
            fn = function(x, marker = NULL) asinh(x / cof(marker)),
            inv = function(y, marker = NULL) sinh(y) * cof(marker)
        ))
    }

    if (method == "none") {
        return(list(
            method = "none",
            params = list(),
            label = "raw intensity",
            fn = function(x, marker = NULL) x,
            inv = function(y, marker = NULL) y
        ))
    }

    if (is.null(logicle) || !length(logicle)) {
        stop(
            "method = \"logicle\" needs parameters from ",
            "derive_logicle_pooled()",
            call. = FALSE
        )
    }
    # One flowCore transform closure per marker, built once. Rebuilding them per
    # call would dominate the runtime of every gating step.
    fns <- lapply(logicle, function(p) {
        flowCore::logicleTransform(w = p$w, t = p$t, m = p$m, a = p$a)
    })
    # Inverse transforms by monotone interpolation. The logicle is strictly
    # increasing, so a grid of 4001 points inverts it with sufficient precision
    # for the vertices of a gate file, without depending on flowCore's inverse.
    invs <- lapply(names(logicle), function(mk) {
        p <- logicle[[mk]]
        f <- fns[[mk]]
        hi <- max(p$t, 1)
        pos <- exp(seq(log(1e-2), log(hi), length.out = 2000L))
        xg <- unique(sort(c(-rev(pos), 0, pos)))
        yg <- f(xg)
        ok <- is.finite(xg) & is.finite(yg)
        xg <- xg[ok]
        yg <- yg[ok]
        function(y) stats::approx(yg, xg, xout = y, rule = 2L)$y
    })
    names(invs) <- names(logicle)
    list(
        method = "logicle",
        params = logicle,
        label = "logicle intensity",
        fn = function(x, marker = NULL) {
            f <- if (!is.null(marker)) fns[[marker]] else NULL
            # A marker without fitted parameters is an error. A default scale
            # would give one channel another transform.
            if (is.null(f)) {
                stop(
                    "no logicle parameters for marker '",
                    marker %||% "<unnamed>",
                    "'",
                    call. = FALSE
                )
            }
            f(x)
        },
        inv = function(y, marker = NULL) {
            g <- if (!is.null(marker)) invs[[marker]] else NULL
            if (is.null(g)) {
                stop(
                    "no logicle parameters for marker '",
                    marker %||% "<unnamed>",
                    "'",
                    call. = FALSE
                )
            }
            g(y)
        }
    )
}

#' Rebuild a transform from its stored method and parameters
#'
#' The inverse of keeping `list(method, params)` from a [make_transform()]
#' object, which is what a baseline and a saved UMAP model store so a later
#' run can carry its values onto their scale.
#' @param tr list with `method` and `params`, or NULL.
#' @return a transform object, or NULL when it cannot be rebuilt.
#' @keywords internal
rebuild_transform <- function(tr) {
    if (is.null(tr) || is.null(tr$method)) {
        return(NULL)
    }
    tryCatch(
        switch(
            tr$method,
            arcsinh = make_transform(
                "arcsinh",
                cofactor = tr$params$cofactor,
                per_marker = tr$params$per_marker
            ),
            logicle = make_transform("logicle", logicle = tr$params),
            none = make_transform("none"),
            NULL
        ),
        error = function(e) NULL
    )
}
