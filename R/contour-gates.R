# A mixture-model contour on two markers
#
# In the specification,
#
#   Classical monocytes:
#     parent: Monocytes
#     contour:
#       markers: [CD14, CD16]
#       toward: [high, low]
#
# selects the cells inside one cluster of a two-marker mixture fitted to the
# cells of the parent: the cluster toward high CD14 and low CD16. A cut on one
# marker and a `pair:` line both need a density valley between the populations.
# Subsets in one continuous cloud, such as classical and intermediate monocytes
# on CD14 x CD16, often have none. A mixture separates overlapping clusters by
# their shape.
#
# The fit is that of flowClust, a mixture of bivariate t distributions estimated
# by EM (Lo, Brinkman & Gottardo 2008, Cytometry A 73:321). The gate is
# openCyto's gate_flowclust_2d (Finak et al. 2014, PLoS Comput Biol
# 10:e1003806): per sample, the cluster whose centre is nearest to a target,
# gated at the contour that holds a fraction `level` of it. For a bivariate t
# with location mu, scale matrix Sigma and nu degrees of freedom, d^2 / 2
# follows an F(2, nu) distribution, where d^2 = (x - mu)' Sigma^-1 (x - mu). The
# contour is d^2 = 2 qf(level, 2, nu), as in openCyto's .getEllipseGate().
#
# Settings:
# * level = 0.9: the default of flowClust and openCyto.
# * nu: estimated, one value for all clusters (flowClust's nu.est = 1). With nu
#   fixed at flowClust's default of 4, BIC chose 4 or 5 clusters for 2 or 3
#   simulated clusters with Gaussian tails; with nu estimated it chose the true
#   number every time (tests/testthat/test-contour-gates.R). `nu:` in the
#   specification fixes it.
# * trans = 0: no Box-Cox step, since the values are on the analysis scale
#   already, as in openCyto.
# * min.count = max.count = -1: no events are dropped at the ends of the range
#   (openCyto's default); saturated events are removed when the file is read.
# * K: chosen by BIC among 1 to 4 clusters, the criterion of Lo et al., or fixed
#   with `k: 2`. The range 1 to 4 is a default of cyRAVEN and not published, so
#   contour_cuts.csv records K and k_at_max. ICL penalises overlap and merged
#   the two overlapping clusters in the same simulations.
# * target: openCyto takes a coordinate. cyRAVEN takes a side, as for `pair:`,
#   and turns it into a coordinate per sample: the 90th percentile of the
#   parent's values for a `high` marker, the 10th for a `low` one. The nearest
#   cluster is kept, with each marker scaled by its standard deviation in the
#   parent. This step is specific to cyRAVEN.
#
# A contour becomes a condition on a derived channel, as a pair does: the
# contour level of each cell, pf(d^2 / 2, 2, nu). The channel is `contour(CD14
# high, CD16 low) in Monocytes: below`, cut at `level`. The cut is declared, so
# it is not part of thresholds_used.csv, the peer cuts or the drift checks.
# contour_cuts.csv records the fit of each sample, and its uncertainty is
# estimated by refitting on bootstrap samples (see contour_uncertainty()).

#' The derived channel name of a contour condition
#'
#' @param markers two marker names, in the order declared.
#' @param toward `"high"`/`"low"` for each marker.
#' @return list(key, markers, toward).
#' @keywords internal
contour_key <- function(markers, toward) {
    markers <- as.character(unlist(markers))
    toward <- tolower(as.character(unlist(toward)))
    if (length(markers) != 2L || anyDuplicated(markers)) {
        stop(
            "contour: needs two different markers, got '",
            paste(markers, collapse = ", "),
            "'",
            call. = FALSE
        )
    }
    if (length(toward) != 2L || !all(toward %in% c("high", "low"))) {
        stop(
            "contour: toward must give high or low for each marker, got '",
            paste(toward, collapse = ", "),
            "'",
            call. = FALSE
        )
    }
    list(
        key = paste0(
            "contour(",
            markers[1],
            " ",
            toward[1],
            ", ",
            markers[2],
            " ",
            toward[2],
            ")"
        ),
        markers = markers,
        toward = toward
    )
}

#' Is this condition name a contour channel?
#' @param x character vector.
#' @return logical vector.
#' @keywords internal
is_contour_key <- function(x) grepl("^contour\\(", as.character(x))

#' Is this condition name a derived two-marker channel (pair or contour)?
#' @param x character vector.
#' @return logical vector.
#' @keywords internal
is_derived_key <- function(x) is_pair_key(x) | is_contour_key(x)

#' Turn `contour:` keys of a specification into conditions on derived channels
#'
#' Called by [resolve_population_parents()]. Each `contour:` becomes the key
#' [contour_key()] names (with " in <parent>" under `parent:`), required
#' `below` its `level`; the markers and settings of every contour channel are
#' kept in attribute `contours`.
#' @param spec population specification as read from YAML.
#' @return the specification with `contour:` keys replaced, attribute
#'   `contours`.
#' @keywords internal
translate_contour_conditions <- function(spec) {
    contours <- list()
    for (nm in names(spec)) {
        d <- spec[[nm]]
        if (!is.list(d)) {
            next
        }
        if (
            !is.null(d[["any_of"]]) &&
                (any(vapply(
                    d[["any_of"]],
                    function(v) {
                        is.list(v) && !is.null(v[["contour"]])
                    },
                    logical(1)
                )) ||
                    "contour" %in% names(d[["any_of"]]))
        ) {
            stop(
                "population '",
                nm,
                "': contour: cannot sit inside any_of",
                call. = FALSE
            )
        }
        p <- d[["contour"]]
        if (is.null(p)) {
            next
        }
        if (!is.list(p) || is.null(p$markers) || is.null(p$toward)) {
            stop(
                "population '",
                nm,
                "': contour: needs markers: [A, B] and toward: ",
                "[high|low, high|low]",
                call. = FALSE
            )
        }
        k <- contour_key(p$markers, p$toward)
        level <- as.numeric(p$level %||% 0.9)
        if (
            length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1
        ) {
            stop(
                "population '",
                nm,
                "': contour: level must be one number between 0 and 1",
                call. = FALSE
            )
        }
        kk <- as.integer(unlist(p$k %||% c(1L, 4L)))
        if (
            !length(kk) ||
                length(kk) > 2L ||
                anyNA(kk) ||
                any(kk < 1L) ||
                (length(kk) == 2L && kk[1] > kk[2])
        ) {
            stop(
                "population '",
                nm,
                "': contour: k must be a number of clusters or a ",
                "range [from, to]",
                call. = FALSE
            )
        }
        kk <- if (length(kk) == 2L) seq(kk[1], kk[2]) else kk
        par <- d[["parent"]]
        if (!is.null(par)) {
            k$key <- paste0(k$key, " in ", as.character(par)[1])
        }
        nu <- if (is.null(p$nu)) NULL else as.numeric(p$nu)
        if (!is.null(nu) && (length(nu) != 1L || !is.finite(nu) || nu <= 0)) {
            stop(
                "population '",
                nm,
                "': contour: nu must be one positive number",
                call. = FALSE
            )
        }
        set <- list(
            markers = k$markers,
            toward = k$toward,
            level = level,
            k = kk,
            nu = nu
        )
        if (!is.null(contours[[k$key]]) && !identical(contours[[k$key]], set)) {
            stop(
                "the contour ",
                k$key,
                " is declared twice with different level or k",
                call. = FALSE
            )
        }
        d[["contour"]] <- NULL
        d[[k$key]] <- "below"
        spec[[nm]] <- d
        contours[[k$key]] <- set
    }
    attr(spec, "contours") <- if (length(contours)) contours else NULL
    spec
}

#' Run an expression with the caller's random stream restored afterwards
#'
#' flowClust seeds R's generator itself (`set.seed(seed)` inside its EM
#' start), which would otherwise reset the caller's stream: in a bootstrap,
#' every replicate after the first would draw the same resample.
#' @param expr expression.
#' @return the value of `expr`.
#' @keywords internal
with_kept_rng <- function(expr) {
    had <- exists(".Random.seed", .GlobalEnv)
    old <- if (had) get(".Random.seed", .GlobalEnv) else NULL
    on.exit({
        if (had) {
            assign(".Random.seed", old, .GlobalEnv)
        } else if (exists(".Random.seed", .GlobalEnv)) {
            rm(".Random.seed", envir = .GlobalEnv)
        }
    })
    expr
}

#' Fit the two-marker mixture and choose the declared cluster
#'
#' See the header of `R/contour-gates.R`.
#'
#' @param x,y values of the two markers (analysis scale) for every cell.
#' @param scope logical mask of the cells the mixture is fitted on.
#' @param set the contour's settings: `toward`, `level`, `k` (numbers of
#'   clusters tried), and optionally `nu` (fixed degrees of freedom; by
#'   default one value is estimated for all clusters).
#' @param min_events fewest cells a mixture is fitted on. Default 200.
#' @return list(ok, reason, K, k_at_max, bic, mu (numeric 2), sigma (2 x 2
#'   scale matrix), weight, nu, level, d2_cut, n_events, target) or, when no
#'   fit was possible, list(ok = FALSE, reason).
#' @keywords internal
contour_fit <- function(
    x,
    y,
    scope = rep(TRUE, length(x)),
    set,
    min_events = 200L
) {
    nu_fixed <- !is.null(set$nu)
    level <- set$level %||% 0.9
    ks <- set$k %||% 1:4
    ok <- scope & is.finite(x) & is.finite(y)
    n <- sum(ok)
    if (n < min_events) {
        return(list(
            ok = FALSE,
            n_events = n,
            level = level,
            reason = sprintf(
                "%d event(s), fewer than %d",
                n,
                as.integer(min_events)
            )
        ))
    }
    X <- cbind(x[ok], y[ok])
    ks <- ks[ks <= max(1L, floor(n / 20))] # at least 20 cells a cluster
    if (!length(ks)) {
        ks <- 1L
    }
    # flowClust forks across K when the mc.cores option allows (its default is
    # 2): one process here, the caller decides on parallelism.
    op <- options(mc.cores = 1L)
    on.exit(options(op), add = TRUE)
    fits <- with_kept_rng(lapply(ks, function(k) {
        tryCatch(
            suppressMessages(suppressWarnings(
                flowClust::flowClust(
                    X,
                    K = k,
                    trans = 0,
                    nu = if (nu_fixed) set$nu else 4,
                    nu.est = if (nu_fixed) 0 else 1,
                    level = level,
                    min.count = -1,
                    max.count = -1,
                    randomStart = 0
                )
            )),
            error = function(e) NULL
        )
    }))
    bic <- vapply(
        fits,
        function(f) if (is.null(f)) NA_real_ else as.numeric(f@BIC),
        numeric(1)
    )
    if (!any(is.finite(bic))) {
        return(list(
            ok = FALSE,
            n_events = n,
            level = level,
            reason = "the mixture could not be fitted"
        ))
    }
    i <- which.max(replace(bic, !is.finite(bic), -Inf))
    f <- fits[[i]]
    K <- as.integer(f@K)
    mu <- matrix(f@mu, nrow = K)
    q <- ifelse(set$toward == "high", 0.9, 0.1)
    target <- c(
        stats::quantile(X[, 1], q[1], names = FALSE),
        stats::quantile(X[, 2], q[2], names = FALSE)
    )
    sdv <- apply(X, 2, stats::sd)
    sdv[!is.finite(sdv) | sdv <= 0] <- 1
    j <- which.min(rowSums(sweep(sweep(mu, 2, target), 2, sdv, "/")^2))
    S <- matrix(f@sigma[j, , ], 2, 2)
    nu <- as.numeric(f@nu)[min(j, length(f@nu))]
    if (!all(is.finite(S)) || det(S) <= 0) {
        return(list(
            ok = FALSE,
            n_events = n,
            level = level,
            reason = "the chosen cluster's scale matrix is singular"
        ))
    }
    list(
        ok = TRUE,
        reason = NA_character_,
        K = K,
        k_at_max = length(ks) > 1L && K == max(ks),
        bic = bic[i],
        mu = mu[j, ],
        sigma = S,
        weight = as.numeric(f@w[j]),
        nu = nu,
        level = level,
        d2_cut = 2 * stats::qf(level, 2, nu),
        n_events = n,
        target = target
    )
}

#' One row of contour_cuts.csv from a fit
#' @param fit a [contour_fit()] result.
#' @return one-row data.frame: fitted, n_events, K, k_at_max, bic,
#'   cluster_weight, centre_x/y, scale_xx/xy/yy (the t scale matrix), nu,
#'   level, d2_cut (the squared Mahalanobis distance of the contour),
#'   target_x/y.
#' @keywords internal
contour_fit_summary <- function(fit) {
    ok <- isTRUE(fit$ok)
    g <- function(v) if (ok) v else NA_real_
    data.frame(
        fitted = ok,
        n_events = as.integer(fit$n_events %||% NA_integer_),
        K = if (ok) fit$K else NA_integer_,
        k_at_max = ok && isTRUE(fit$k_at_max),
        bic = g(fit$bic),
        cluster_weight = g(fit$weight),
        centre_x = g(fit$mu[1]),
        centre_y = g(fit$mu[2]),
        scale_xx = g(fit$sigma[1, 1]),
        scale_xy = g(fit$sigma[1, 2]),
        scale_yy = g(fit$sigma[2, 2]),
        nu = g(fit$nu),
        level = as.numeric(fit$level %||% NA_real_),
        d2_cut = g(fit$d2_cut),
        target_x = g(fit$target[1]),
        target_y = g(fit$target[2]),
        reason = if (ok) {
            NA_character_
        } else {
            as.character(fit$reason %||% NA_character_)
        },
        stringsAsFactors = FALSE
    )
}

#' Each cell's contour level under a fitted cluster
#'
#' The share of the cluster lying inside the contour through the cell,
#' pf(d^2 / 2, 2, nu); a cell is inside the gate when it is below the
#' contour's `level`. Cells without both values get 1 (outside).
#' @param fit a [contour_fit()] result with `ok`.
#' @param x,y the two markers' values for every cell.
#' @return numeric vector.
#' @keywords internal
contour_levels <- function(fit, x, y) {
    v <- rep(1, length(x))
    ok <- is.finite(x) & is.finite(y)
    if (!isTRUE(fit$ok)) {
        return(v)
    }
    d2 <- stats::mahalanobis(cbind(x[ok], y[ok]), fit$mu, fit$sigma)
    v[ok] <- stats::pf(d2 / 2, 2, fit$nu)
    v
}

#' The contour as a closed curve, for drawing
#' @param fit a [contour_fit()] result with `ok`.
#' @param n points on the curve.
#' @return two-column matrix.
#' @keywords internal
contour_ellipse <- function(fit, n = 100L) {
    e <- eigen(fit$sigma, symmetric = TRUE)
    th <- seq(0, 2 * pi, length.out = n)
    r <- sqrt(fit$d2_cut)
    pts <- cbind(cos(th), sin(th)) %*%
        diag(sqrt(pmax(e$values, 0)) * r) %*%
        t(e$vectors)
    sweep(pts, 2, fit$mu, "+")
}

#' Where a contour channel is fitted: on the CD45+ cells, or within one parent
#' @param k contour channel name.
#' @param spec the resolved specification.
#' @return the parent population's name, or NA for the CD45+ cells.
#' @keywords internal
contour_scope <- function(k, spec) pair_scope(k, spec)

#' Bootstrap spread of a contour's population frequencies
#'
#' The cluster, its number and its contour are all estimated from the parent's
#' cells, so each replicate repeats every step (Efron & Tibshirani 1993, ch. 6):
#' it resamples the parent's cells with replacement, fits the mixture with K
#' chosen again by BIC, chooses the cluster again, and applies that contour to
#' the sample's cells. `score` turns a replicate's contour levels into the
#' populations' percentages, and the standard deviation over replicates is
#' each population's term. As for a pair cut's direction, replicates hold at
#' most `max_events` cells and the spread is not rescaled when the parent is
#' larger.
#' @param x,y the two markers' values for every cell.
#' @param scope logical mask of the parent's cells.
#' @param set the contour's settings.
#' @param score `function(levels)` returning named population percentages.
#' @param K_full the number of clusters the full fit chose.
#' @param B replicates. Default 100.
#' @param seed seed of the local stream.
#' @param max_events cells per replicate at most. Default 20000.
#' @return list(u (named, percentage points), u_inside (spread of the share of
#'   the parent inside the contour, percentage points), k_same_rate (share of
#'   replicates choosing the full fit's K), fit_rate (share of replicates that
#'   could be fitted), n_events, basis).
#' @keywords internal
contour_uncertainty <- function(
    x,
    y,
    scope,
    set,
    score,
    K_full = NA_integer_,
    B = 100L,
    seed = 42L,
    max_events = 20000L
) {
    idx <- which(scope & is.finite(x) & is.finite(y))
    n <- length(idx)
    out <- list(
        u = NULL,
        u_inside = NA_real_,
        k_same_rate = NA_real_,
        fit_rate = NA_real_,
        n_events = n,
        basis = NA_character_
    )
    if (n < 500L) {
        out$basis <- "fewer than 500 parent events"
        return(out)
    }
    m <- min(n, as.integer(max_events))
    reps <- withr::with_seed(
        seed,
        lapply(seq_len(B), function(b) {
            i <- idx[sample.int(n, m, replace = TRUE)]
            f <- contour_fit(x[i], y[i], set = set)
            if (!isTRUE(f$ok)) {
                return(NULL)
            }
            lv <- contour_levels(f, x, y)
            list(
                pct = score(lv),
                inside = 100 * mean(lv[idx] < f$level),
                K = f$K
            )
        })
    )
    ok <- !vapply(reps, is.null, logical(1))
    out$fit_rate <- mean(ok)
    if (sum(ok) < max(10L, ceiling(B / 2))) {
        out$basis <- sprintf(
            "only %d of %d replicates could be fitted",
            sum(ok),
            B
        )
        return(out)
    }
    reps <- reps[ok]
    P <- do.call(rbind, lapply(reps, `[[`, "pct"))
    out$u <- apply(P, 2, stats::sd)
    out$u_inside <- stats::sd(vapply(reps, `[[`, numeric(1), "inside"))
    out$k_same_rate <- mean(vapply(reps, `[[`, integer(1), "K") == K_full)
    out$basis <- if (m < n) {
        sprintf(
            "contour refitted; bootstrap of %d of %d cells, not rescaled",
            m,
            n
        )
    } else {
        "contour refitted; bootstrap"
    }
    out
}

#' Each sample's contour, drawn over its cells
#'
#' One page per contour channel: a panel per sample with the cells the mixture
#' was fitted on (at most `max_points`, taken evenly), the contour, and the
#' centre of the chosen cluster. Red when the fit failed.
#' @param pops per-sample scoring results (`tmat`, `scored$masks`, `contours`).
#' @param gates per-sample gates (`masks$cd45_pos`).
#' @param rows the `contour_cuts.csv` rows.
#' @param outdir output directory; writes `contour_gates_<channel>.png`.
#' @param max_points cells drawn per sample. Default 2000.
#' @param dpi resolution. Default 150.
#' @return the files written, invisibly.
#' @keywords internal
fig_contour_gates <- function(
    pops,
    gates,
    rows,
    outdir,
    max_points = 2000L,
    dpi = 150
) {
    out <- character(0)
    for (k in unique(rows$contour)) {
        r <- rows[rows$contour == k, , drop = FALSE]
        pts <- list()
        ell <- list()
        for (i in seq_len(nrow(r))) {
            s <- r$sample_id[i]
            P <- pops[[s]]
            ax <- c(r$marker_x[i], r$marker_y[i])
            if (is.null(P$tmat) || !all(ax %in% colnames(P$tmat))) {
                next
            }
            m <- if (r$within[i] == "CD45+") {
                gates[[s]]$masks$cd45_pos
            } else {
                P$scored$masks[[r$within[i]]]
            }
            idx <- which(m %in% TRUE)
            if (!length(idx)) {
                next
            }
            if (length(idx) > max_points) {
                idx <- idx[unique(round(seq(
                    1,
                    length(idx),
                    length.out = max_points
                )))]
            }
            pts[[s]] <- data.frame(
                sample_id = s,
                x = P$tmat[idx, ax[1]],
                y = P$tmat[idx, ax[2]]
            )
            f <- P$contours[[k]]
            if (isTRUE(f$ok)) {
                e <- contour_ellipse(f)
                ell[[s]] <- data.frame(sample_id = s, x = e[, 1], y = e[, 2])
            }
        }
        pts <- do.call(rbind, pts)
        if (is.null(pts) || !nrow(pts)) {
            next
        }
        ell <- do.call(rbind, ell)
        fig <- ggplot2::ggplot(pts, ggplot2::aes(x = .data$x, y = .data$y)) +
            ggplot2::geom_point(size = 0.15, alpha = 0.25, colour = "grey30")
        if (!is.null(ell)) {
            fig <- fig +
                ggplot2::geom_path(
                    data = ell,
                    colour = "#2166AC",
                    linewidth = 0.6
                )
        }
        bad <- r[!r$fitted, , drop = FALSE]
        if (nrow(bad)) {
            fig <- fig +
                ggplot2::geom_text(
                    data = data.frame(sample_id = bad$sample_id),
                    ggplot2::aes(label = "not fitted"),
                    x = -Inf,
                    y = Inf,
                    hjust = -0.1,
                    vjust = 1.3,
                    colour = "#B2182B",
                    size = 3,
                    inherit.aes = FALSE
                )
        }
        fig <- fig +
            ggplot2::facet_wrap(~sample_id) +
            ggplot2::labs(
                x = r$marker_x[1],
                y = r$marker_y[1],
                title = paste0(k, ", fitted within ", r$within[1]),
                subtitle = sprintf(
                    paste(
                        "Cluster fitted per sample (mixture of t",
                        "distributions); the line is the %g contour"
                    ),
                    r$level[1]
                )
            ) +
            theme_cyto(9)
        ns <- length(unique(pts$sample_id))
        nc <- ceiling(sqrt(ns))
        f <- out_file(
            outdir,
            paste0(
                "contour_gates_",
                gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", k)),
                ".png"
            )
        )
        safe_ggsave(
            f,
            plot = fig,
            width = 2.2 * nc + 1,
            height = 2.2 * ceiling(ns / nc) + 1.2,
            dpi = dpi,
            limitsize = FALSE
        )
        log_msg("[fig] wrote ", f)
        out <- c(out, f)
    }
    invisible(out)
}
