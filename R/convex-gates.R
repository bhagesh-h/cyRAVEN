# Learning a gating strategy from a cluster
#
# cluster_gate_agreement() can show that a cluster matches no population of the
# specification, but not how to select its cells on an instrument or in FlowJo.
# Given a set of labelled cells (a cluster, a population, any mask), this file
# learns a short sequence of two-marker gates that reproduces the label. The
# output is a gating strategy: marker pairs, polygon vertices, and precision,
# recall and F1 at every level.
#
# A convex polygon is used because boundaries are often diagonal (CD4/CD8,
# CD14/CD16, FSC-A/FSC-H), and a rectangle of thresholds then includes other
# cells or loses target cells.
#
# A learned gate describes a group of cells. It does not show that the group is
# real or reproducible. It gives no p-value and is not used by the
# specification, the scoring or the tests.
#
# Fitting and scoring on the same cells gives results that are too good, so
# every metric is computed on cells held out of the fit. The value on the
# training cells is reported beside it.

# Fitting the gate
#
# A gate is the intersection of k half-planes: a cell x is inside when w_j . x +
# b_j > 0 for every j. For the fit this step function is replaced by
#
#     p(x) = prod_j sigmoid(s * (w_j . x + b_j))
#
# which approaches it as the steepness s grows. The fit minimises the
# class-weighted cross-entropy between p and the label plus a penalty on the
# size.
#
# L-BFGS-B is used because the problem is small and smooth (24 numbers at k =
# 8). The gradient has a closed form, see gate_objective(), so no learning rate
# and no automatic differentiation are needed.
#
# Four planes have fixed normals, the positive and negative directions of PC1
# and PC2 of the target cells. They form a box around the population and keep
# the gate bounded. Their offsets are free. The other k - 4 planes can cut
# corners off the box.
#
# The free normals are given by an angle, w_j = (cos t_j, sin t_j). With free
# vectors the length could grow without limit on separable data, because it
# sharpens the sigmoid and lowers the loss; the offsets then grow as well and
# the box no longer bounds the polygon. With unit vectors s * h_j is a signed
# distance times a fixed steepness, and the penalty needs no norms.

#' Log-likelihood and gradient of a soft convex gate
#'
#' Class-weighted binary cross-entropy between the soft gate membership
#' `prod_j sigmoid(s * (w_j . x + b_j))` and the label, plus a penalty on the
#' size of the gate. Cross-entropy alone leaves the planes free to move outwards
#' once the classes are separated. The penalty is the mean distance from each
#' plane to the centroid of the target cells; learn_convex_gate() chooses its
#' weight `lambda` on held-out cells.
#'
#' The membership is rescaled to `[eps, 1-eps]`, because the gradient contains
#' p/(1-p), which overflows for a non-target cell deep inside the gate.
#'
#' @param theta packed parameters: one angle per free plane, then every offset
#' @param X n x 2 matrix of marker values, scaled to the unit square
#' @param y 0/1 target indicator
#' @param wt per-cell weight
#' @param fixed_W 2 x 4 matrix of the frozen (PC-aligned) unit normals
#' @param centroid length-2 centroid of the target cells
#' @param s sigmoid steepness
#' @param lambda tightness penalty strength
#' @param eps membership clamp
#' @return objective value with a `gradient` attribute
#' @keywords internal
gate_objective <- function(
    theta,
    X,
    y,
    wt,
    fixed_W,
    centroid,
    s = 40,
    lambda = 0,
    eps = 1e-3
) {
    # theta holds one angle per free plane plus one offset per plane, so
    # length(theta) = 2 * n_free + k_fix and the plane count follows.
    k_fix <- ncol(fixed_W)
    n_free <- (length(theta) - k_fix) / 2
    k <- n_free + k_fix

    ang <- theta[seq_len(n_free)]
    ct <- cos(ang)
    st <- sin(ang)
    W <- cbind(rbind(ct, st), fixed_W) # every column unit length
    b <- theta[(n_free + 1L):length(theta)]

    H <- X %*% W # n x k half-space values
    H <- sweep(H, 2L, b, "+")
    sH <- s * H

    # plogis(., log.p = TRUE) is log(sigmoid(.)) computed without ever forming
    # sigmoid itself, so the product below is a sum and never underflows.
    u <- rowSums(stats::plogis(sH, log.p = TRUE)) # log p
    p <- exp(u)
    pc <- eps + (1 - 2 * eps) * p # clamped membership
    Wsum <- sum(wt)

    loss <- -sum(wt * (y * log(pc) + (1 - y) * log1p(-pc))) / Wsum

    # dL/dp' -> dL/du -> dL/dh_ij. The middle factor (1-2eps)*p is dp'/du.
    dL_dpc <- -wt * (y / pc - (1 - y) / (1 - pc)) / Wsum
    dL_du <- dL_dpc * (1 - 2 * eps) * p
    # d(log p)/dh_ij = s * (1 - sigmoid(s h_ij)); 1 - sigmoid is the upper tail.
    G <- (dL_du * s) * stats::plogis(sH, lower.tail = FALSE)

    # dh_ij/dt_j = x_i . (-sin t_j, cos t_j): the derivative of a unit normal
    # with respect to its own angle is the perpendicular unit vector.
    dW <- rbind(-st, ct) # 2 x n_free
    gth <- colSums(G[, seq_len(n_free), drop = FALSE] * (X %*% dW))
    gb <- colSums(G)

    if (lambda > 0) {
        # Every normal is unit length, so the signed distance from the centroid
        # to plane j is just w_j . m + b_j with no normalisation to carry
        # through the derivative.
        d <- as.vector(crossprod(W, centroid)) + b
        sgn <- sign(d)
        sgn[sgn == 0] <- 1
        loss <- loss + lambda * mean(abs(d))
        gb <- gb + lambda * sgn / k
        gth <- gth +
            lambda *
                sgn[seq_len(n_free)] *
                as.vector(crossprod(dW, centroid)) /
                k
    }

    attr(loss, "gradient") <- c(gth, gb)
    loss
}


#' Vertices of the polygon defined by an intersection of half-planes
#'
#' Tests every pair of planes, at most 66 pairs at the default of 12 planes.
#' Returns NULL when the region is empty or degenerate.
#'
#' @param W 2 x k matrix of normals
#' @param b length-k offsets
#' @param tol feasibility tolerance
#' @return matrix of vertices in draw order, or NULL
#' @keywords internal
halfplane_polygon <- function(W, b, tol = 1e-9) {
    k <- ncol(W)
    if (k < 3L) {
        return(NULL)
    }
    pairs <- utils::combn(k, 2L)
    pts <- vector("list", ncol(pairs))
    for (i in seq_len(ncol(pairs))) {
        j1 <- pairs[1L, i]
        j2 <- pairs[2L, i]
        A <- rbind(W[, j1], W[, j2])
        if (abs(det(A)) < 1e-12) {
            next
        } # parallel planes
        x <- tryCatch(solve(A, c(-b[j1], -b[j2])), error = function(e) NULL)
        if (is.null(x)) {
            next
        }
        if (all(as.vector(crossprod(W, x)) + b >= -tol)) pts[[i]] <- x
    }
    pts <- do.call(rbind, pts)
    if (is.null(pts) || nrow(pts) < 3L) {
        return(NULL)
    }
    pts <- unique(round(pts, 10L))
    if (nrow(pts) < 3L) {
        return(NULL)
    }
    # Order by angle about the centroid. The region is convex, so this is the
    # boundary order; chull() would also work and does strictly more.
    ctr <- colMeans(pts)
    pts[order(atan2(pts[, 2L] - ctr[2L], pts[, 1L] - ctr[1L])), , drop = FALSE]
}


#' Which points fall inside a polygon
#'
#' Uses the winding number, which gives the same answer for a point on an edge
#' whatever the orientation of the polygon. Vectorised over points.
#'
#' @param xy n x 2 matrix of points
#' @param poly m x 2 matrix of polygon vertices in order
#' @return logical vector
#' @keywords internal
point_in_polygon <- function(xy, poly) {
    if (is.null(poly) || nrow(poly) < 3L) {
        return(rep(FALSE, nrow(xy)))
    }
    n <- nrow(xy)
    m <- nrow(poly)
    wind <- integer(n)
    x <- xy[, 1L]
    y <- xy[, 2L]
    for (i in seq_len(m)) {
        j <- if (i == m) 1L else i + 1L
        x1 <- poly[i, 1L]
        y1 <- poly[i, 2L]
        x2 <- poly[j, 1L]
        y2 <- poly[j, 2L]
        # Side of the directed edge (x1,y1)->(x2,y2) each point lies on.
        side <- (x2 - x1) * (y - y1) - (x - x1) * (y2 - y1)
        up <- y1 <= y & y2 > y & side > 0
        down <- y1 > y & y2 <= y & side < 0
        wind <- wind + up - down
    }
    wind != 0L
}


#' Precision, recall and F1 for a binary gate
#'
#' Recall is measured against `n_target_total`, the size of the original
#' population, so in a hierarchy it includes the cells lost at earlier levels.
#'
#' @param inside logical, gate membership
#' @param y 0/1 target indicator
#' @param n_target_total denominator for recall
#' @return named numeric vector
#' @keywords internal
gate_metrics <- function(inside, y, n_target_total = sum(y == 1)) {
    tp <- sum(inside & y == 1)
    fp <- sum(inside & y == 0)
    prec <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
    rec <- if (n_target_total > 0) tp / n_target_total else NA_real_
    f1 <- if (!is.na(prec) && !is.na(rec) && (prec + rec) > 0) {
        2 * prec * rec / (prec + rec)
    } else {
        NA_real_
    }
    c(
        precision = prec,
        recall = rec,
        f1 = f1,
        tp = tp,
        fp = fp,
        n_in_gate = tp + fp
    )
}


#' Learn a convex two-marker gate for a labelled set of cells
#'
#' Fits an intersection of half-planes that separates the `y == 1` cells from
#' the rest in the plane of two markers, and reports how well it does on
#' held-out cells.
#'
#' The tightness `lambda` is chosen by the function: it fits at each value of
#' `lambda_grid`, scores every fit on held-out cells, keeps the best and refines
#' once around it.
#'
#' Two polygons are returned. `polygon` is the fitted intersection. `hull` is
#' the convex hull of the target cells inside it: tighter and usually more
#' precise, but it follows the training cells more closely. Both have their own
#' held-out metrics.
#'
#' @param X n x 2 numeric matrix of marker values (arcsinh scale)
#' @param y 0/1 or logical target indicator, length n
#' @param n_planes total half-planes; 4 are PC-aligned and fixed, the rest free
#' @param s_schedule sigmoid steepness. Supplying several increasing values
#'   anneals: each fit warm-starts the next. The default is a single value,
#'   because annealing measured no reliable improvement (+0.002 to +0.007 F1 on
#'   the cases tried, inside the seed-to-seed spread) for roughly twice the
#'   runtime. It is left available for a dataset where the fit does get stuck
#' @param lambda_grid tightness values to search
#' @param holdout fraction of cells reserved for evaluation, stratified by
#'   label; half of them choose the penalty and the other half give the
#'   reported held-out metrics
#' @param n_target_total recall denominator; defaults to the targets supplied
#' @param max_cells subsample ceiling for the fit
#' @param seed RNG seed; the stream is restored on exit
#' @return list with `polygon`, `hull`, `metrics`, `metrics_hull`,
#'   `metrics_insample`, `lambda`, `W`, `b`, `markers`, or NULL if no gate could
#'   be fitted
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 4, n_cells = 1500)
#' X <- as.matrix(x$cells[, c("CD3", "CD4")])
#' gate <- learn_convex_gate(X, x$cells$population_label == "CD4 T cells")
#' gate$polygon
#' gate$metrics
#' @export
learn_convex_gate <- function(
    X,
    y,
    n_planes = 8L,
    s_schedule = 800,
    lambda_grid = c(0, 0.5, 1, 2, 4, 8),
    holdout = 0.3,
    n_target_total = NULL,
    max_cells = 20000L,
    seed = 42L
) {
    s_schedule <- sort(unique(as.numeric(s_schedule)))
    if (
        !length(s_schedule) ||
            any(!is.finite(s_schedule)) ||
            any(s_schedule <= 0)
    ) {
        stop("s_schedule must be positive and finite", call. = FALSE)
    }
    X <- as.matrix(X)
    if (ncol(X) != 2L) {
        return(NULL)
    }
    y <- as.integer(as.logical(y))
    ok <- stats::complete.cases(X) & !is.na(y)
    X <- X[ok, , drop = FALSE]
    y <- y[ok]
    if (sum(y == 1) < 20L || sum(y == 0) < 20L) {
        return(NULL)
    }
    if (is.null(n_target_total)) {
        n_target_total <- sum(y == 1)
    }

    local_draws(seed)

    if (nrow(X) > max_cells) {
        n_before <- sum(y == 1)
        keep <- sort(sample(nrow(X), max_cells))
        X <- X[keep, , drop = FALSE]
        y <- y[keep]
        # The recall denominator has to follow the subsample. It is expressed in
        # the population the CALLER passed, and from here on every count is
        # taken over the retained cells, so leaving it alone divides in-gate
        # targets by a denominator from a larger set and understates recall by
        # exactly the subsample ratio, 0.5 at the default ceiling against 40,000
        # cells, which reads as "the gate loses half the population" and is
        # entirely an artefact.
        if (n_before > 0L) {
            n_target_total <- as.numeric(n_target_total) *
                sum(y == 1) /
                n_before
        }
    }

    # Scale to the unit square on robust limits. The sigmoid steepness s is a
    # property of that scale, so without this it would have to be retuned for
    # every marker pair; outlier-driven min/max would do the same thing more
    # subtly, by squeezing the bulk of the data into a corner.
    lo <- apply(X, 2L, stats::quantile, 0.001, na.rm = TRUE)
    hi <- apply(X, 2L, stats::quantile, 0.999, na.rm = TRUE)
    rng <- hi - lo
    rng[rng <= 0] <- 1
    Z <- sweep(sweep(X, 2L, lo, "-"), 2L, rng, "/")

    # Stratified split: an unstratified one can hand a rare population a test
    # set with no positives at all, and every metric below would then be NA or 0
    # for reasons that have nothing to do with the gate.
    idx_pos <- which(y == 1)
    idx_neg <- which(y == 0)
    te <- c(
        sample(idx_pos, max(1L, floor(holdout * length(idx_pos)))),
        sample(idx_neg, max(1L, floor(holdout * length(idx_neg))))
    )
    tr <- setdiff(seq_along(y), te)
    if (sum(y[tr] == 1) < 10L || sum(y[te] == 1) < 5L) {
        tr <- seq_along(y)
        te <- tr
    }
    # The penalty is chosen on one half of the held-out cells and the result is
    # reported on the other. Otherwise the reported F1 would be the maximum over
    # the grid. The two halves are stratified by label. With too few target
    # cells for both, the same cells are used.
    va <- te
    te_pos <- te[y[te] == 1]
    te_neg <- te[y[te] == 0]
    if (!identical(te, tr) && length(te_pos) >= 10L && length(te_neg) >= 10L) {
        va <- c(
            sample(te_pos, floor(length(te_pos) / 2)),
            sample(te_neg, floor(length(te_neg) / 2))
        )
        te <- setdiff(te, va)
    }

    n_fix <- 4L
    n_planes <- max(n_fix + 1L, as.integer(n_planes))
    n_free <- n_planes - n_fix

    tgt <- Z[tr[y[tr] == 1], , drop = FALSE]
    centroid <- colMeans(tgt)
    pc <- tryCatch(
        stats::prcomp(tgt, center = TRUE, scale. = FALSE),
        error = function(e) NULL
    )
    axes <- if (is.null(pc)) diag(2L) else pc$rotation[, 1:2, drop = FALSE]
    fixed_W <- cbind(axes[, 1L], -axes[, 1L], axes[, 2L], -axes[, 2L])

    # Class weight: the ratio of the two classes, so that both have the same
    # total influence and a population of 0.4% is not ignored. The weight has no
    # upper limit; at a ratio of 268:1 a limit made no difference. Very small
    # populations are refused by the minimum number of target cells above.
    w_pos <- max(1, sum(y[tr] == 0) / max(1, sum(y[tr] == 1)))
    wt <- ifelse(y[tr] == 1, w_pos, 1)

    # Recall denominator for the held-out set. When this is called from
    # explain_cluster(), n_target_total is the size of the ORIGINAL population,
    # larger than the targets still present at this level, so it has to be
    # apportioned by the share of surviving targets the split put in the test
    # set, not by the share of all cells. Getting that wrong makes deep levels
    # look better than they are, which is the one direction a hierarchy must not
    # err in.
    n_te_tgt <- n_target_total * sum(y[te] == 1) / max(1L, sum(y == 1))
    n_va_tgt <- n_target_total * sum(y[va] == 1) / max(1L, sum(y == 1))

    # The observed range of the data as four half-planes, intersected with the
    # fitted ones before the polygon is formed. A boundary beyond the data would
    # be an extrapolation and could not be plotted on the axes. Planes that
    # restrict nothing then give no distant vertices.
    #
    # The box is the full range of Z. The scaling above uses the 0.1 and 99.9
    # percentiles, so some cells lie outside [0, 1]. A limit at 0 and 1 would
    # lose recall for populations in the extreme tail.
    zlo <- apply(Z, 2L, min)
    zhi <- apply(Z, 2L, max)
    pad <- 0.02 * pmax(zhi - zlo, .Machine$double.eps)
    box_W <- cbind(c(1, 0), c(-1, 0), c(0, 1), c(0, -1))
    box_b <- c(
        -(zlo[1L] - pad[1L]),
        zhi[1L] + pad[1L],
        -(zlo[2L] - pad[2L]),
        zhi[2L] + pad[2L]
    )

    fit_one <- function(lambda) {
        # The free planes start at evenly spaced directions, so the fit does not
        # depend on random numbers.
        ang0 <- seq(pi / 4, by = 2 * pi / max(1L, n_free), length.out = n_free)
        W0 <- rbind(cos(ang0), sin(ang0))
        th <- c(
            ang0,
            -as.vector(crossprod(cbind(W0, fixed_W), centroid)) + 0.25
        )

        # Steepness. s sets how closely the relaxation follows the hard gate:
        # the transition is about 4/s wide in units of the scaled axis, 8% of
        # the range at s = 50 and 0.5% at s = 800. On a simulated diagonal
        # population F1 rose from 0.86 at s = 40 to 0.98 at s = 800.
        #
        # With a steep sigmoid, cells far from every boundary give no gradient.
        # Annealing (a soft fit first, then steeper ones) is the usual remedy.
        # It is available and off by default, because it gave no reliable gain:
        # the planes start around the centre of the target cells, where the
        # gradients are not zero.
        fit <- NULL
        for (s_now in s_schedule) {
            obj <- function(t) {
                gate_objective(
                    t,
                    Z[tr, , drop = FALSE],
                    y[tr],
                    wt,
                    fixed_W,
                    centroid,
                    s_now,
                    lambda
                )
            }
            f <- tryCatch(
                stats::optim(
                    th,
                    fn = function(t) as.numeric(obj(t)),
                    gr = function(t) attr(obj(t), "gradient"),
                    method = "L-BFGS-B",
                    control = list(maxit = 300L, factr = 1e9)
                ),
                error = function(e) NULL
            )
            if (is.null(f)) {
                break
            }
            th <- f$par
            fit <- f
        }
        if (is.null(fit)) {
            return(NULL)
        }

        ang <- fit$par[seq_len(n_free)]
        W <- cbind(rbind(cos(ang), sin(ang)), fixed_W)
        b <- fit$par[(n_free + 1L):length(fit$par)]
        poly <- halfplane_polygon(cbind(W, box_W), c(b, box_b))
        if (is.null(poly)) {
            return(NULL)
        }
        inside <- point_in_polygon(Z, poly)
        list(
            W = W,
            b = b,
            polygon = poly,
            inside = inside,
            lambda = lambda,
            score = gate_metrics(inside[va], y[va], n_va_tgt)[["f1"]]
        )
    }

    best <- NULL
    for (lam in lambda_grid) {
        f <- fit_one(lam)
        if (
            !is.null(f) &&
                !is.na(f$score) &&
                (is.null(best) || f$score > best$score)
        ) {
            best <- f
        }
    }
    if (is.null(best)) {
        return(NULL)
    }
    # One refinement around the best value. F1 is flat near its optimum, so a
    # second one changes little.
    step <- max(diff(sort(unique(c(0, lambda_grid))))) / 2
    for (lam in c(best$lambda - step, best$lambda + step)) {
        if (lam < 0) {
            next
        }
        f <- fit_one(lam)
        if (!is.null(f) && !is.na(f$score) && f$score > best$score) best <- f
    }

    m_te <- gate_metrics(best$inside[te], y[te], n_te_tgt)
    m_tr <- gate_metrics(
        best$inside[tr],
        y[tr],
        n_target_total * sum(y[tr] == 1) / max(1L, sum(y == 1))
    )

    # Hull tightening, fitted on TRAINING targets only. Drawing it around every
    # target including the held-out ones would make its held-out metrics
    # meaningless, it would be scored on cells it was built to contain.
    hull_poly <- NULL
    m_hull <- NULL
    inside_tr_tgt <- best$inside & seq_along(y) %in% tr & y == 1
    if (sum(inside_tr_tgt) >= 3L) {
        ptsh <- Z[inside_tr_tgt, , drop = FALSE]
        hv <- tryCatch(grDevices::chull(ptsh), error = function(e) NULL)
        if (!is.null(hv) && length(hv) >= 3L) {
            hull_poly <- ptsh[hv, , drop = FALSE]
            m_hull <- gate_metrics(
                point_in_polygon(Z[te, , drop = FALSE], hull_poly),
                y[te],
                n_te_tgt
            )
        }
    }

    unscale <- function(poly) {
        if (is.null(poly)) {
            return(NULL)
        }
        out <- sweep(sweep(poly, 2L, rng, "*"), 2L, lo, "+")
        colnames(out) <- colnames(X)
        out
    }

    list(
        polygon = unscale(best$polygon),
        hull = unscale(hull_poly),
        metrics = m_te,
        metrics_hull = m_hull,
        metrics_insample = m_tr,
        lambda = best$lambda,
        W = best$W,
        b = best$b,
        scale = list(lo = lo, rng = rng),
        n_planes = n_planes,
        markers = colnames(X),
        n_train = length(tr),
        n_test = length(te)
    )
}


#' Rank markers by how differently they are distributed in targets and the rest
#'
#' Compares the median, the 1st and the 99th percentile, so a marker that
#' differs in spread and not in its centre is also found. Values are first
#' scaled to the unit interval, so that markers with a wider axis do not rank
#' higher.
#'
#' @param X n x m matrix of marker values
#' @param y 0/1 target indicator
#' @return data.frame of marker and score, best first
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' X <- as.matrix(x$cells[, c("CD3", "CD4", "CD8", "CD19", "CD14")])
#' rank_gate_markers(X, x$cells$population_label == "B cells")
#' @export
rank_gate_markers <- function(X, y) {
    X <- as.matrix(X)
    y <- as.integer(as.logical(y))
    if (!ncol(X) || sum(y == 1) < 5L || sum(y == 0) < 5L) {
        return(NULL)
    }
    qs <- function(v) {
        stats::quantile(v, c(0.5, 0.01, 0.99), na.rm = TRUE, names = FALSE)
    }
    sc <- vapply(
        seq_len(ncol(X)),
        function(j) {
            v <- X[, j]
            r <- range(v, na.rm = TRUE)
            if (!all(is.finite(r)) || diff(r) <= 0) {
                return(NA_real_)
            }
            v <- (v - r[1L]) / diff(r)
            mean((qs(v[y == 1]) - qs(v[y == 0]))^2)
        },
        numeric(1)
    )
    out <- data.frame(
        marker = colnames(X),
        score = sc,
        stringsAsFactors = FALSE
    )
    out <- out[is.finite(out$score), , drop = FALSE]
    if (!nrow(out)) {
        return(NULL)
    }
    out[order(-out$score), , drop = FALSE]
}


#' Learn a hierarchical gating strategy for one labelled population
#'
#' Picks the two most discriminating markers among the remaining cells, fits a
#' convex gate in their plane, keeps the cells inside, and repeats. The result
#' has the form of a manual gating strategy and can be drawn by hand.
#'
#' Each level can only lower recall, so the strategy stops when F1 improves by
#' less than `min_gain`. It also stops when a level cannot be fitted, and
#' returns the levels before it.
#'
#' @param X n x m matrix of marker values (arcsinh scale)
#' @param y 0/1 or logical target indicator
#' @param max_depth maximum gates in the strategy
#' @param min_gain minimum held-out F1 improvement to justify another level
#' @param markers optional restriction of the marker set
#' @param ... passed to [learn_convex_gate()]
#' @return list(levels = list of gates, summary = data.frame, best_depth), or
#'   NULL
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 4, n_cells = 1500)
#' X <- as.matrix(x$cells[, c("CD3", "CD4", "CD8", "CD19")])
#' strategy <- explain_cluster(X, x$cells$population_label == "CD4 T cells")
#' strategy$summary
#' @export
explain_cluster <- function(
    X,
    y,
    max_depth = 4L,
    min_gain = 0.02,
    markers = NULL,
    ...
) {
    X <- as.matrix(X)
    if (!is.null(markers)) {
        X <- X[, intersect(markers, colnames(X)), drop = FALSE]
    }
    keep <- vapply(
        seq_len(ncol(X)),
        function(j) {
            v <- X[, j]
            sum(is.finite(v)) > 0 && diff(range(v, na.rm = TRUE)) > 0
        },
        logical(1)
    )
    X <- X[, keep, drop = FALSE]
    if (ncol(X) < 2L) {
        return(NULL)
    }

    y <- as.integer(as.logical(y))
    n_total <- sum(y == 1)
    if (n_total < 20L) {
        return(NULL)
    }

    alive <- rep(TRUE, nrow(X))
    used <- character(0)
    levels_out <- list()
    rows <- list()
    best_f1 <- -Inf

    for (d in seq_len(as.integer(max_depth))) {
        if (sum(alive & y == 1) < 20L || sum(alive & y == 0) < 20L) {
            break
        }
        rk <- rank_gate_markers(
            X[alive, setdiff(colnames(X), used), drop = FALSE],
            y[alive]
        )
        if (is.null(rk) || nrow(rk) < 2L) {
            break
        }
        pair <- rk$marker[1:2]

        # n_total, not a share of it: learn_convex_gate() rescales the
        # denominator to whatever split and subsample it ends up using, by the
        # fraction of the targets PRESENT that it retained. Pre-scaling here by
        # the fraction of CELLS still alive would double-count the same
        # shrinkage and would use the wrong quantity to do it, a gate that drops
        # many non-targets and no targets would appear to lose recall it never
        # lost.
        g <- learn_convex_gate(
            X[alive, pair, drop = FALSE],
            y[alive],
            n_target_total = n_total,
            ...
        )
        if (is.null(g)) {
            break
        }

        inside <- point_in_polygon(X[alive, pair, drop = FALSE], g$polygon)
        new_alive <- alive
        new_alive[alive] <- inside
        cum <- gate_metrics(new_alive, y, n_total)

        if (d > 1L && !is.na(cum[["f1"]]) && cum[["f1"]] < best_f1 + min_gain) {
            break
        }
        if (!is.na(cum[["f1"]])) {
            best_f1 <- max(best_f1, cum[["f1"]])
        }

        g$depth <- d
        g$pair <- pair
        g$cumulative <- cum
        levels_out[[d]] <- g
        rows[[d]] <- data.frame(
            depth = d,
            marker_x = pair[1L],
            marker_y = pair[2L],
            lambda = g$lambda,
            holdout_precision = unname(round(g$metrics[["precision"]], 4)),
            holdout_recall = unname(round(g$metrics[["recall"]], 4)),
            holdout_f1 = unname(round(g$metrics[["f1"]], 4)),
            insample_f1 = unname(round(g$metrics_insample[["f1"]], 4)),
            hull_holdout_f1 = if (is.null(g$metrics_hull)) {
                NA_real_
            } else {
                unname(round(g$metrics_hull[["f1"]], 4))
            },
            cumulative_precision = unname(round(cum[["precision"]], 4)),
            cumulative_recall = unname(round(cum[["recall"]], 4)),
            cumulative_f1 = unname(round(cum[["f1"]], 4)),
            cells_in_gate = as.integer(sum(new_alive)),
            targets_in_gate = as.integer(sum(new_alive & y == 1)),
            stringsAsFactors = FALSE
        )

        alive <- new_alive
        used <- c(used, pair)
    }

    levels_out <- Filter(Negate(is.null), levels_out)
    if (!length(levels_out)) {
        return(NULL)
    }
    summ <- do.call(rbind, rows)
    list(
        levels = levels_out,
        summary = summ,
        best_depth = summ$depth[which.max(summ$cumulative_f1)],
        n_target_total = n_total
    )
}


#' Propose gating strategies for clusters the spec does not describe
#'
#' [cluster_gate_agreement()] finds clusters whose cells have no population
#' label, or whose main label covers only part of them. This runs
#' [explain_cluster()] on the largest of them, at most `max_clusters`, and logs
#' how many were left out.
#'
#' @param cells embedding cell table carrying the marker columns
#' @param cluster integer vector from [run_unsupervised_clusters()]
#' @param features marker columns to gate on
#' @param agreement the list returned by [cluster_gate_agreement()]
#' @param max_clusters ceiling on how many strategies to derive
#' @param min_cells smallest cluster worth explaining
#' @param purity_max only explain clusters no cleaner than this (percent)
#' @param ... passed to [explain_cluster()]
#' @return list(summary, polygons, strategies), or NULL
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 4, n_cells = 1500)
#' features <- c("CD3", "CD4", "CD8", "CD19", "CD14")
#' cluster <- kmeans(x$cells[, features], 4)$cluster
#' a <- cluster_gate_agreement(x$cells, cluster)
#' e <- explain_unmatched_clusters(
#'     x$cells,
#'     cluster,
#'     features,
#'     a,
#'     max_clusters = 1,
#'     purity_max = 100
#' )
#' e$summary
#' @export
explain_unmatched_clusters <- function(
    cells,
    cluster,
    features,
    agreement,
    max_clusters = 4L,
    min_cells = 200L,
    purity_max = 80,
    ...
) {
    if (is.null(agreement) || is.null(agreement$per_cluster)) {
        return(NULL)
    }
    feats <- intersect(features, names(cells))
    if (length(feats) < 2L) {
        return(NULL)
    }

    pc <- agreement$per_cluster
    cand <- pc[
        pc$n_cells >= min_cells &
            (grepl("^UNDESCRIBED", pc$interpretation) |
                pc$purity_pct <= purity_max),
        ,
        drop = FALSE
    ]
    if (!nrow(cand)) {
        log_msg(
            "  gate proposals: every cluster already matches a described ",
            "population -- nothing to explain"
        )
        return(NULL)
    }
    cand <- cand[order(-cand$n_cells), , drop = FALSE]
    n_drop <- max(0L, nrow(cand) - max_clusters)
    if (n_drop > 0L) {
        log_msg(
            "  gate proposals: ",
            nrow(cand),
            " cluster(s) qualify; deriving strategies for the ",
            max_clusters,
            " largest and skipping ",
            n_drop,
            " smaller one(s)"
        )
    }
    cand <- utils::head(cand, max_clusters)

    X <- as.matrix(cells[, feats, drop = FALSE])
    strategies <- list()
    srows <- list()
    prows <- list()

    for (i in seq_len(nrow(cand))) {
        k <- cand$cluster[i]
        st <- tryCatch(
            explain_cluster(X, as.integer(cluster == k), ...),
            error = function(e) NULL
        )
        if (is.null(st)) {
            log_msg(
                "  gate proposals: cluster ",
                k,
                " -- no gate could be fitted"
            )
            next
        }
        strategies[[as.character(k)]] <- st
        s <- st$summary
        s$cluster <- k
        s$dominant_gate_label <- cand$dominant_gate_label[i]
        s$cluster_purity_pct <- cand$purity_pct[i]
        srows[[length(srows) + 1L]] <- s
        for (lv in st$levels) {
            p <- lv$polygon
            if (is.null(p)) {
                next
            }
            prows[[length(prows) + 1L]] <- data.frame(
                cluster = k,
                depth = lv$depth,
                marker_x = lv$pair[1L],
                marker_y = lv$pair[2L],
                vertex = seq_len(nrow(p)),
                x_asinh = round(p[, 1L], 6),
                y_asinh = round(p[, 2L], 6),
                stringsAsFactors = FALSE
            )
        }
        b <- s[s$depth == st$best_depth, , drop = FALSE]
        log_msg(
            "  gate proposals: cluster ",
            k,
            " -> ",
            paste(
                vapply(
                    st$levels,
                    function(l) {
                        paste(l$pair, collapse = "/")
                    },
                    character(1)
                ),
                collapse = " then "
            ),
            "  (held-out F1 ",
            format(round(b$cumulative_f1, 3), nsmall = 3),
            " at depth ",
            st$best_depth,
            ")"
        )
    }

    if (!length(srows)) {
        return(NULL)
    }
    list(
        summary = do.call(rbind, srows),
        polygons = do.call(rbind, prows),
        strategies = strategies
    )
}


#' Draw a proposed gating strategy, one panel per gate
#'
#' The target cells are drawn last, on top of the other cells in grey. The
#' subtitle gives the metrics on held-out cells.
#'
#' @param X marker matrix used to derive the strategy
#' @param y 0/1 target indicator
#' @param strategy the list returned by [explain_cluster()]
#' @param outfile path to write to
#' @param label name of the population being explained
#' @param colors Named list of colours; defaults to the package palette. Default
#'   `fcs_colors()`.
#' @param dpi Raster resolution. Default `300`.
#' @return the assembled plot, invisibly
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 4, n_cells = 1500)
#' X <- as.matrix(x$cells[, c("CD3", "CD4", "CD8")])
#' target <- x$cells$population_label == "CD4 T cells"
#' strategy <- explain_cluster(X, target)
#' out <- tempfile(fileext = ".png")
#' fig_gate_strategy(X, target, strategy, out, label = "CD4 T cells", dpi = 100)
#' file.exists(out)
#' @export
fig_gate_strategy <- function(
    X,
    y,
    strategy,
    outfile,
    label = "cluster",
    colors = fcs_colors(),
    dpi = 300
) {
    if (is.null(strategy) || !length(strategy$levels)) {
        return(invisible(NULL))
    }
    X <- as.matrix(X)
    y <- as.integer(as.logical(y))
    lv <- strategy$levels
    alive <- rep(TRUE, nrow(X))
    panels <- list()

    for (g in lv) {
        pr <- g$pair
        sub <- data.frame(
            x = X[alive, pr[1L]],
            y = X[alive, pr[2L]],
            tag = ifelse(y[alive] == 1, "target", "other"),
            stringsAsFactors = FALSE
        )
        # The panel is a picture of a decision, so it shows the cells the
        # decision was actually made on, those still alive at this level, not
        # all cells.
        if (nrow(sub) > 60000L) {
            sub <- sub[sort(sample(nrow(sub), 60000L)), , drop = FALSE]
        }
        sub <- sub[order(sub$tag == "target"), , drop = FALSE]
        aes_pt <- auto_point_aes(nrow(sub))
        poly <- as.data.frame(g$polygon)
        names(poly) <- c("x", "y")

        m <- g$metrics
        p <- ggplot2::ggplot(sub, ggplot2::aes(x = x, y = y)) +
            ggplot2::geom_point(
                ggplot2::aes(colour = tag),
                size = aes_pt$size,
                alpha = aes_pt$alpha,
                show.legend = (g$depth == 1L)
            ) +
            ggplot2::geom_polygon(
                data = poly,
                ggplot2::aes(x = x, y = y),
                fill = NA,
                linewidth = 0.7,
                colour = colors$gate_highlight %||% "#D62728"
            ) +
            ggplot2::scale_colour_manual(
                values = c(
                    target = colors$gate_target %||% "#E8112D",
                    other = colors$gate_nontarget %||% "grey75"
                ),
                breaks = c("target", "other"),
                labels = c(paste0(label, " (target)"), "all other cells"),
                name = NULL
            ) +
            ggplot2::labs(
                x = pretty_label(pr[1L]),
                y = pretty_label(pr[2L]),
                title = paste0("Gate ", g$depth, ": ", pr[1L], " / ", pr[2L]),
                subtitle = wrap_plot_text(
                    sprintf(
                        "Precision %.2f, recall %.2f, F1 %.2f on test cells (F1 %.2f on the cells used for the fit)",
                        m[["precision"]],
                        m[["recall"]],
                        m[["f1"]],
                        g$metrics_insample[["f1"]]
                    ),
                    width_in = 5
                )
            ) +
            theme_cyto(colors = colors) +
            ggplot2::guides(
                colour = ggplot2::guide_legend(
                    override.aes = list(size = 2.5, alpha = 1)
                )
            )
        panels[[length(panels) + 1L]] <- p

        inside <- point_in_polygon(X[alive, pr, drop = FALSE], g$polygon)
        alive[alive] <- inside
    }

    ncol_use <- min(length(panels), 3L)
    fig <- patchwork::wrap_plots(panels, ncol = ncol_use) +
        patchwork::plot_annotation(
            title = paste0("Proposed gates for ", label),
            subtitle = wrap_plot_text(
                paste0(
                    "Gates learned from the data, not from the config. Each ",
                    "panel shows the cells left by the previous gate. ",
                    "Precision, recall and F1 are measured on cells that were ",
                    "not used for the fit. The figure suggests how to gate ",
                    "these cells; it does not prove that they are a separate ",
                    "population."
                ),
                width_in = 5.2 * ncol_use
            ),
            theme = ggplot2::theme(
                plot.title = ggplot2::element_text(face = "bold", size = 13),
                plot.subtitle = ggplot2::element_text(
                    size = 9,
                    colour = colors$subtitle_text %||% "grey35"
                ),
                plot.title.position = "plot"
            )
        )

    nrow_use <- ceiling(length(panels) / ncol_use)
    safe_ggsave(
        outfile,
        plot = fig,
        width = 5.2 * ncol_use,
        height = 4.9 * nrow_use + 0.9,
        dpi = dpi,
        limitsize = FALSE
    )
    log_msg("[fig] wrote ", outfile, " (", length(panels), " gate(s))")
    invisible(fig)
}
