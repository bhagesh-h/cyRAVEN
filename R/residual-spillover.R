# Residual spillover: errors of compensation and unmixing
#
# With a wrong spillover value or reference spectrum the median of the receiver
# changes with the source (Roederer 2001). The valley of the receiver and the
# cut then move in every sample. `trend_rho` in spreading_pairs.csv shows some
# of this, but it has no size and no validated limit.
#
# Two measures from two sources:
#
# (a) The Secondary Stain Index of CompensAID (Olsman et al. 2026, Cytometry A).
# Among the events negative for the receiver, the negatives of the source (below
# cut - d) are compared with its positives (above cut + d). The positives are
# divided into four segments of equal width from cut + d to their maximum,
# merged from the top until each holds 50 events (.MergeSegments).
# SSI = (median receiver in the brightest segment - median receiver of the
# source negatives) / (2 x SD of the source negatives).
# CompensAID flags a pair at SSI < -1. The cuts are those of cyRAVEN per sample
# and not flowDensity::deGate. The band d is that of CompensAID: 10% of half the
# populated range of all marker channels (.DetermineCenter, bins of width one,
# the highest bin with 5% of the tallest). CompensAID validated -1 on a logicle
# scale. It is not validated on the arcsinh scale of cyRAVEN.
#
# (b) The residual slope on the linear scale, as in AutoSpectral's
# .fix.envelope.slope(). A Huber line (k = 1.345) of the receiver on the source
# is fitted through the receiver-negative events. "Negative" is decided after
# the current slope is removed, and the two steps are repeated (at most three
# times, until the change is below 5%). Deciding on the raw receiver would leave
# out the bright source events that carry the residual. `coverage` is the share
# of the brightest third of the source positives that is still receiver-negative
# once the slope is removed. A receiver that is positive only through spillover
# returns to the negatives, an expressed one does not, so a coverage below 0.10
# (AutoSpectral's min.negative.frac) means that the pair cannot be judged.
#
# The two directions are read differently. Source positives below the negatives
# of the receiver are no expression, but they can be another cell type with a
# lower background. On whole blood with the matrix of the files, CD19 -> CD56
# and CD19 -> CD3 have SSI -1.8 and -1.3 in the dimmest and in the brightest
# segment, without a slope among the B cells. A compensation error grows with
# the intensity of the source, so "too much subtracted" also needs a slope among
# the receiver-negative source positives whose 95% interval excludes zero
# (`median_trend_z` < -1.96). Raising the coefficient CD4 -> CD19 by 10% and 20%
# gave this: SSI -0.45 to -1.41 across the segments and a slope of -0.087 among
# the CD4+ cells. A residual above the negatives is spillover or co-expression.
# The data separate them only when the coverage shows that the signal disappears
# with the slope; without a trend it is read as a difference of the background.
#
# Licences: CompensAID is GPL-3 and AutoSpectral AGPL-3. No code is copied; both
# methods are implemented from the descriptions above.

#' Huber regression slope by iteratively reweighted least squares
#'
#' @param x,y numeric vectors
#' @param k Huber tuning constant
#' @param max_iter,tol iteration limits
#' @param start optional c(intercept, slope) to start from
#' @return c(intercept, slope, se_slope)
#' @keywords internal
huber_line <- function(
    x,
    y,
    k = 1.345,
    max_iter = 50L,
    tol = 1e-6,
    start = NULL
) {
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]
    y <- y[ok]
    if (length(x) < 3L || stats::var(x) == 0) {
        return(c(NA_real_, NA_real_, NA_real_))
    }
    b <- if (!is.null(start) && all(is.finite(start))) {
        start
    } else {
        stats::coef(stats::lm.fit(cbind(1, x), y))
    }
    w <- rep(1, length(x))
    s <- NA_real_
    for (i in seq_len(max_iter)) {
        r <- y - b[1] - b[2] * x
        s <- stats::mad(r)
        if (!is.finite(s) || s <= 0) {
            s <- stats::sd(r)
        }
        if (!is.finite(s) || s <= 0) {
            break
        }
        u <- abs(r / s)
        w <- ifelse(u <= k, 1, k / u)
        xm <- sum(w * x) / sum(w)
        ym <- sum(w * y) / sum(w)
        sxx <- sum(w * (x - xm)^2)
        if (sxx <= 0) {
            break
        }
        b_new <- c(0, sum(w * (x - xm) * (y - ym)) / sxx)
        b_new[1] <- ym - b_new[2] * xm
        done <- all(abs(b_new - b) <= tol * pmax(1, abs(b)))
        b <- b_new
        if (done) break
    }
    xm <- sum(w * x) / sum(w)
    se <- if (is.finite(s)) s / sqrt(sum(w * (x - xm)^2)) else NA_real_
    c(unname(b), se)
}

#' CompensAID's separation band for one sample
#'
#' 10% of half the populated range of all marker channels: unit-width bins over
#' every marker value, the highest bin holding at least 5% of the tallest.
#'
#' @param tmat transformed marker matrix (cells x markers)
#' @return the band half-width, in analysis units
#' @keywords internal
ssi_band <- function(tmat) {
    v <- as.vector(tmat)
    v <- v[is.finite(v)]
    if (!length(v)) {
        return(NA_real_)
    }
    br <- seq(round(min(v)) - 1, round(max(v)) + 1, by = 1)
    h <- graphics::hist(v, breaks = br, plot = FALSE)
    mids <- ceiling(h$mids)
    max_bin <- max(mids[h$counts >= 0.05 * max(h$counts)])
    0.10 * max_bin / 2
}

#' Secondary Stain Index of one ordered pair, on a sample's own cuts
#'
#' @param xs source values, ys receiver values (analysis scale)
#' @param cut_s,cut_r the sample's cuts for source and receiver
#' @param d band half-width from [ssi_band()]
#' @param n_seg segments of the positive population
#' @param min_events events each merged segment and each population must hold
#' @return list(ssi, ssi_first, n_pos_last, n_neg, bright_from), NA when a
#'   population is too small. `bright_from` is the source value at which the
#'   brightest segment starts
#' @keywords internal
ssi_pair <- function(xs, ys, cut_s, cut_r, d, n_seg = 4L, min_events = 50L) {
    rneg <- is.finite(ys) & is.finite(xs) & ys <= cut_r
    neg <- rneg & xs <= cut_s - d
    pos <- rneg & xs >= cut_s + d
    if (sum(neg) < min_events || sum(pos) < min_events) {
        return(list(
            ssi = NA_real_,
            ssi_first = NA_real_,
            n_pos_last = sum(pos),
            n_neg = sum(neg)
        ))
    }
    xp <- xs[pos]
    yp <- ys[pos]
    # Segments as in CompensAID's .UpdateMatrixInfo and .GetSegment, because the
    # limit of -1 was validated on them. The width is a quarter of (maximum -
    # (cut
    # + d)), with the maximum over the source and the receiver values of the
    # positives (max() of its two-column matrix). The boundaries start at the
    # smallest positive, each at the largest event not beyond it. Each segment
    # after the first includes the event at the upper boundary of the previous
    # one, so a boundary event counts in both. This can matter for the merging
    # at 50 events: in one sample CD16 -> CD8 has 34 + 17 events in this way and
    # 33 + 16 without it, and the SSI is -2.59 and not 0.96.
    width <- (max(c(xp, yp)) - (cut_s + d)) / n_seg
    x0 <- min(xp)
    edge <- function(k) {
        v <- xp[xp <= x0 + k * width]
        if (length(v)) max(v) else -Inf
    }
    bnd <- vapply(seq_len(n_seg), edge, numeric(1))
    lo_k <- c(x0, bnd[-n_seg])
    hi_k <- bnd
    cnt <- vapply(
        seq_len(n_seg),
        function(k) sum(xp >= lo_k[k] & xp <= hi_k[k]),
        numeric(1)
    )
    # Merge from the top down until a group holds min_events; a remainder joins
    # the last group formed (.MergeSegments). A merged group spans its segments'
    # outer bounds. The first group formed holds the brightest segment and its
    # SSI is the one reported.
    groups <- list()
    buf <- 0
    cur <- integer(0)
    for (i in rev(seq_len(n_seg))) {
        buf <- buf + cnt[i]
        cur <- c(cur, i)
        if (buf >= min_events) {
            groups[[length(groups) + 1L]] <- cur
            buf <- 0
            cur <- integer(0)
        }
    }
    if (length(cur)) {
        if (length(groups)) {
            groups[[length(groups)]] <- c(groups[[length(groups)]], cur)
        } else {
            groups <- list(cur)
        }
    }
    in_group <- function(g) xp >= min(lo_k[g]) & xp <= max(hi_k[g])
    top <- in_group(groups[[1]])
    low <- in_group(groups[[length(groups)]])
    sd_neg <- stats::sd(ys[neg])
    if (!is.finite(sd_neg) || sd_neg <= 0) {
        return(list(
            ssi = NA_real_,
            ssi_first = NA_real_,
            n_pos_last = sum(top),
            n_neg = sum(neg)
        ))
    }
    m0 <- stats::median(ys[neg])
    list(
        ssi = (stats::median(yp[top]) - m0) / (2 * sd_neg),
        ssi_first = (stats::median(yp[low]) - m0) / (2 * sd_neg),
        n_pos_last = sum(top),
        n_neg = sum(neg),
        bright_from = min(lo_k[groups[[1]]])
    )
}

#' Residual spillover slope of one ordered pair, on the linear scale
#'
#' @param xl,yl source and receiver on the linear scale
#' @param thr_s,thr_r the cuts on the linear scale
#' @param max_passes,tolerance mask iteration limits
#' @param max_events cap on receiver-negative events fitted; every
#'   source-positive is kept and the source-negative bulk subsampled
#' @param min_events fewest events a fit needs
#' @return c(slope, se, coverage)
#' @keywords internal
residual_slope_pair <- function(
    xl,
    yl,
    thr_s,
    thr_r,
    max_passes = 3L,
    tolerance = 0.05,
    max_events = 5000L,
    min_events = 200L
) {
    ok <- is.finite(xl) & is.finite(yl)
    xl <- xl[ok]
    yl <- yl[ok]
    select <- function(b) {
        idx <- which(yl - b * xl < thr_r)
        if (length(idx) <= max_events) {
            return(idx)
        }
        bright <- idx[xl[idx] > thr_s]
        bulk <- setdiff(idx, bright)
        nb <- max(max_events - length(bright), min_events)
        if (length(bulk) > nb) {
            bulk <- bulk[unique(round(seq(1, length(bulk), length.out = nb)))]
        }
        c(bright, bulk)
    }
    fit <- function(idx, start = NULL) {
        if (length(idx) < min_events || sum(xl[idx] > thr_s) < 20L) {
            return(c(NA, NA, NA))
        }
        huber_line(xl[idx], yl[idx], start = start)
    }
    idx <- select(0)
    f <- fit(idx)
    for (pass in seq_len(max_passes)) {
        if (!is.finite(f[2])) {
            break
        }
        idx2 <- select(f[2])
        f2 <- fit(idx2, start = f[1:2])
        if (!is.finite(f2[2])) {
            break
        }
        settled <- abs(f2[2] - f[2]) <= tolerance * abs(f2[2])
        f <- f2
        if (settled) break
    }
    b <- if (is.finite(f[2])) f[2] else 0
    rneg <- yl - b * xl < thr_r
    ip <- which(rneg & xl > thr_s)
    fp <- if (length(ip) >= 50L) huber_line(xl[ip], yl[ip]) else c(NA, NA, NA)
    spos <- which(xl > thr_s)
    coverage <- NA_real_
    if (length(spos) >= 25L) {
        top <- spos[xl[spos] >= stats::quantile(xl[spos], 2 / 3, names = FALSE)]
        if (length(top) >= 25L) coverage <- mean(rneg[top])
    }
    c(
        slope = unname(f[2]),
        se = unname(f[3]),
        coverage = coverage,
        slope_pos = unname(fp[2]),
        se_pos = unname(fp[3])
    )
}

#' Residual spillover screen for every ordered marker pair of one sample
#'
#' @param tmat transformed marker matrix for one sample
#' @param thr named threshold vector (analysis scale)
#' @param parent logical mask of the cells to use, normally CD45+
#' @param inv inverse transform, `function(y, marker)`, to the linear scale;
#'   NULL skips the residual slope
#' @param min_events see [ssi_pair()]
#' @param sources columns of `tmat` to read as sources instead of every marker.
#'   They are then not receivers, and do not enter the separation band
#' @return data.frame, one row per ordered (source, receiver) pair, or NULL
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' p <- x$pops$S01
#' # 3% of CD8 is left in the CD38 channel
#' tmat <- p$tmat
#' cd38 <- x$transform$inv(tmat[, "CD38"], "CD38") +
#'     0.03 * x$transform$inv(tmat[, "CD8"], "CD8")
#' tmat[, "CD38"] <- x$transform$fn(cd38, "CD38")
#' r <- residual_spillover_pairs(
#'     tmat,
#'     p$thresholds,
#'     x$gates$S01$masks$cd45_pos,
#'     inv = x$transform$inv
#' )
#' r[r$source == "CD8", ]
#' @export
residual_spillover_pairs <- function(
    tmat,
    thr,
    parent = NULL,
    inv = NULL,
    min_events = 50L,
    sources = NULL
) {
    if (is.null(tmat) || !ncol(tmat)) {
        return(NULL)
    }
    mk <- intersect(colnames(tmat), names(thr))
    # Scatter is gated on by some configs but carries no fluorochrome to spill.
    mk <- mk[
        is.finite(thr[mk]) & !grepl("^FSC|^SSC|^Time", mk, ignore.case = TRUE)
    ]
    if (length(mk) < 2L) {
        return(NULL)
    }
    if (is.null(parent)) {
        parent <- rep(TRUE, nrow(tmat))
    }
    tm <- tmat[parent, mk, drop = FALSE]
    if (nrow(tm) < min_events * 2L) {
        return(NULL)
    }
    receivers <- setdiff(mk, sources)
    sources <- if (is.null(sources)) mk else intersect(sources, mk)
    d <- ssi_band(tm[, receivers, drop = FALSE])
    # Per marker: one marker without an inverse (a logicle channel with no
    # fitted parameters) must cost that marker's pairs only, not every pair's
    # slope.
    lin <- NULL
    if (!is.null(inv)) {
        lin <- tm
        for (m in mk) {
            v <- tryCatch(inv(tm[, m], m), error = function(e) NULL)
            lin[, m] <- if (is.null(v) || length(v) != nrow(tm)) NA_real_ else v
        }
    }
    thr_lin <- vapply(
        mk,
        function(m) {
            if (is.null(inv)) {
                NA_real_
            } else {
                tryCatch(as.numeric(inv(thr[[m]], m))[1], error = function(e) {
                    NA_real_
                })
            }
        },
        numeric(1)
    )
    rows <- list()
    for (src in sources) {
        for (rec in setdiff(receivers, src)) {
            s <- ssi_pair(
                tm[, src],
                tm[, rec],
                thr[[src]],
                thr[[rec]],
                d,
                min_events = min_events
            )
            rs <- c(
                slope = NA_real_,
                se = NA_real_,
                coverage = NA_real_,
                slope_pos = NA_real_,
                se_pos = NA_real_
            )
            if (!is.null(lin)) {
                ts <- thr_lin[[src]]
                tr <- thr_lin[[rec]]
                if (
                    is.finite(ts) &&
                        is.finite(tr) &&
                        !all(is.na(lin[, src])) &&
                        !all(is.na(lin[, rec]))
                ) {
                    rs <- residual_slope_pair(lin[, src], lin[, rec], ts, tr)
                }
            }
            rows[[length(rows) + 1L]] <- data.frame(
                source = src,
                receiver = rec,
                band = round(d, 4),
                ssi_last_segment = round(s$ssi, 3),
                ssi_first_segment = round(s$ssi_first, 3),
                n_pos_last_segment = s$n_pos_last,
                n_source_neg = s$n_neg,
                residual_slope = signif(rs[["slope"]], 4),
                residual_slope_se = signif(rs[["se"]], 3),
                coverage = round(rs[["coverage"]], 3),
                slope_within_positives = signif(rs[["slope_pos"]], 4),
                slope_within_positives_se = signif(rs[["se_pos"]], 3),
                stringsAsFactors = FALSE
            )
        }
    }
    do.call(rbind, rows)
}

#' Verdict for one pair from its SSI, trend and coverage
#'
#' A receiver below the negatives that does not move with the source is a
#' cell-type background difference (on whole blood, B cells and T cells do not
#' share one background in every channel), not a compensation error. A
#' compensation error is proportional to source intensity, so it shows as a
#' slope among the source-positives themselves.
#'
#' @param ssi Secondary Stain Index of the brightest segment (median over
#'   samples)
#' @param coverage residual-slope coverage (median over samples), or NA
#' @param trend_z slope of receiver on source among the receiver-negative
#'   source-positives, divided by its standard error (median over samples), or
#'   NA; |z| > 1.96 is a trend
#' @param flag the SSI magnitude that flags a pair; CompensAID's 1
#' @param min_coverage coverage below which a positive residual is not
#'   identifiable; AutoSpectral's 0.10
#' @return character verdict
#' @keywords internal
residual_spillover_verdict <- function(
    ssi,
    coverage,
    trend_z = NA_real_,
    flag = 1,
    min_coverage = 0.10
) {
    z <- stats::qnorm(0.975)
    trend_neg <- is.finite(trend_z) & trend_z < -z
    trend_pos <- is.finite(trend_z) & trend_z > z
    ifelse(
        !is.finite(ssi),
        "not measurable",
        ifelse(
            ssi < -flag & trend_neg,
            "too much subtracted",
            ifelse(
                ssi < -flag,
                "lower background without a trend: cell type, not an error",
                ifelse(
                    ssi > flag & is.finite(coverage) & coverage < min_coverage,
                    "not identifiable: co-expression",
                    ifelse(
                        ssi > flag & trend_pos,
                        "too little subtracted, or co-expression",
                        ifelse(
                            ssi > flag,
                            "higher background without a trend: cell type, not an error",
                            "no residual"
                        )
                    )
                )
            )
        )
    )
}

#' Residual spillover across a cohort
#'
#' Runs [residual_spillover_pairs()] on every sample, or on up to `max_samples`
#' evenly spaced ones, and aggregates per panel and pair: median SSI of the
#' brightest and the dimmest segment, how many samples cross -1 and +1, median
#' residual slope, slope among the source-positives and its z, coverage, and the
#' verdict from [residual_spillover_verdict()].
#'
#' @param pops per-sample scoring results, carrying `tmat` and `thresholds`
#' @param gates per-sample gate objects
#' @param transforms named list of transforms per panel, each with `$inv`
#' @param panel_of named vector, sample to panel
#' @param exclude sample ids kept out (controls, QC failures)
#' @param max_samples cap on samples screened. [sample_unmixing_verdict()] can
#'   only name a sample that was screened
#' @param cores samples screened at once, by forking
#' @return list(pairs, per_sample), or NULL
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' r <- run_residual_spillover_report(
#'     x$pops,
#'     x$gates,
#'     list(panel_1 = x$transform),
#'     x$panel_of
#' )
#' head(r$pairs)
#' @export
run_residual_spillover_report <- function(
    pops,
    gates,
    transforms = NULL,
    panel_of = NULL,
    exclude = character(0),
    max_samples = Inf,
    cores = 1L
) {
    if (is.null(pops) || !length(pops)) {
        return(NULL)
    }
    sids <- setdiff(names(pops), exclude)
    if (!length(sids)) {
        return(NULL)
    }
    if (length(sids) > max_samples) {
        sids <- sids[unique(round(seq(
            1,
            length(sids),
            length.out = max_samples
        )))]
    }
    one_sample <- function(s) {
        P <- pops[[s]]
        g <- gates[[s]]
        if (is.null(P$tmat) || is.null(P$thresholds) || is.null(g)) {
            return(NULL)
        }
        pn <- if (!is.null(panel_of)) {
            panel_of[[s]] %||% NA_character_
        } else {
            NA_character_
        }
        tr <- if (!is.na(pn)) transforms[[pn]] else NULL
        r <- tryCatch(
            residual_spillover_pairs(
                P$tmat,
                P$thresholds,
                g$masks$cd45_pos,
                inv = tr$inv
            ),
            error = function(e) NULL
        )
        if (is.null(r)) {
            return(NULL)
        }
        r$sample_id <- s
        r$panel <- pn
        r
    }
    cores <- if (identical(.Platform$OS.type, "windows")) {
        1L
    } else {
        max(1L, as.integer(cores))
    }
    rows <- if (cores > 1L && length(sids) > 1L) {
        parallel::mclapply(
            sids,
            one_sample,
            mc.cores = memory_safe_cores(
                min(cores, length(sids)),
                "residual spillover"
            )
        )
    } else {
        lapply(sids, one_sample)
    }
    # A worker killed for memory returns NULL or an error, not a table.
    lost <- sids[!vapply(rows, is.data.frame, logical(1))]
    if (length(lost)) {
        log_msg(
            "  NOTE residual spillover not measured in ",
            length(lost),
            " sample(s): ",
            paste(utils::head(lost, 6L), collapse = ", ")
        )
    }
    rows <- rows[vapply(rows, is.data.frame, logical(1))]
    if (!length(rows)) {
        return(NULL)
    }
    per <- do.call(rbind, rows)
    key <- paste(per$panel, per$source, per$receiver, sep = "\r")
    med <- function(v) {
        v <- v[is.finite(v)]
        if (length(v)) stats::median(v) else NA_real_
    }
    agg <- do.call(
        rbind,
        lapply(split(per, key), function(d) {
            data.frame(
                panel = d$panel[1],
                source = d$source[1],
                receiver = d$receiver[1],
                n_samples = sum(is.finite(d$ssi_last_segment)),
                median_ssi = round(med(d$ssi_last_segment), 3),
                n_samples_ssi_below_minus1 = sum(
                    d$ssi_last_segment < -1,
                    na.rm = TRUE
                ),
                n_samples_ssi_above_1 = sum(
                    d$ssi_last_segment > 1,
                    na.rm = TRUE
                ),
                median_ssi_first_segment = round(med(d$ssi_first_segment), 3),
                median_residual_slope = signif(med(d$residual_slope), 4),
                median_slope_within_positives = signif(
                    med(d$slope_within_positives),
                    4
                ),
                median_trend_z = round(
                    med(d$slope_within_positives / d$slope_within_positives_se),
                    2
                ),
                median_coverage = round(med(d$coverage), 3),
                stringsAsFactors = FALSE
            )
        })
    )
    rownames(agg) <- NULL
    agg$verdict <- residual_spillover_verdict(
        agg$median_ssi,
        agg$median_coverage,
        agg$median_trend_z
    )
    rank <- ifelse(
        agg$verdict == "not measurable",
        3L,
        ifelse(
            agg$verdict == "no residual",
            2L,
            ifelse(grepl("without a trend", agg$verdict, fixed = TRUE), 1L, 0L)
        )
    )
    ord <- order(
        rank,
        -abs(replace(agg$median_ssi, !is.finite(agg$median_ssi), 0))
    )
    list(pairs = agg[ord, , drop = FALSE], per_sample = per)
}
