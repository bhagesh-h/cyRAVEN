# Adaptive threshold selection
#
# `density_valley()` returns NA for a marker with one mode, and
# `resolve_threshold()` then uses a rule that does not depend on a minimum. On
# some spectral panels this happens for most cuts, often because the histogram
# (220 bins, moving average of 9) is too little smoothed and shows many small
# peaks.
#
# This file adds methods in the terms of openCyto (Finak et al. 2014, PLoS
# Comput Biol 10:e1003806):
# * the density minimum over a series of bandwidths;
# * a tail gate for a marker with one mode and a positive tail, placed by the
#   mode and robust SDs, see tail_threshold();
# * Otsu's threshold for two classes of similar size.
#
# Every method proposes a cut, and every cut is scored by the depth of the
# density gap in which it lies: near 1 in a clear minimum, near 0 in the middle
# of one population. No marker needs a setting of its own.
#
# A population that was not stained cannot be found by any of these rules.

#' How deep a density gap does a candidate cut sit in
#'
#' @param x transformed values for one marker within the parent gate.
#' @param cut candidate threshold.
#' @param adjust kernel bandwidth multiplier. Default `2`.
#' @return a number in `(0, 1)`: 1 is a cut at the floor of a clean trough, 0 a
#'   cut through the middle of a single mode. `-Inf` for a degenerate split.
#' @keywords internal
gate_gap_quality <- function(x, cut, adjust = 2) {
    if (!is.finite(cut)) {
        return(-Inf)
    }
    x <- x[is.finite(x)]
    if (length(x) < 200L) {
        return(-Inf)
    }
    d <- stats::density(x, n = 1024, adjust = adjust)
    i <- which.min(abs(d$x - cut))
    if (i < 10L || i > (length(d$x) - 10L)) {
        return(-Inf)
    }
    fl <- min(max(d$y[seq_len(i)]), max(d$y[i:length(d$y)]))
    if (!is.finite(fl) || fl <= 0) {
        return(-Inf)
    }
    p <- mean(x > cut)
    # A gate keeping essentially everything is not separating anything, whatever
    # the density happens to do at that point. Without this bound a ripple in
    # the left tail scores well and the cut lands below the whole distribution.
    if (p < 0.0005 || p > 0.98) {
        return(-Inf)
    }
    1 - d$y[i] / fl
}

#' Cut a robust spread above (or below) the dominant mode
#'
#' The conventional positivity rule, the centre of the negative population plus
#' k standard deviations, with robust estimates. The centre is the dominant
#' mode. Its spread is estimated twice and the smaller value is used, since
#' contamination only widens a spread:
#'
#' * the MAD of the half on the far side from the cut, mirrored about the mode,
#'   which a positive tail cannot widen;
#' * the half-width at half maximum of the mode on the cut side, converted to a
#'   standard deviation (HWHM / sqrt(2 ln 2)) after removing the variance of the
#'   kernel, which a second negative population on the far side cannot widen.
#'
#' The second estimate is needed where the negative cells are two populations
#' with different background, such as monocytes and lymphocytes in PBMC. On one
#' PBMC cohort the MAD alone put the CD19 cut above every cell in 3 of 30
#' samples. For a single normal negative population the two estimates agree.
#'
#' This is not the rule of openCyto's `gate_tail`, which cuts where the slope of
#' the density falls below a tolerance. On a normal negative mode the two cuts
#' are close. The slope rule depends on the units of the data (with the default
#' `tol`) and on the bandwidth, and was not adopted: on the PBMC cohort it
#' called 55% of one sample's cells Vd2+.
#'
#' @param x transformed values.
#' @param k how many robust standard deviations from the mode. Default `3.5`.
#' @param side `"upper"` for a minority-positive marker, `"lower"` for a marker
#'   whose dominant mode is itself the positive population.
#' @param adjust kernel bandwidth multiplier. Default `2`.
#' @return the cut.
#' @keywords internal
tail_threshold <- function(x, k = 3.5, side = c("upper", "lower"), adjust = 2) {
    side <- match.arg(side)
    x <- x[is.finite(x)]
    if (length(x) < 200L) {
        return(NA_real_)
    }
    d <- stats::density(x, n = 1024, adjust = adjust)
    i <- which.max(d$y)
    m <- d$x[i]
    # Ion counts: a negative population piled up at zero has no lower half to
    # measure. Its upper half is taken as half a normal curve, whose median is
    # 0.6745 SD, and the cut is never inside the background.
    cs <- count_scale()
    if (!is.null(cs) && side == "upper" && m < cs$background) {
        return(max(
            cs$background,
            k * stats::median(pmax(x, 0)) / stats::qnorm(0.75)
        ))
    }
    half <- if (side == "upper") x[x <= m] else x[x >= m]
    s <- stats::mad(c(half, 2 * m - half), constant = 1.4826)
    sf <- flank_sd(d, i, side)
    if (is.finite(sf) && sf > 0 && (!is.finite(s) || s <= 0 || sf < s)) {
        s <- sf
    }
    if (!is.finite(s) || s <= 0) {
        s <- stats::sd(x)
    }
    if (!is.finite(s) || s <= 0) {
        return(NA_real_)
    }
    if (side == "upper") m + k * s else m - k * s
}

#' Standard deviation of a density mode from its half-maximum width on one side
#'
#' The distance from the mode to where the density falls to half its height,
#' interpolated between grid points, is the half-width at half maximum; for a
#' normal population it is sqrt(2 ln 2) standard deviations. A kernel density
#' estimate of a normal population with SD `s` is normal with variance
#' `s^2 + bw^2`, so the kernel's variance is subtracted.
#'
#' @param d a [stats::density()] result.
#' @param i index of the mode in `d$y`.
#' @param side `"upper"` measures the flank above the mode, `"lower"` below.
#' @return the SD, or NA where the density never falls to half on that side.
#' @keywords internal
flank_sd <- function(d, i, side = c("upper", "lower")) {
    side <- match.arg(side)
    idx <- if (side == "upper") i:length(d$y) else i:1L
    j <- idx[which(d$y[idx] < d$y[i] / 2)[1]]
    if (is.na(j)) {
        return(NA_real_)
    }
    j0 <- if (side == "upper") j - 1L else j + 1L
    xh <- d$x[j0] +
        (d$y[i] / 2 - d$y[j0]) * (d$x[j] - d$x[j0]) / (d$y[j] - d$y[j0])
    sk <- abs(xh - d$x[i]) / sqrt(2 * log(2))
    sqrt(max(sk^2 - d$bw^2, 0))
}

#' The tail gate of a marker with no density minimum, where it can be placed
#'
#' The cut lies above the dominant mode, as in openCyto by default, and never
#' below zero. It is used only when less than 60% of the parent lies above it,
#' because a larger share means that the dominant mode was not a negative one. A
#' cut with no cell above it is a valid result: a viability dye in a sample
#' without dead cells, for example.
#'
#' The side is not guessed. A single mode does not show whether it is the
#' negative or the positive population, and its distance from zero does not
#' either, because autofluorescence and spillover spreading move a negative mode
#' above zero. A version that cut below modes far from zero did so 17 times in
#' two runs on one whole-blood cohort, and was wrong every time it could be
#' checked against manual gating. A marker carried by most of its parent
#' therefore gets a cut above its mode that is flagged `needs_review`, unless
#' the configuration declares the other side with
#' `thresholds: <marker>: {tail: lower}`, like openCyto's `side` argument. A
#' control, a fixed cut, or a `parent:` in which the marker separates are the
#' alternatives.
#'
#' @param x transformed values within the parent gate.
#' @param floor the transformed value of zero signal, `-Inf` for scatter.
#' @param side `"upper"` (default), or `"lower"` where the analyst has declared
#'   the dominant mode positive; the cut is then the mode minus 3.5 SD and must
#'   leave over 40% of the parent above it.
#' @return the cut, or NA where no tail gate can be placed.
#' @keywords internal
tail_gate_cut <- function(x, floor = -Inf, side = c("upper", "lower")) {
    side <- match.arg(side)
    x <- x[is.finite(x)]
    tg <- tryCatch(tail_threshold(x, side = side), error = function(e) NA_real_)
    if (!is.finite(tg)) {
        return(NA_real_)
    }
    # A negative population ending below zero signal puts the cut at zero
    # signal, not below it: no stained cell sits below zero.
    tg <- max(tg, floor)
    p <- mean(x > tg)
    # Above a negative mode under 60% may be positive; below a declared positive
    # mode over 40% must be, or the mode was not the positive one.
    if (if (side == "upper") p < 0.60 else p > 0.40) tg else NA_real_
}

#' How far the main peak lies above zero signal
#'
#' An upper tail gate takes the main peak as the negative population and cuts
#' 3.5 robust SDs above it. A negative population of compensated or unmixed
#' data includes zero signal. Where zero lies more than the same 3.5 SDs below
#' the peak, the main peak is probably stained cells, and the cut above it
#' reports a marker most cells carry as nearly absent.
#'
#' Checked on open data: the markers left out of eleven FMO tubes (mouse
#' spleen, spectral) had peaks 0.8 SDs below to 0.1 above zero. In a technical
#' control measured in 18 batches, naive cells were 52 to 57% of CD4 T cells
#' where CCR7 had a minimum; in most of the runs where it had none and they
#' came out at 0 to 5%, the CCR7 peak was 3.5 to 19 SDs above zero. Dim
#' staining is missed: other runs of that control had peaks at 0.7 to 1.9, and
#' CD86, 64% positive against its FMO, was at 1.5. Autofluorescence can also
#' lift a negative peak: CD107a in an open conventional ICS set was at 3.9. The
#' result is therefore a warning; it never moves a cut.
#' @param x transformed values within the parent gate.
#' @param zero the transformed value of zero signal; no result unless finite.
#' @return `c(peak, sd)`: the position of the main peak, and its distance from
#'   zero in robust SDs of its lower half; NA where not measurable.
#' @keywords internal
main_peak_above_zero <- function(x, zero = 0) {
    none <- c(peak = NA_real_, sd = NA_real_)
    x <- x[is.finite(x)]
    if (length(x) < 200L || !is.finite(zero)) {
        return(none)
    }
    d <- stats::density(x, n = 1024, adjust = 2)
    i <- which.max(d$y)
    m <- d$x[i]
    half <- x[x <= m]
    s <- stats::mad(c(half, 2 * m - half), constant = 1.4826)
    sf <- flank_sd(d, i, "upper")
    if (is.finite(sf) && sf > 0 && (!is.finite(s) || s <= 0 || sf < s)) {
        s <- sf
    }
    if (!is.finite(s) || s <= 0) {
        return(none)
    }
    c(peak = m, sd = (m - zero) / s)
}

#' Otsu's between-class variance threshold
#'
#' Has no parameters and works where the two classes are of similar size. It
#' splits a single population when the positive fraction is small, so it is one
#' candidate among several.
#'
#' @param x transformed values.
#' @param nbins histogram resolution. Default `512L`.
#' @return the cut.
#' @keywords internal
otsu_threshold <- function(x, nbins = 512L) {
    x <- x[is.finite(x)]
    if (length(x) < 200L) {
        return(NA_real_)
    }
    rg <- stats::quantile(x, c(0.001, 0.999), na.rm = TRUE)
    if (!all(is.finite(rg)) || diff(rg) <= 0) {
        return(NA_real_)
    }
    xx <- x[x >= rg[1] & x <= rg[2]]
    h <- graphics::hist(
        xx,
        breaks = seq(rg[1], rg[2], length.out = nbins + 1L),
        plot = FALSE
    )
    p <- h$counts / sum(h$counts)
    w0 <- cumsum(p)
    w1 <- 1 - w0
    mu <- cumsum(p * h$mids)
    muT <- sum(p * h$mids)
    h$mids[which.max((muT * w0 - mu)^2 / pmax(w0 * w1, 1e-12))]
}

#' Choose a threshold by trying every method and scoring the cuts alike
#'
#' @param x transformed values for one marker within the parent gate.
#' @param ladder smoothing windows for the mindensity sweep, widest last.
#' @param bins histogram resolution for the mindensity sweep. Default `400L`.
#' @param min_quality a candidate must sit in a trough at least this deep to be
#'   preferred over the tail rule. Default `0.05`.
#' @param fallback_q quantile used only when nothing else is usable.
#' @param floor no candidate at or below this value is considered; see
#'   [density_valley()]. Default `-Inf`.
#' @param prefer `"deepest"` (default) scores every candidate by the trough it
#'   sits in. `"lowest"`, for a gate that removes only the negative mode, takes
#'   the lowest density valley that sits in a real trough, and falls back to the
#'   scored choice when no valley does; see [density_valley()].
#' @param tail `"upper"` (default, also meaning nothing was declared) offers a
#'   tail gate on either side of the dominant mode and lets the trough decide;
#'   `"lower"`, the analyst's declaration that the dominant mode is positive
#'   (`thresholds: <marker>: {tail: lower}`), offers only the lower one and
#'   takes it as the last resort too, as the default path does. Without this
#'   the declaration was ignored under `--adaptive-gates`.
#' @return `list(threshold, source, quality)`, where `source` names the method
#'   that won so a reader can see how each cut was placed.
#' @keywords internal
best_threshold <- function(
    x,
    ladder = c(4, 6, 8, 12, 16, 24, 32, 48, 64),
    bins = 400L,
    min_quality = 0.05,
    fallback_q = 0.90,
    floor = -Inf,
    prefer = c("deepest", "lowest"),
    tail = c("upper", "lower")
) {
    prefer <- match.arg(prefer)
    tail <- match.arg(tail)
    x <- x[is.finite(x)]
    if (length(x) < 500L) {
        return(list(
            threshold = NA_real_,
            source = "too_few_events",
            quality = NA_real_
        ))
    }

    cand <- list()
    # A candidate at or below `floor` (zero signal) is not a cut; see
    # density_valley().
    add <- function(nm, cut) {
        if (
            is.numeric(cut) &&
                length(cut) == 1L &&
                is.finite(cut) &&
                cut > floor
        ) {
            cand[[length(cand) + 1L]] <<- list(
                source = nm,
                cut = as.numeric(cut)
            )
        }
    }

    for (s in ladder) {
        if ((2L * s + 1L) >= bins) {
            next
        }
        v <- tryCatch(
            density_valley(
                x,
                bins = bins,
                smooth = s,
                floor = floor,
                prefer = prefer,
                details = TRUE
            ),
            error = function(e) NULL
        )
        if (!is.null(v) && is.finite(v$cut)) add(paste0("valley_s", s), v$cut)
    }
    if (tail == "upper") {
        add(
            "tailgate_upper",
            tryCatch(tail_threshold(x, side = "upper"), error = function(e) {
                NA_real_
            })
        )
    }
    add(
        "tailgate_lower",
        tryCatch(tail_threshold(x, side = "lower"), error = function(e) {
            NA_real_
        })
    )
    add("otsu", tryCatch(otsu_threshold(x), error = function(e) NA_real_))

    if (length(cand)) {
        q <- vapply(cand, function(z) gate_gap_quality(x, z$cut), numeric(1))
        if (prefer == "lowest") {
            ok <- which(
                startsWith(vapply(cand, `[[`, "", "source"), "valley") &
                    is.finite(q) &
                    q > min_quality
            )
            if (length(ok)) {
                b <- cand[[ok[which.min(vapply(cand[ok], `[[`, 0, "cut"))]]]
                return(list(
                    threshold = b$cut,
                    source = b$source,
                    quality = q[[match(list(b), cand)]]
                ))
            }
        }
        if (any(is.finite(q)) && max(q, na.rm = TRUE) > min_quality) {
            b <- cand[[which.max(q)]]
            return(list(
                threshold = b$cut,
                source = b$source,
                quality = max(q, na.rm = TRUE)
            ))
        }
    }

    # No method found a minimum. The cut is then anchored to the mode and spread
    # of this sample. The quantile declares a fixed share positive in every
    # sample, so it is the last resort and is reported as such.
    tu <- tail_gate_cut(x, floor, tail)
    if (is.finite(tu)) {
        return(list(threshold = tu, source = "tailgate", quality = NA_real_))
    }
    # Floored and untied as on the default path: a quantile below zero signal
    # would call events positive that no stain put there.
    list(
        threshold = untie_cut(
            x,
            max(
                as.numeric(stats::quantile(x, fallback_q, na.rm = TRUE)),
                floor
            ),
            1 - fallback_q
        ),
        source = "quantile_fallback",
        quality = NA_real_
    )
}
