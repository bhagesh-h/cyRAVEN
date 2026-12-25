# Uncertainty of the gate placement
#
# A frequency counts the cells on one side of a cut that was estimated from the
# same cells. Behind a deep valley it hardly changes when the cut is moved, on a
# shoulder it changes a lot.
#
# Studies of operators that follow the GUM found a median expanded uncertainty
# of a few percent (3.6% in Grant et al. 2021, PDA J Pharm Sci Technol 75:33;
# 2.1 to 2.2% in Grant et al. 2021, Methods Protoc 4:24,
# https://doi.org/10.3390/mps4020024). In the second study it ranged between
# participants by about 12 and 16 percentage points for its two gating
# strategies, most of it from the first gate. This file estimates the same
# quantity for the rule used here.
#
# Two components are added in quadrature:
# * sampling: the events of the parent gate are resampled with replacement and
#   the cut is derived again. It becomes smaller with more events.
# * method: the cut is derived over a grid of the settings of density_valley():
#   resolution of the histogram, width of the smoothing, and the required depth
#   of the valley.
#
# The reported threshold does not change. A run with or without this step gives
# the same frequencies, MFIs and p-values.
#
# Every entry point saves and restores .Random.seed, because the selection of
# the cells for the UMAP uses the same stream.

#' Gating settings used to estimate the method uncertainty
#'
#' Three factors, each at the package default and one step either side. Bins and
#' smoothing set how much structure the histogram retains; `min_rel_depth` sets
#' how completely two modes must separate before the gap between them is
#' accepted as a threshold, which is the setting that decides whether a minority
#' positive population is found at all.
#'
#' @return a data.frame of setting combinations, one per row
#' @examples
#' valley_setting_grid()
#' @export
valley_setting_grid <- function() {
    expand.grid(
        bins = c(160L, 220L, 300L),
        smooth = c(3, 4, 6),
        min_rel_depth = c(0.22, 0.30, 0.38),
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
    )
}

#' Uncertainty in one per-sample threshold
#'
#' Returns the standard uncertainty of the cut in the units of `x`: the
#' component from finite sampling, the component from the settings of the
#' placement, and their quadrature sum.
#'
#' `source` is the string that [resolve_threshold()] recorded for the threshold:
#'
#' * `config`: the value was declared and not estimated, so its uncertainty is
#'   zero.
#' * `valley`: both components are computed.
#' * `quantile_fallback`: the sampling uncertainty is the bootstrap spread of
#'   the quantile. The method component varies the quantile itself and is
#'   usually large, because the choice of 0.90 is arbitrary.
#' * `control_q995` and `control_q995_valley_rejected`: the cut comes from a
#'   control tube that is not passed here. Both components are NA, with a
#'   reason.
#' * `tailgate`: the sampling uncertainty is the bootstrap spread of the tail
#'   cut. The method component varies the multiple of the robust SD.
#' * `peer_median`: `--auto-fix-gates` took the cut from the other samples (see
#'   `peer_cut_replacements()`). NA, with a reason.
#'
#' @param x parent-gate values for one marker in one sample, on the analysis
#'   scale
#' @param source derivation string from [resolve_threshold()]
#' @param B bootstrap replicates
#' @param seed seed for the local RNG stream
#' @param max_events cap on events per bootstrap replicate. When the parent
#'   holds more events, the replicates are an m-out-of-n bootstrap and their SD
#'   is rescaled to the parent's size: by (m/n)^(1/3) for valley and tail
#'   cuts, by (m/n)^(1/2) for quantile cuts
#' @param fallback_q the quantile [resolve_threshold()] falls back to
#' @param grid setting combinations for the method component
#' @param floor the floor [resolve_threshold()] placed the cut under, so every
#'   resampled cut obeys the same rule. Default `-Inf`.
#' @param tail the side a `tailgate` cut was placed on, as [resolve_threshold()]
#'   recorded it. Default `"upper"`.
#' @param prefer the valley preference the cut was placed with; see
#'   [density_valley()]. Default `"deepest"`.
#' @param min_rel_depth the depth the cut was placed with; the setting sweep
#'   scales its depths by `min_rel_depth / 0.30`. Default `0.30`.
#' @return list(u_sampling, u_method, u_combined, rel_depth, valley_rate,
#'   n_events, basis)
#' @examples
#' set.seed(1)
#' values <- c(rnorm(3000, 0, 0.6), rnorm(1500, 3, 0.6))
#' threshold_uncertainty(values, B = 20)
#' @export
threshold_uncertainty <- function(
    x,
    source = "valley",
    B = 100L,
    seed = 42L,
    max_events = 20000L,
    fallback_q = 0.90,
    grid = valley_setting_grid(),
    floor = -Inf,
    prefer = "deepest",
    tail = "upper",
    min_rel_depth = 0.30
) {
    out <- list(
        u_sampling = NA_real_,
        u_method = NA_real_,
        u_combined = NA_real_,
        rel_depth = NA_real_,
        valley_rate = NA_real_,
        n_events = 0L,
        basis = NA_character_
    )
    x <- x[is.finite(x)]
    out$n_events <- length(x)

    if (identical(source, "config")) {
        out$u_sampling <- 0
        out$u_method <- 0
        out$u_combined <- 0
        out$basis <- "declared"
        return(out)
    }
    # Both control paths are outside this function's reach: the cut came from a
    # separate tube whose events were not passed in, so neither component can be
    # estimated from `x`. NA with a reason, rather than a small number that
    # would read as confidence.
    if (identical(source, "debris_reference")) {
        out$basis <- "debris-event reference, not resampled here"
        return(out)
    }
    if (identical(source, "count_background")) {
        out$basis <- "fixed background limit in ion counts, not resampled"
        return(out)
    }
    if (identical(source, "valley_below_mode")) {
        out$basis <- "CD45 minimum below the dominant mode, not resampled here"
        return(out)
    }
    if (identical(source, "cd45_cut_fallback")) {
        out$basis <- "the CD45+ cut, whose uncertainty is in its own row"
        return(out)
    }
    if (identical(source, "cd45_valley_fallback")) {
        out$basis <- "the CD45+ cut, whose uncertainty is in its own row"
        return(out)
    }
    if (identical(source, "negative_reference")) {
        out$basis <- "99.5th percentile of cells the configuration excludes, not resampled here"
        return(out)
    }
    if (identical(source, "background_q999")) {
        out$basis <- "99.9th percentile of the unstimulated well, not resampled here"
        return(out)
    }
    if (identical(source, "peer_median")) {
        out$basis <- "median of the other samples' density minima, not resampled here"
        return(out)
    }
    if (grepl("^control_q995|^fmo_q995|^fmm_q995", source %||% "")) {
        out$basis <- if (grepl("^fmm", source)) {
            "minus-multiple control not available here"
        } else if (grepl("^fmo", source)) {
            "FMO control not available here"
        } else {
            "control tube not available here"
        }
        return(out)
    }
    if (length(x) < 500L) {
        out$basis <- "fewer than 500 parent events"
        return(out)
    }

    local_draws(seed)

    n_draw <- min(length(x), as.integer(max_events))
    is_fb <- identical(source, "quantile_fallback")
    is_tail <- startsWith(source %||% "", "tailgate")
    # The side the cut was placed on: named by the adaptive candidates, and
    # always above the mode for the default path's tail gate (tail_gate_cut()).
    tail_sd <- if (identical(source, "tailgate_lower")) {
        "lower"
    } else if (identical(source, "tailgate_upper")) {
        "upper"
    } else {
        tail
    }

    # The tail and quantile cuts are clamped to the zero-signal floor as
    # resolve_threshold() and tail_gate_cut() clamp the real one, so a replicate
    # below zero signal counts where the rule would have put it.
    boot <- vapply(
        seq_len(as.integer(B)),
        function(i) {
            xb <- x[sample.int(length(x), n_draw, replace = TRUE)]
            if (is_fb) {
                max(as.numeric(quantile(xb, fallback_q, na.rm = TRUE)), floor)
            } else if (is_tail) {
                max(tail_threshold(xb, side = tail_sd), floor)
            } else if (identical(source, "valley_low_peak")) {
                low_peak_valley(
                    xb,
                    floor = floor,
                    prefer = prefer,
                    min_rel_depth = min_rel_depth
                )
            } else {
                density_valley(
                    xb,
                    floor = floor,
                    prefer = prefer,
                    min_rel_depth = min_rel_depth
                )
            }
        },
        numeric(1)
    )
    ok <- is.finite(boot)
    out$valley_rate <- mean(ok)
    # Fewer than a third of replicates finding a cut is not a small uncertainty,
    # it is an unstable threshold, and an SD over the minority that did find one
    # would understate it by conditioning on success.
    out$u_sampling <- if (sum(ok) >= max(10L, 0.33 * B)) {
        stats::sd(boot[ok])
    } else {
        NA_real_
    }
    # m-out-of-n bootstrap, rescaled to the parent. Replicates of n_draw < n
    # events show how far the cut moves in n_draw events, so their SD is too
    # large for a larger parent. The spread does not always shrink as 1/sqrt(n):
    # a density minimum, and the mode to which a tail cut is anchored, are
    # located at the cube-root rate (Chernoff 1964; Kim and Pollard 1990), a
    # quantile at the square-root rate. On one PBMC file with 10k to 160k events
    # the exponents were 0.37 (valley), 0.33 (tail) and 0.59 (90th percentile).
    # A bootstrap with all n events is not consistent for a minimum: in a
    # simulation with two modes its SD was 27% too small, while the rescaled one
    # was within 8%.
    rescaled <- NA_character_
    if (is.finite(out$u_sampling) && length(x) > n_draw) {
        rate <- if (is_fb) 1 / 2 else 1 / 3
        out$u_sampling <- out$u_sampling * (n_draw / length(x))^rate
        rescaled <- paste0(
            "; m-out-of-n bootstrap (m = ",
            n_draw,
            " of ",
            length(x),
            " events), SD rescaled by (m/n)^",
            if (is_fb) "(1/2)" else "(1/3)"
        )
    }

    xs <- if (length(x) > max_events) {
        x[sample.int(length(x), max_events)]
    } else {
        x
    }
    if (is_fb) {
        qs <- c(0.85, 0.90, 0.95)
        meth <- vapply(
            qs,
            function(q) max(as.numeric(quantile(xs, q, na.rm = TRUE)), floor),
            numeric(1)
        )
        out$basis <- "quantile bootstrap; sweep over the fallback quantile"
    } else if (is_tail) {
        # The tail rule's one setting is how many robust SDs above the mode it
        # cuts; 3.5 is the default, and the sweep says how much rides on it.
        meth <- vapply(
            c(3, 3.5, 4),
            function(k) {
                max(tail_threshold(xs, k = k, side = tail_sd), floor)
            },
            numeric(1)
        )
        out$basis <- "tail-rule bootstrap; sweep over the robust-SD multiple"
    } else {
        .pf <- if (identical(source, "valley_low_peak")) 0.005 else 0.02
        meth <- vapply(
            seq_len(nrow(grid)),
            function(i) {
                density_valley(
                    xs,
                    bins = grid$bins[i],
                    smooth = grid$smooth[i],
                    min_rel_depth = grid$min_rel_depth[i] *
                        min_rel_depth /
                        0.30,
                    floor = floor,
                    prefer = prefer,
                    peak_frac = .pf
                )
            },
            numeric(1)
        )
        d <- density_valley(
            xs,
            floor = floor,
            prefer = prefer,
            details = TRUE,
            min_rel_depth = min_rel_depth,
            peak_frac = .pf
        )
        out$rel_depth <- d$rel_depth
        out$basis <- "valley bootstrap; sweep over bins, smoothing and depth"
    }
    mok <- is.finite(meth)
    out$u_method <- if (sum(mok) >= 3L) stats::sd(meth[mok]) else NA_real_
    if (!is.na(rescaled)) {
        out$basis <- paste0(out$basis, rescaled)
    }

    cmp <- c(out$u_sampling, out$u_method)
    out$u_combined <- if (any(is.finite(cmp))) {
        sqrt(sum(cmp[is.finite(cmp)]^2))
    } else {
        NA_real_
    }
    out
}

# Counting uncertainty and detection limits
#
# The section above describes how far a frequency changes with its cut, not how
# many cells were counted. Counts are Poisson, so the coefficient of variation
# of a frequency is 1/sqrt(n) for n events (Hedley & Keeney 2013): 2% for 2,500
# events and 20% for 25. About 20 events are needed for a detection and about 50
# for a measurement (Sommer et al. 2021, Cytometry B 100:42; the GIMEMA AML1310
# post-hoc analysis, Haematologica 2022, 107:2823).
#
# The Wilson score interval is used. The binomial standard error sqrt(p(1-p)/n)
# is zero for zero events and too small for a few. The half-width of the Wilson
# interval at z = 1 is taken as the standard uncertainty. For a few hundred
# events the two agree.
#
# n is the number of parent events in this analysis, so --max-events-per-file
# raises the limits. A population below the limit of detection may be measurable
# in the whole file.

#' Counting uncertainty and detection limits for a population frequency
#'
#' The uncertainty a frequency carries from the number of events behind it,
#' independent of where the thresholds were placed. Returned in percentage
#' points so it combines directly with the gate placement uncertainty.
#'
#' @param k events in the population; may be a vector
#' @param n events in the parent gate the population is expressed against;
#'   scalar or the same length as `k`
#' @param z coverage factor for the Wilson half-width. The default of 1 gives a
#'   standard uncertainty, matching the convention used for the gate terms
#' @param lod_events events below which a population is not called detected
#' @param loq_events events below which a population is detected but not
#'   quantified
#' @return a data.frame with one row per element of `k`, carrying the counts,
#'   the standard uncertainty, both limits expressed as percentages of the
#'   parent gate, and a verdict
#' @examples
#' counting_uncertainty(k = c(5, 30, 400), n = 20000)
#' @export
counting_uncertainty <- function(
    k,
    n,
    z = 1,
    lod_events = 20L,
    loq_events = 50L
) {
    k <- as.numeric(k)
    n <- rep_len(as.numeric(n), length(k))
    ok <- is.finite(k) & is.finite(n) & n > 0 & k >= 0 & k <= n

    u <- rep(NA_real_, length(k))
    u[ok] <- 100 *
        z *
        sqrt(k[ok] * (n[ok] - k[ok]) / n[ok] + z^2 / 4) /
        (n[ok] + z^2)

    lod <- ifelse(ok, 100 * lod_events / n, NA_real_)
    loq <- ifelse(ok, 100 * loq_events / n, NA_real_)

    data.frame(
        n_cells = k,
        n_parent_events = n,
        u_counting_pct_points = round(u, 4),
        lod_pct = round(lod, 4),
        loq_pct = round(loq, 4),
        detection = ifelse(
            !ok,
            NA_character_,
            ifelse(
                k < lod_events,
                "below LOD",
                ifelse(k < loq_events, "detected, below LOQ", "quantified")
            )
        ),
        row.names = NULL,
        stringsAsFactors = FALSE
    )
}

#' Propagate threshold uncertainty into one sample's population frequencies
#'
#' For every marker in the definition of a population, the frequency is scored
#' again with the threshold moved up and down by its standard uncertainty. Half
#' the difference is the contribution of that marker. The contributions are
#' added in quadrature, as the GUM does for independent terms.
#'
#' The CD45 parent gate is included. Moving its cut changes the denominator of
#' every population, and it is often the largest term.
#'
#' Markers whose uncertainty is NA contribute nothing and are counted in
#' `n_terms_missing`.
#'
#' `u_pct_points` covers the placement of the gates, `u_counting_pct_points` the
#' number of events, and `u_total_pct_points` is their quadrature sum. The two
#' are not fully independent, because moving a cut also changes the count.
#'
#' @param tmat transformed marker matrix for one sample
#' @param thr named threshold vector for that sample
#' @param parent logical parent-gate mask
#' @param spec population specification
#' @param u named vector of standard uncertainties, one per marker
#' @param cd45_x CD45 values for the sample, or NULL when the gate was skipped
#' @param cd45_live logical mask of live cells, the parent of the CD45 gate
#' @param cd45_threshold the CD45 cut
#' @param cd45_u standard uncertainty of the CD45 cut
#' @param cd45_or the granulocyte condition the CD45 gate added in mass data
#'   (`g$cd45_or`, see [cd45_parent_pass()]), or NULL
#' @param lod_events events below which a population is not called detected
#' @param loq_events events below which a population is detected but not
#'   quantified
#' @param scoped cuts derived within parent populations, from
#'   [derive_scoped_cuts()], or NULL.
#' @param scoped_u standard uncertainties of the scoped cuts, a list keyed by
#'   parent population of named numeric vectors (marker -> u), or NULL. Each
#'   finite one adds a term `within <parent>: <marker>` to the populations
#'   whose definition takes that marker's cut from that parent.
#' @param gate_terms the pre-gates' terms: a list of `list(name, u, parent_at)`,
#'   `parent_at(delta)` returning the CD45+ parent with that gate's cut moved
#'   by `delta` and every other gate held where it was. Each adds a term named
#'   `name` to every population. A term whose `u` is NA is counted missing.
#' @param pair_terms the direction terms of `pair:` cuts: a list of
#'   `list(name, key, tmat_lo, tmat_hi, thr_lo, thr_hi, scoped_lo, scoped_hi)`,
#'   the line turned by minus and plus the standard uncertainty of its
#'   direction ([pair_angle_uncertainty()], [pair_rotated()]). Each adds a term
#'   `name` to every population whose definition reads `key`. An entry with
#'   `missing = TRUE` is counted missing, one with `zero = TRUE` is not.
#' @param contour_terms the fit terms of `contour:` conditions: a list of
#'   `list(name, key, u)`, `u` each population's bootstrap standard deviation
#'   from refitting the mixture ([contour_uncertainty()]). Each adds a term
#'   `name` to every population whose definition reads `key`; the contour's
#'   level itself is declared and adds none. An entry with `missing = TRUE` is
#'   counted missing.
#' @return list(per_population = data.frame, budget = data.frame)
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' p <- x$pops$S01
#' u <- setNames(rep(0.6, length(p$thresholds)), names(p$thresholds))
#' r <- population_frequency_uncertainty(
#'     p$tmat,
#'     p$thresholds,
#'     x$gates$S01$masks$cd45_pos,
#'     x$spec,
#'     u
#' )
#' r$per_population
#' @export
population_frequency_uncertainty <- function(
    tmat,
    thr,
    parent,
    spec,
    u,
    cd45_x = NULL,
    cd45_live = NULL,
    cd45_threshold = NA_real_,
    cd45_u = NA_real_,
    cd45_or = NULL,
    lod_events = 20L,
    loq_events = 50L,
    scoped = NULL,
    scoped_u = NULL,
    gate_terms = NULL,
    pair_terms = NULL,
    contour_terms = NULL
) {
    pct_at <- function(thr2, parent2, scoped2 = scoped, tmat2 = tmat) {
        hi <- derive_intermediate_bounds(tmat2, thr2, parent2, spec)
        sp <- score_populations(
            tmat2,
            thr2,
            parent2,
            spec,
            hi_thr = hi,
            quiet = TRUE,
            scoped = scoped2,
            labels = FALSE
        )
        den <- max(1L, sum(parent2))
        vapply(sp$masks, function(m) 100 * sum(m) / den, numeric(1))
    }

    # The base case is scored once and its event counts kept, rather than being
    # recovered from the percentage afterwards. Same call, same arithmetic as
    # pct_at(thr, parent), so `base` is unchanged; the counts come out of it
    # free.
    n_parent <- sum(parent)
    hi0 <- derive_intermediate_bounds(tmat, thr, parent, spec)
    sp0 <- score_populations(
        tmat,
        thr,
        parent,
        spec,
        hi_thr = hi0,
        quiet = TRUE,
        scoped = scoped,
        labels = FALSE
    )
    k0 <- vapply(sp0$masks, sum, integer(1))
    base <- 100 * k0 / max(1L, n_parent)
    if (!length(base)) {
        return(NULL)
    }
    pops <- names(base)

    # Only markers a population actually reads can move it. Perturbing the rest
    # would cost time and add nothing but rounding noise to the budget.
    markers_of <- lapply(spec, function(d) {
        unique(c(setdiff(names(d), "any_of"), any_of_markers(d[["any_of"]])))
    })

    terms <- list()
    for (m in intersect(names(thr), names(u))) {
        um <- u[[m]]
        if (!is.finite(um) || um <= 0) {
            next
        }
        lo <- thr
        lo[[m]] <- thr[[m]] - um
        hi <- thr
        hi[[m]] <- thr[[m]] + um
        d <- abs(pct_at(hi, parent) - pct_at(lo, parent)) / 2
        terms[[m]] <- d[pops]
    }

    if (
        !is.null(cd45_x) &&
            is.finite(cd45_threshold) &&
            is.finite(cd45_u) &&
            cd45_u > 0 &&
            !is.null(cd45_live)
    ) {
        plo <- cd45_live &
            cd45_parent_pass(cd45_x, cd45_threshold - cd45_u, cd45_or)
        phi <- cd45_live &
            cd45_parent_pass(cd45_x, cd45_threshold + cd45_u, cd45_or)
        if (sum(plo) > 0L && sum(phi) > 0L) {
            terms[["parent_CD45"]] <-
                abs(pct_at(thr, phi) - pct_at(thr, plo))[pops] / 2
        }
    }

    # The pre-gates. The scatter, singlet and viability cuts also change the
    # CD45+ parent, so each has a term: its cut is moved up and down by its
    # standard uncertainty with the other gates unchanged, and half the
    # difference of each share is taken. In Grant et al. (2021) the first gates
    # contribute most.
    gate_names <- character(0)
    gate_missing <- character(0)
    for (gt in gate_terms %||% list()) {
        gate_names <- c(gate_names, gt$name)
        if (!is.finite(gt$u %||% NA_real_) || gt$u <= 0) {
            if (!is.finite(gt$u %||% NA_real_)) {
                gate_missing <- c(gate_missing, gt$name)
            }
            next
        }
        plo <- gt$parent_at(-gt$u)
        phi <- gt$parent_at(gt$u)
        if (sum(plo) > 0L && sum(phi) > 0L) {
            terms[[gt$name]] <- abs(pct_at(thr, phi) - pct_at(thr, plo))[pops] /
                2
        }
    }
    # Cuts within a parent. The markers of a `parent:` population are cut on the
    # events of the parent. Each such cut is moved in turn, with the CD45+ cuts
    # unchanged.
    cs <- attr(spec, "cut_scope")
    scoped_names <- list()
    scoped_zero <- character(0)
    for (P in names(scoped_u %||% list())) {
        for (k in names(scoped_u[[P]])) {
            uk <- scoped_u[[P]][[k]]
            nm <- paste0("within ", P, ": ", k)
            users <- names(cs)[vapply(
                cs,
                function(x) isTRUE(k %in% names(x) && x[[k]] %in% P),
                logical(1)
            )]
            for (p in intersect(users, pops)) {
                scoped_names[[p]] <- c(scoped_names[[p]], nm)
            }
            if (is.finite(uk) && uk <= 0) {
                scoped_zero <- c(scoped_zero, nm)
            }
            if (!is.finite(uk) || uk <= 0 || is.null(scoped[[P]])) {
                next
            }
            lo <- scoped
            hi2 <- scoped
            lo[[P]]$thr[[k]] <- scoped[[P]]$thr[[k]] - uk
            hi2[[P]]$thr[[k]] <- scoped[[P]]$thr[[k]] + uk
            terms[[nm]] <- abs(
                pct_at(thr, parent, hi2) - pct_at(thr, parent, lo)
            )[pops] /
                2
        }
    }

    # The direction of a pair cut. Its offset is treated like any other cut
    # above. The direction is a second estimated value: the line is turned by
    # its standard uncertainty in both directions about its anchor.
    pair_names <- list()
    pair_zero <- character(0)
    for (pt in pair_terms %||% list()) {
        users <- names(spec)[vapply(
            spec,
            function(d) pt$key %in% names(d),
            logical(1)
        )]
        for (p in intersect(users, pops)) {
            pair_names[[p]] <- c(pair_names[[p]], pt$name)
        }
        if (isTRUE(pt$zero)) {
            pair_zero <- c(pair_zero, pt$name)
        }
        if (isTRUE(pt$missing) || isTRUE(pt$zero)) {
            next
        }
        terms[[pt$name]] <- abs(
            pct_at(pt$thr_hi, parent, pt$scoped_hi, pt$tmat_hi) -
                pct_at(pt$thr_lo, parent, pt$scoped_lo, pt$tmat_lo)
        )[pops] /
            2
    }

    # The fit of a contour. Its level is declared, and the cluster is estimated.
    # The spread over refitted replicates is the term.
    contour_names <- list()
    contour_keys <- character(0)
    for (ct in contour_terms %||% list()) {
        contour_keys <- c(contour_keys, ct$key)
        users <- names(spec)[vapply(
            spec,
            function(d) ct$key %in% names(d),
            logical(1)
        )]
        for (p in intersect(users, pops)) {
            contour_names[[p]] <- c(contour_names[[p]], ct$name)
        }
        if (isTRUE(ct$missing) || is.null(ct$u)) {
            next
        }
        terms[[ct$name]] <- unname(ct$u[pops])
        names(terms[[ct$name]]) <- pops
    }

    budget <- list()
    u_pop <- setNames(rep(NA_real_, length(pops)), pops)
    n_used <- setNames(integer(length(pops)), pops)
    n_miss <- setNames(integer(length(pops)), pops)
    # The parent term is wanted whenever the CD45 gate was applied. When its
    # uncertainty could not be computed (a debris-reference, control or
    # peer-median CD45 cut, or too few live events) it is missing, and counted.
    cd45_wanted <- !is.null(cd45_x) && is.finite(cd45_threshold)
    for (p in pops) {
        rel <- c(
            markers_of[[p]] %||% character(0),
            "parent_CD45",
            gate_names,
            scoped_names[[p]] %||% character(0),
            pair_names[[p]] %||% character(0),
            contour_names[[p]] %||% character(0)
        )
        v <- vapply(
            intersect(names(terms), rel),
            function(k) terms[[k]][[p]],
            numeric(1)
        )
        v <- v[is.finite(v)]
        u_pop[[p]] <- if (length(v)) sqrt(sum(v^2)) else NA_real_
        n_used[[p]] <- length(v)
        # a gate whose cut has no resampled uncertainty is missing; one whose u
        # is zero (a declared cut) is not
        not_wanted <- c(
            if (!cd45_wanted) "parent_CD45",
            setdiff(gate_names, gate_missing),
            scoped_zero,
            pair_zero,
            contour_keys
        )
        n_miss[[p]] <- length(setdiff(rel, c(names(terms), not_wanted)))
        for (k in names(v)) {
            budget[[length(budget) + 1L]] <- data.frame(
                population = p,
                term = k,
                u_pct_points = round(unname(v[[k]]), 4),
                stringsAsFactors = FALSE
            )
        }
    }

    # Quadrature over the finite components, matching how
    # threshold_uncertainty() forms u_combined. Where neither term could be
    # computed the total is NA and not zero.
    cu <- counting_uncertainty(
        k0,
        n_parent,
        lod_events = lod_events,
        loq_events = loq_events
    )
    u_tot <- vapply(
        seq_along(pops),
        function(i) {
            v <- c(u_pop[[i]], cu$u_counting_pct_points[[i]])
            v <- v[is.finite(v)]
            if (length(v)) sqrt(sum(v^2)) else NA_real_
        },
        numeric(1)
    )

    list(
        per_population = data.frame(
            population = pops,
            pct_of_cd45_pos = unname(base),
            u_pct_points = round(unname(u_pop), 4),
            n_terms = unname(n_used),
            n_terms_missing = unname(n_miss),
            n_cells = unname(k0),
            n_parent_events = as.integer(n_parent),
            u_counting_pct_points = cu$u_counting_pct_points,
            u_total_pct_points = round(u_tot, 4),
            lod_pct = cu$lod_pct,
            loq_pct = cu$loq_pct,
            detection = cu$detection,
            row.names = NULL,
            stringsAsFactors = FALSE
        ),
        budget = if (length(budget)) do.call(rbind, budget) else NULL
    )
}

#' Run the uncertainty analysis for all samples
#'
#' Driver called by [run_cyraven()] after populations are scored. It touches
#' nothing the pipeline has already computed.
#'
#' @param pops the per-sample scoring results
#' @param gates the per-sample gate objects
#' @param verdicts the per-sample staining verdicts
#' @param panel_of named character vector mapping sample to panel
#' @param spec population specification
#' @param B bootstrap replicates
#' @param seed base seed
#' @param max_events cap on events per replicate
#' @param lod_events events below which a population is not called detected
#' @param loq_events events below which a population is detected but not
#'   quantified
#' @param cores samples processed at once (forked workers, Unix only). The
#'   numbers do not depend on it. Default 1L.
#' @return list(thresholds, frequencies, budget), each a data.frame or NULL
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2, n_cells = 1000)
#' u <- run_gate_uncertainty(
#'     x$pops,
#'     x$gates,
#'     x$verdicts,
#'     x$panel_of,
#'     x$spec,
#'     B = 10
#' )
#' names(u)
#' head(u$frequencies)
#' @export
run_gate_uncertainty <- function(
    pops,
    gates,
    verdicts,
    panel_of,
    spec,
    B = 100L,
    seed = 42L,
    max_events = 20000L,
    lod_events = 20L,
    loq_events = 50L,
    cores = 1L
) {
    # Each (sample, marker) draws from its own stream, keyed on the two names,
    # so a threshold's uncertainty does not depend on how many markers happened
    # to be processed before it. Reordering a panel must not change a published
    # number.
    seed_for <- function(key) {
        h <- 0L
        for (b in as.integer(charToRaw(key))) {
            h <- (h * 31L + b) %% 100000L
        }
        as.integer(seed) + h
    }
    had <- exists(".Random.seed", .GlobalEnv)
    old <- if (had) get(".Random.seed", .GlobalEnv) else NULL
    on.exit(
        {
            if (had) {
                assign(".Random.seed", old, .GlobalEnv)
            } else if (exists(".Random.seed", .GlobalEnv)) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        },
        add = TRUE
    )

    grid <- valley_setting_grid()
    .pairs <- attr(spec, "pairs") %||% list()
    .pscope <- lapply(
        stats::setNames(names(.pairs), names(.pairs)),
        pair_scope,
        spec = spec
    )
    .contours <- attr(spec, "contours") %||% list()
    .cscope <- lapply(
        stats::setNames(names(.contours), names(.contours)),
        contour_scope,
        spec = spec
    )

    # One sample at a time, on the allowed number of cores. Every random draw
    # uses a stream seeded by its sample and marker (seed_for()), so the result
    # does not depend on the order or number of workers.
    one_sample <- function(s) {
        trows <- list()
        frows <- list()
        brows <- list()
        done <- function() list(t = trows, f = frows, b = brows)
        P <- pops[[s]]
        g <- gates[[s]]
        if (is.null(P$tmat) || is.null(g)) {
            return(done())
        }
        parent <- g$masks$cd45_pos
        thr <- P$thresholds
        u <- setNames(rep(NA_real_, length(thr)), names(thr))

        .corner <- character(0)
        for (m in names(thr)) {
            src <- P$details[[m]]$source %||% "valley"
            # a contour's cut is its declared level: the fit's term is added
            # below
            if (is_contour_key(m)) {
                u[[m]] <- 0
                next
            }
            # a corner cut is fixed by the two markers' cuts: propagated below,
            # once their uncertainties are known
            if (identical(src, "pair_corner") && !is.null(P$pairs[[m]])) {
                .corner <- c(.corner, m)
                next
            }
            # a pair projection is not an ion count (see resolve_threshold())
            tu <- withr::with_options(
                if (is_derived_key(m)) {
                    list(cyraven.count_scale = NULL)
                } else {
                    list()
                },
                threshold_uncertainty(
                    P$tmat[parent, m],
                    source = src,
                    B = B,
                    seed = seed_for(paste0(s, "\r", m)),
                    max_events = max_events,
                    grid = grid,
                    floor = P$details[[m]]$floor %||% -Inf,
                    tail = P$details[[m]]$tail %||% "upper",
                    prefer = P$details[[m]]$prefer %||% "deepest",
                    min_rel_depth = P$details[[m]]$min_rel_depth %||% 0.30
                )
            )
            u[[m]] <- tu$u_combined
            trows[[length(trows) + 1L]] <- data.frame(
                sample_id = s,
                panel = panel_of[[s]] %||% NA_character_,
                marker = m,
                threshold = unname(thr[[m]]),
                source = src,
                u_sampling = round(tu$u_sampling, 5),
                u_method = round(tu$u_method, 5),
                u_combined = round(tu$u_combined, 5),
                valley_rel_depth = round(tu$rel_depth, 4),
                bootstrap_valley_rate = round(tu$valley_rate, 3),
                n_parent_events = tu$n_events,
                basis = tu$basis,
                stringsAsFactors = FALSE
            )
        }

        .uv <- function(z) if (z %in% names(u)) u[[z]] else NA_real_
        for (m in .corner) {
            ab <- .pairs[[m]]$markers
            u[[m]] <- pair_corner_u(P$pairs[[m]], .uv(ab[1]), .uv(ab[2]))
            trows[[length(trows) + 1L]] <- data.frame(
                sample_id = s,
                panel = panel_of[[s]] %||% NA_character_,
                marker = m,
                threshold = unname(thr[[m]]),
                source = "pair_corner",
                u_sampling = NA_real_,
                u_method = NA_real_,
                u_combined = round(u[[m]], 5),
                valley_rel_depth = NA_real_,
                bootstrap_valley_rate = NA_real_,
                n_parent_events = sum(parent),
                basis = "propagated from the two markers' cuts (JCGM 100:2008 eq. 10)",
                stringsAsFactors = FALSE
            )
        }

        cd45_u <- NA_real_
        if (!is.null(g$cd45_x) && is.finite(g$cd45_threshold %||% NA_real_)) {
            cu <- threshold_uncertainty(
                g$cd45_x[g$masks$live_cells],
                source = g$cd45_source %||% "valley",
                B = B,
                seed = seed_for(paste0(s, "\rCD45")),
                max_events = max_events,
                grid = grid,
                floor = g$cd45_floor %||% -Inf,
                prefer = "lowest"
            )
            cd45_u <- cu$u_combined
            trows[[length(trows) + 1L]] <- data.frame(
                sample_id = s,
                panel = panel_of[[s]] %||% NA_character_,
                marker = "CD45 (parent gate)",
                threshold = g$cd45_threshold,
                source = g$cd45_source %||% NA_character_,
                u_sampling = round(cu$u_sampling, 5),
                u_method = round(cu$u_method, 5),
                u_combined = round(cu$u_combined, 5),
                valley_rel_depth = round(cu$rel_depth, 4),
                bootstrap_valley_rate = round(cu$valley_rate, 3),
                n_parent_events = cu$n_events,
                basis = cu$basis,
                stringsAsFactors = FALSE
            )
        }

        pg <- pregate_terms(
            g,
            B = B,
            seed_for = function(k) seed_for(paste0(s, "\r", k)),
            max_events = max_events,
            grid = grid
        )
        for (r in pg$rows) {
            r$sample_id <- s
            r$panel <- panel_of[[s]] %||% NA_character_
            trows[[length(trows) + 1L]] <- r[, c(
                "sample_id",
                "panel",
                setdiff(names(r), c("sample_id", "panel"))
            )]
        }
        scoped_u <- NULL
        if (length(P$scoped)) {
            sp_m <- score_populations(
                P$tmat,
                thr,
                parent,
                spec,
                hi_thr = P$hi_thresholds,
                quiet = TRUE,
                scoped = P$scoped,
                labels = FALSE
            )$masks
            scoped_u <- lapply(
                setNames(names(P$scoped), names(P$scoped)),
                function(PP) {
                    mP <- sp_m[[PP]]
                    ks <- names(P$scoped[[PP]]$thr)
                    vapply(
                        ks,
                        function(k) {
                            d <- P$scoped[[PP]]$details[[k]]
                            if (is_contour_key(k)) {
                                return(0)
                            } # declared level; fit term below
                            if (
                                identical(d$source, "pair_corner") &&
                                    !is.null(P$pairs[[k]])
                            ) {
                                ab <- .pairs[[k]]$markers
                                return(pair_corner_u(
                                    P$pairs[[k]],
                                    .uv(ab[1]),
                                    .uv(ab[2])
                                ))
                            }
                            if (
                                is.null(mP) ||
                                    sum(mP) < 500L ||
                                    !is.finite(P$scoped[[PP]]$thr[[k]])
                            ) {
                                return(NA_real_)
                            }
                            withr::with_options(
                                if (is_derived_key(k)) {
                                    list(cyraven.count_scale = NULL)
                                } else {
                                    list()
                                },
                                threshold_uncertainty(
                                    P$tmat[mP, k],
                                    source = d$source %||% "valley",
                                    B = B,
                                    seed = seed_for(paste0(
                                        s,
                                        "\r",
                                        PP,
                                        "\r",
                                        k
                                    )),
                                    max_events = max_events,
                                    grid = grid,
                                    floor = d$floor %||% -Inf,
                                    tail = d$tail %||% "upper",
                                    prefer = d$prefer %||% "deepest"
                                )
                            )$u_combined
                        },
                        numeric(1)
                    )
                }
            )
        }
        # The direction of each pair cut, bootstrapped by re-choosing it
        # (pair_angle_uncertainty()), then turned by plus and minus that spread.
        pair_terms <- list()
        for (k in intersect(names(P$pairs %||% list()), names(.pairs))) {
            pp <- P$pairs[[k]]
            w <- .pscope[[k]]
            ab <- .pairs[[k]]$markers
            if (!all(ab %in% colnames(P$tmat))) {
                next
            }
            t <- if (is.na(w)) {
                thr[[k]] %||% NA_real_
            } else {
                P$scoped[[w]]$thr[[k]] %||% NA_real_
            }
            d <- if (is.na(w)) P$details[[k]] else P$scoped[[w]]$details[[k]]
            if (!is.finite(t)) {
                next
            }
            mk <- if (is.na(w)) {
                parent
            } else {
                score_populations(
                    P$tmat,
                    thr,
                    parent,
                    spec,
                    hi_thr = P$hi_thresholds,
                    quiet = TRUE,
                    scoped = P$scoped,
                    labels = FALSE
                )$masks[[w]]
            }
            if (is.null(mk)) {
                next
            }
            au <- pair_angle_uncertainty(
                P$tmat[, ab[1]],
                P$tmat[, ab[2]],
                mk,
                .pairs[[k]]$sign,
                B = B,
                seed = seed_for(paste0(s, "\r", k, "\rdirection")),
                max_events = max_events
            )
            nm <- paste0("direction of ", k)
            trows[[length(trows) + 1L]] <- data.frame(
                sample_id = s,
                panel = panel_of[[s]] %||% NA_character_,
                marker = nm,
                threshold = pp$angle_deg,
                source = d$source %||% NA_character_,
                u_sampling = round(au$u_angle, 5),
                u_method = NA_real_,
                u_combined = round(au$u_angle, 5),
                valley_rel_depth = round(pp$rel_depth, 4),
                bootstrap_valley_rate = round(au$valley_rate, 3),
                n_parent_events = au$n_events,
                basis = au$basis,
                stringsAsFactors = FALSE
            )
            if (!is.finite(au$u_angle)) {
                pair_terms[[nm]] <- list(name = nm, key = k, missing = TRUE)
                next
            }
            if (au$u_angle <= 0) {
                pair_terms[[nm]] <- list(name = nm, key = k, zero = TRUE)
                next
            }
            .tv <- function(z) if (z %in% names(thr)) thr[[z]] else NA_real_
            an <- pair_anchor(pp, t, d$source %||% "", .tv(ab[1]), .tv(ab[2]))
            lo <- pair_rotated(
                pp,
                P$tmat[, ab[1]],
                P$tmat[, ab[2]],
                an,
                -au$u_angle
            )
            hi <- pair_rotated(
                pp,
                P$tmat[, ab[1]],
                P$tmat[, ab[2]],
                an,
                au$u_angle
            )
            tm_lo <- P$tmat
            tm_lo[, k] <- lo$values
            tm_hi <- P$tmat
            tm_hi[, k] <- hi$values
            th_lo <- thr
            th_hi <- thr
            sc_lo <- P$scoped
            sc_hi <- P$scoped
            if (is.na(w)) {
                th_lo[[k]] <- lo$threshold
                th_hi[[k]] <- hi$threshold
            } else {
                sc_lo[[w]]$thr[[k]] <- lo$threshold
                sc_hi[[w]]$thr[[k]] <- hi$threshold
            }
            pair_terms[[nm]] <- list(
                name = nm,
                key = k,
                tmat_lo = tm_lo,
                tmat_hi = tm_hi,
                thr_lo = th_lo,
                thr_hi = th_hi,
                scoped_lo = sc_lo,
                scoped_hi = sc_hi
            )
        }
        # The fit of each contour, bootstrapped by refitting the mixture on
        # resampled parent cells (contour_uncertainty()).
        contour_terms <- list()
        for (k in intersect(names(P$contours %||% list()), names(.contours))) {
            cf <- P$contours[[k]]
            w <- .cscope[[k]]
            ab <- .contours[[k]]$markers
            if (!isTRUE(cf$ok) || !all(ab %in% colnames(P$tmat))) {
                next
            }
            mk <- if (is.na(w)) {
                parent
            } else {
                score_populations(
                    P$tmat,
                    thr,
                    parent,
                    spec,
                    hi_thr = P$hi_thresholds,
                    quiet = TRUE,
                    scoped = P$scoped,
                    labels = FALSE
                )$masks[[w]]
            }
            if (is.null(mk)) {
                next
            }
            score_at <- function(levels) {
                tm <- P$tmat
                tm[, k] <- levels
                sp <- score_populations(
                    tm,
                    thr,
                    parent,
                    spec,
                    hi_thr = P$hi_thresholds,
                    quiet = TRUE,
                    scoped = P$scoped,
                    labels = FALSE
                )
                vapply(
                    sp$masks,
                    function(z) 100 * sum(z) / max(1L, sum(parent)),
                    numeric(1)
                )
            }
            cu <- contour_uncertainty(
                P$tmat[, ab[1]],
                P$tmat[, ab[2]],
                mk,
                .contours[[k]],
                score = score_at,
                K_full = cf$K,
                B = B,
                seed = seed_for(paste0(s, "\r", k, "\rcontour")),
                max_events = max_events
            )
            nm <- paste0("fit of ", k)
            trows[[length(trows) + 1L]] <- data.frame(
                sample_id = s,
                panel = panel_of[[s]] %||% NA_character_,
                marker = nm,
                threshold = cf$level,
                source = "mixture_contour",
                u_sampling = round(cu$u_inside, 5),
                u_method = NA_real_,
                u_combined = round(cu$u_inside, 5),
                valley_rel_depth = NA_real_,
                bootstrap_valley_rate = round(cu$k_same_rate, 3),
                n_parent_events = cu$n_events,
                basis = paste0(
                    cu$basis,
                    "; u is the spread of the parent's share inside the ",
                    "contour, percentage points; the valley-rate column holds ",
                    "the share of replicates choosing the same K"
                ),
                stringsAsFactors = FALSE
            )
            contour_terms[[nm]] <- if (is.null(cu$u)) {
                list(name = nm, key = k, missing = TRUE)
            } else {
                list(name = nm, key = k, u = cu$u)
            }
        }
        fu <- tryCatch(
            population_frequency_uncertainty(
                P$tmat,
                thr,
                parent,
                spec,
                u,
                cd45_x = g$cd45_x,
                cd45_live = g$masks$live_cells,
                cd45_threshold = g$cd45_threshold,
                cd45_u = cd45_u,
                cd45_or = g$cd45_or,
                lod_events = lod_events,
                loq_events = loq_events,
                scoped = P$scoped,
                scoped_u = scoped_u,
                gate_terms = pg$terms,
                pair_terms = pair_terms,
                contour_terms = contour_terms
            ),
            error = function(e) NULL
        )
        if (is.null(fu)) {
            return(done())
        }

        pp <- fu$per_population
        pp$sample_id <- s
        pp$panel <- panel_of[[s]] %||% NA_character_
        pp$qc_status <- verdicts[[s]]$qc_status %||% "pass"
        frows[[length(frows) + 1L]] <- pp
        if (!is.null(fu$budget)) {
            bb <- fu$budget
            bb$sample_id <- s
            brows[[length(brows) + 1L]] <- bb
        }
        done()
    }
    cores <- max(1L, as.integer(cores %||% 1L))
    res <- if (cores > 1L && .Platform$OS.type == "unix" && length(pops) > 1L) {
        parallel::mclapply(
            names(pops),
            one_sample,
            mc.cores = memory_safe_cores(
                min(cores, length(pops)),
                "gate uncertainty"
            ),
            mc.preschedule = FALSE
        )
    } else {
        lapply(names(pops), one_sample)
    }
    bad <- vapply(res, inherits, logical(1), "try-error")
    if (any(bad)) {
        stop(
            "gate uncertainty failed for ",
            sum(bad),
            " sample(s): ",
            as.character(res[bad][[1]])
        )
    }
    trows <- unlist(lapply(res, `[[`, "t"), recursive = FALSE)
    frows <- unlist(lapply(res, `[[`, "f"), recursive = FALSE)
    brows <- unlist(lapply(res, `[[`, "b"), recursive = FALSE)

    list(
        thresholds = if (length(trows)) do.call(rbind, trows) else NULL,
        frequencies = if (length(frows)) do.call(rbind, frows) else NULL,
        budget = if (length(brows)) do.call(rbind, brows) else NULL
    )
}

#' Compare a between-group difference against the gate uncertainty behind it
#'
#' Adds to a group comparison table the typical uncertainty within a sample, and
#' the ratio of the observed difference to it.
#'
#' Use the ratio as a screen and not as a test. Part of the uncertainty is
#' common to all samples of a run and cancels in a difference, so the ratio is
#' conservative. Below 1, the groups differ by less than the cut itself can
#' move; look at threshold_uncertainty.csv before interpreting the result.
#'
#' `difference_over_gate_u` uses the uncertainty of the gates only,
#' `difference_over_total_u` the gates and the counting together. They differ
#' for rare populations, where the number of events is small; the second is then
#' the one to use.
#'
#' The ratio is taken in the units of the test. The uncertainty is computed in
#' percentage points of CD45+. For a comparison in cells/uL (`measure` is
#' `cells_per_ul`) it is converted with each sample's own factor, cells_per_ul /
#' pct_of_cd45_pos, before the median is taken. The `*_pct_points` columns
#' remain in percentage points. Without `freq`, or for a measure without such a
#' factor, the ratios are NA.
#'
#' The uncertainty describes how repeatable a cut is and not whether it is in
#' the right place. A tail gate above the positive cells of a marker is
#' repeatable and wrong. `cuts_without_minimum` and `cut_above_positive_peak` in
#' the frequency table point to such cuts.
#'
#' @param gstats a table from [stats_group_comparison()]
#' @param ufreq the `frequencies` element of [run_gate_uncertainty()]
#' @param freq the frequency table the comparison was run on, needed only when
#'   `gstats` compared something other than `pct_of_cd45_pos`.
#' @return `gstats` with `gate_u_pct_points`, `difference_over_gate_u`,
#'   `total_u_pct_points` and `difference_over_total_u` appended, unchanged if
#'   the uncertainty table is missing
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 6, n_cells = 800)
#' u <- run_gate_uncertainty(
#'     x$pops,
#'     x$gates,
#'     x$verdicts,
#'     x$panel_of,
#'     x$spec,
#'     B = 5
#' )
#' stats <- stats_group_comparison(x$freq, x$group_of, reference = "control")
#' a <- annotate_gate_uncertainty(stats, u$frequencies)
#' a[, c("population", "gate_u_pct_points", "difference_over_gate_u")]
#' @export
annotate_gate_uncertainty <- function(gstats, ufreq, freq = NULL) {
    if (is.null(gstats) || !nrow(gstats)) {
        return(gstats)
    }
    gstats$gate_u_pct_points <- NA_real_
    gstats$difference_over_gate_u <- NA_real_
    gstats$total_u_pct_points <- NA_real_
    gstats$difference_over_total_u <- NA_real_
    if (is.null(ufreq) || !nrow(ufreq)) {
        return(gstats)
    }
    pass <- (ufreq$qc_status %||% "pass") == "pass"
    d <- abs(gstats$median_comparison - gstats$median_reference)

    # Per-sample factor from percentage points to the compared measure; 1 when
    # the comparison was on pct_of_cd45_pos, NA where it cannot be formed.
    meas <- unique(as.character(gstats$measure %||% "pct_of_cd45_pos"))
    to_meas <- function(sid) rep(1, length(sid))
    if (!identical(meas, "pct_of_cd45_pos")) {
        f <- NULL
        if (
            length(meas) == 1L &&
                !is.null(freq) &&
                all(c("sample_id", meas, "pct_of_cd45_pos") %in% names(freq))
        ) {
            ok <- is.finite(freq[[meas]]) &
                is.finite(freq$pct_of_cd45_pos) &
                freq$pct_of_cd45_pos > 0
            if (any(ok)) {
                f <- tapply(
                    freq[[meas]][ok] / freq$pct_of_cd45_pos[ok],
                    freq$sample_id[ok],
                    stats::median
                )
            }
        }
        to_meas <- function(sid) {
            if (is.null(f)) {
                rep(NA_real_, length(sid))
            } else {
                unname(f[as.character(sid)])
            }
        }
    }
    ratio <- function(u_col) {
        k <- ufreq[pass & is.finite(ufreq[[u_col]]), , drop = FALSE]
        if (!nrow(k)) {
            return(list(u = NULL, r = NULL))
        }
        um <- tapply(k[[u_col]], k$population, median, na.rm = TRUE)
        uc <- k[[u_col]] * to_meas(k$sample_id)
        um_meas <- if (any(is.finite(uc))) {
            tapply(uc, k$population, median, na.rm = TRUE)
        } else {
            um * NA_real_
        }
        u_m <- unname(um_meas[gstats$population])
        list(
            u = round(unname(um[gstats$population]), 4),
            r = ifelse(is.finite(u_m) & u_m > 0, round(d / u_m, 2), NA_real_)
        )
    }

    g <- ratio("u_pct_points")
    if (!is.null(g$u)) {
        gstats$gate_u_pct_points <- g$u
        gstats$difference_over_gate_u <- g$r
    }
    # Absent when the run predates the counting term, so guard on the column
    # rather than assuming the shape of the table handed in.
    if ("u_total_pct_points" %in% names(ufreq)) {
        t <- ratio("u_total_pct_points")
        if (!is.null(t$u)) {
            gstats$total_u_pct_points <- t$u
            gstats$difference_over_total_u <- t$r
        }
    }
    gstats
}


#' Uncertainty terms for the scatter, singlet and viability gates
#'
#' The cut of each pre-gate is derived again on bootstrap replicates of the
#' events it was derived from, with the same rule:
#'
#' * scatter: the lowest qualifying valley of log10 FSC-A, with the settings of
#'   [derive_scatter_gate()] (cube-root rescaling above `max_events`);
#' * singlets: the median minus 3 MADs of FSC-H/FSC-A on the scatter-gated
#'   events (square-root rescaling);
#' * viability: [threshold_uncertainty()] on the dye values of the singlets,
#'   with the floor of the live cut.
#'
#' For each, `parent_at(delta)` rebuilds the CD45+ parent with that cut moved by
#' `delta` and the other gates unchanged. Gates that were skipped have no term.
#' A gate whose cut could not be resampled has `u = NA`.
#'
#' @param g one sample's gate object from [apply_gate_hierarchy()].
#' @param B,max_events,grid as [threshold_uncertainty()].
#' @param seed_for `function(key)` giving the seed for one gate.
#' @return list(terms, rows): the terms for
#'   [population_frequency_uncertainty()], and rows for
#'   `threshold_uncertainty.csv`.
#' @keywords internal
pregate_terms <- function(
    g,
    B = 100L,
    seed_for,
    max_events = 20000L,
    grid = valley_setting_grid()
) {
    sg <- g$scatter_gate
    sb <- g$singlet
    if (is.null(sg) || is.null(sg$fsc_log10) || is.null(g$masks$cd45_pos)) {
        return(list(terms = list(), rows = list()))
    }
    lf <- sg$fsc_log10
    ls <- sg$ssc_log10
    n <- length(lf)
    sing_ok <- if (isTRUE(sb$skipped) || is.null(sb$ratio)) {
        rep(TRUE, n)
    } else {
        sb$ratio > sb$lo
    }
    if (!is.null(sb$unjudged)) {
        sing_ok <- sing_ok | sb$unjudged
    }
    # on the effective scale: dead cells above the cut (sign -1 for a live dye)
    vs <- g$viability_sign %||% 1
    vxe <- if (!is.null(g$viability_x)) vs * g$viability_x else NULL
    vte <- vs * (g$viability_threshold %||% NA_real_)
    live_ok <- if (is.null(vxe) || !is.finite(vte)) rep(TRUE, n) else vxe < vte
    cd45_ok <- if (
        is.null(g$cd45_x) || !is.finite(g$cd45_threshold %||% NA_real_)
    ) {
        rep(TRUE, n)
    } else {
        cd45_parent_pass(g$cd45_x, g$cd45_threshold, g$cd45_or)
    }
    sat <- sg$saturated %||% rep(FALSE, n)
    scat <- function(lo) {
        (!sat & lf > lo & lf < sg$fsc_hi & ls > sg$ssc_lo & ls < sg$ssc_hi) |
            (sat & lf > lo)
    }
    # The parts must rebuild the parent the pipeline used, or the terms would
    # describe a different gate.
    if (
        !identical(
            scat(sg$fsc_lo) & sing_ok & live_ok & cd45_ok,
            g$masks$cd45_pos
        )
    ) {
        return(list(terms = list(), rows = list()))
    }

    boot_sd <- function(x, stat, rate, key) {
        x <- x[is.finite(x)]
        if (length(x) < 500L) {
            return(NA_real_)
        }
        nd <- min(length(x), as.integer(max_events))
        v <- withr::with_seed(seed_for(key), {
            vapply(
                seq_len(as.integer(B)),
                function(i) {
                    stat(x[sample.int(length(x), nd, replace = TRUE)])
                },
                numeric(1)
            )
        })
        ok <- is.finite(v)
        if (sum(ok) < max(10L, 0.33 * B)) {
            return(NA_real_)
        }
        stats::sd(v[ok]) * if (length(x) > nd) (nd / length(x))^rate else 1
    }
    row <- function(name, thr, src, u, n_ev, basis) {
        data.frame(
            marker = name,
            threshold = thr,
            source = src,
            u_sampling = round(u, 5),
            u_method = NA_real_,
            u_combined = round(u, 5),
            valley_rel_depth = NA_real_,
            bootstrap_valley_rate = NA_real_,
            n_parent_events = n_ev,
            basis = basis,
            stringsAsFactors = FALSE
        )
    }
    terms <- list()
    rows <- list()

    u_sc <- boot_sd(
        lf[!sat],
        function(z) {
            density_valley(
                z,
                bins = 240L,
                smooth = 5,
                min_gap_frac = 0.10,
                prefer = "lowest"
            )
        },
        1 / 3,
        "scatter"
    )
    nm <- "scatter gate (FSC-A lower bound)"
    terms[[length(terms) + 1L]] <- list(
        name = nm,
        u = u_sc,
        parent_at = function(d) {
            scat(sg$fsc_lo + d) & sing_ok & live_ok & cd45_ok
        }
    )
    rows[[length(rows) + 1L]] <- row(
        nm,
        sg$fsc_lo,
        "lowest log10 FSC-A valley",
        u_sc,
        n,
        "valley bootstrap on log10 FSC-A, cube-root rescaled"
    )

    if (!isTRUE(sb$skipped) && !is.null(sb$ratio)) {
        rp <- sb$ratio[sg$mask]
        u_sb <- boot_sd(
            rp,
            function(z) stats::median(z) - 3 * stats::mad(z),
            1 / 2,
            "singlet"
        )
        nm <- "singlet band (FSC-H/FSC-A lower bound)"
        terms[[length(terms) + 1L]] <- list(
            name = nm,
            u = u_sb,
            parent_at = function(d) {
                scat(sg$fsc_lo) & sb$ratio > (sb$lo + d) & live_ok & cd45_ok
            }
        )
        rows[[length(rows) + 1L]] <- row(
            nm,
            sb$lo,
            "median - 3 MAD",
            u_sb,
            length(rp),
            "median - 3 MAD bootstrap, square-root rescaled"
        )
    }

    if (!is.null(vxe) && is.finite(vte)) {
        vsrc <- g$viability_source %||% "valley"
        tu <- threshold_uncertainty(
            vxe[sb$mask %||% sg$mask],
            source = vsrc,
            B = B,
            seed = seed_for("viability"),
            max_events = max_events,
            grid = grid,
            floor = g$viability_floor %||% -Inf,
            prefer = "lowest",
            min_rel_depth = VIABILITY_MIN_REL_DEPTH
        )
        nm <- paste0("viability (", g$viability_marker %||% "dye", ")")
        terms[[length(terms) + 1L]] <- list(
            name = nm,
            u = tu$u_combined,
            parent_at = function(d) {
                scat(sg$fsc_lo) & sing_ok & vxe < (vte + d) & cd45_ok
            }
        )
        rows[[length(rows) + 1L]] <- data.frame(
            marker = paste0(nm, " (live gate)"),
            threshold = g$viability_threshold,
            source = vsrc,
            u_sampling = round(tu$u_sampling, 5),
            u_method = round(tu$u_method, 5),
            u_combined = round(tu$u_combined, 5),
            valley_rel_depth = round(tu$rel_depth, 4),
            bootstrap_valley_rate = round(tu$valley_rate, 3),
            n_parent_events = tu$n_events,
            basis = tu$basis,
            stringsAsFactors = FALSE
        )
    }
    list(terms = terms, rows = rows)
}
