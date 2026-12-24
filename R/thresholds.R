# Density valley and threshold resolution

#' Find the deepest density valley between two modes
#'
#' Smooths a histogram, finds the peaks above `peak_frac` of the maximum, and
#' returns the valley between the pair of peaks with the largest depth *
#' min(height). Returns NA when the distribution has one mode; the threshold
#' then comes from a control or from the tail gate.
#'
#' The valley follows the staining intensity of each sample.
#' @param min_rel_depth minimum depth of the valley, as a fraction of the
#'   smaller of the two peaks beside it. It decides whether small positive
#'   populations are found.
#' @param min_upper_frac the upper mode must hold at least this fraction of
#'   events, so a cut cannot be placed out in the extreme tail where a handful
#'   of events form a bump.
#'
#' Fewer than 500 finite values give no cut. Retested on the final runs of
#' the open fluorescence sets: 92 sample-marker pairs with a minimum on at
#' least 20,000 live cells were subsampled 40 times each. The minimum was
#' found in 43% of subsamples of 100 events, 60% of 200, 69% of 300, 77% of
#' 500, 88% of 1,000 and 94% of 2,000; where found, the positive share
#' differed from the full data's by a median 2.1, 1.0, 0.73, 0.57, 0.45 and
#' 0.37 points (90th percentile 23, 6.6, 4.1, 3.2, 2.5, 2.1). The curve has
#' no break: at 500 events a subsample finds the minimum three times in four
#' and misplaces the share by under a point in half of them, and below 300
#' the 90th percentile error passes 4 points.
#' @param x A vector of values.
#' @param bins The bins. Default `220L`.
#' @param smooth The smooth. Default `4`.
#' @param peak_frac The peak frac. Default `0.02`.
#' @param min_gap_frac The min gap frac. Default `0.06`.
#' @param range_q The range q. Default `c(0.001, 0.999)`.
#' @param floor no cut is accepted at or below this value. Callers pass the
#'   transformed value of zero signal, `transform$fn(0, marker)`: a stained
#'   population cannot sit below zero. Without it, the small bump that
#'   compensated events form below zero, next to the negative peak, scores as a
#'   deep separation, and the cut lands under the negative peak, so every cell
#'   is called positive. On one cohort that put 87% of CD45+ cells "Vd1+" and
#'   emptied every population defined as Vd1-. Default `-Inf`, no floor.
#' @param ceiling no cut is accepted at or above this value. Default `Inf`; the
#'   viability step passes the dye's dominant mode to look for a minimum below
#'   it (see [apply_gate_hierarchy()]).
#' @param prefer which qualifying valley to return. `"deepest"`, the default,
#'   takes the best-separated pair of modes. `"lowest"` takes the qualifying
#'   valley nearest the bottom of the scale, which is what a gate meant to
#'   remove only NEGATIVE events needs: in whole blood the CD45 distribution has
#'   a negative mode, a dim mode (granulocytes) and a bright one (lymphocytes),
#'   the dim/bright valley is often the deepest, and taking it removed the
#'   granulocytes from the CD45+ parent. Used for the CD45 gate. Under
#'   `"lowest"` a valley also needs `min_lower_frac` of the events below it, so
#'   a ripple in the tail of the negative mode does not count as a separation.
#' @param min_lower_frac see `prefer`. Default `0.01`.
#' @param noise_alpha the family-wise rate at which counting noise alone may
#'   pass for a slope. A valley counts only where the density falls
#'   significantly from the first peak to it and rises significantly from it to
#'   the second, each judged against Poisson noise with a two-sided Bonferroni
#'   quantile over the non-overlapping smoothing windows (a SiZer-style test,
#'   Chaudhuri and Marron 1999). Relative depth alone does not see sample size:
#'   on single modes of 3,000 simulated events it found a valley in 81 of 150
#'   samples, most of them below 95% of the events, and on a flat shoulder of a
#'   few events per bin it split the shoulder. Default `0.05`; `NA` turns the
#'   test off.
#' @param spike for ion counts, the transformed value of one count. Most cells
#'   have zero counts of a marker they do not express, and that spike
#'   sets the scale every other peak is measured against, so a positive
#'   population of a few percent no longer counts as a peak. Values up to
#'   `spike` are left out of the histogram, and the lowest bin may then be the
#'   negative mode. Default: [count_scale()], which is empty for fluorescence.
#' @param details when TRUE return a list carrying the cut plus the relative
#'   depth of the valley and why no cut was found, instead of the bare cut.
#'   The default returns one number or `NA_real_`.
#'   [threshold_uncertainty()] uses the list form, because how deep a valley is
#'   determines how far the cut can move under resampling, and recomputing the
#'   smoothed histogram elsewhere would let the two drift apart.
#' @return the position of the valley, or `NA` when there is none. With
#'   `details = TRUE`, a list with `cut`, `rel_depth` (depth of the valley
#'   relative to the lower peak), `n_peaks` and `reason` (why there is no cut,
#'   otherwise `NA`).
#' @examples
#' set.seed(1)
#' x <- c(rnorm(3000, 0, 0.5), rnorm(2000, 4, 0.6))
#' density_valley(x)
#' @export
density_valley <- function(
    x,
    bins = 220L,
    smooth = 4,
    peak_frac = 0.02,
    min_gap_frac = 0.06,
    range_q = c(0.001, 0.999),
    min_rel_depth = 0.30,
    min_upper_frac = 0.002,
    floor = -Inf,
    prefer = c("deepest", "lowest"),
    min_lower_frac = 0.01,
    details = FALSE,
    noise_alpha = 0.05,
    ceiling = Inf,
    spike = count_scale()$spike %||% -Inf
) {
    prefer <- match.arg(prefer)
    none <- function(reason) {
        if (details) {
            list(
                cut = NA_real_,
                rel_depth = NA_real_,
                n_peaks = NA_integer_,
                reason = reason
            )
        } else {
            NA_real_
        }
    }
    x <- x[is.finite(x)]
    if (is.finite(spike)) {
        x <- spread_counts(x, spike)
        x <- x[x > spike]
    }
    if (length(x) < 500L) {
        return(none("fewer than 500 finite values"))
    }
    rg <- quantile(x, range_q, na.rm = TRUE)
    if (!all(is.finite(rg)) || diff(rg) <= 0) {
        return(none("degenerate range"))
    }
    h <- graphics::hist(
        x[x >= rg[1] & x <= rg[2]],
        breaks = seq(rg[1], rg[2], length.out = bins + 1L),
        plot = FALSE
    )
    y <- h$counts
    # Moving-average smoothing, the window truncated at the two ends rather than
    # the end bins left raw. A raw end bin holding a few events beside an empty
    # one is a "peak" and a "valley" of relative depth 1, which outscores every
    # real separation: on one sample of 2,956 cells it cut Vd2 below every cell
    # and emptied every population defined as Vd2-negative.
    k <- max(1L, as.integer(smooth))
    nb <- length(y)
    cs <- c(0, cumsum(y))
    lo_b <- pmax(1L, seq_len(nb) - k)
    hi_b <- pmin(nb, seq_len(nb) + k)
    wb <- hi_b - lo_b + 1L
    ys <- (cs[hi_b + 1L] - cs[lo_b]) / wb
    ctr <- h$mids
    mx <- max(ys)
    pk <- which(
        c(FALSE, ys[-1] >= ys[-length(ys)]) &
            c(ys[-length(ys)] >= ys[-1], FALSE) &
            ys > peak_frac * mx
    )
    if (is.finite(spike) && nb > 1L && ys[1] >= ys[2]) {
        pk <- union(1L, pk)
    }
    if (length(pk) < 2L) {
        return(none("unimodal: fewer than two peaks"))
    }
    min_gap <- min_gap_frac * diff(range(ctr))
    tot <- sum(ys[is.finite(ys)])
    # Significant slope, as in SiZer (Chaudhuri and Marron 1999). At each bin
    # the slope is estimated by the events in the w bins to its right minus
    # those in the w bins to its left. The counts are Poisson, so the variance
    # of the difference is their sum. A slope is significant beyond a two-sided
    # Bonferroni quantile over the nb / w windows that do not overlap.
    #
    # A minimum is accepted only where the density falls significantly between
    # the first peak and the valley and rises significantly between the valley
    # and the second peak. The heights alone are not sufficient, because they
    # are extremes of many noisy bins. The slope is judged at several scales,
    # the smoothing window and 2, 4 and 8 times it, because a few thousand
    # events are too few at the finest scale. The Bonferroni count covers all
    # windows at all scales.
    sig_dn <- sig_up <- rep(FALSE, nb)
    if (is.finite(noise_alpha)) {
        ws <- (2L * k + 1L) * c(1L, 2L, 4L, 8L)
        ws <- ws[nb > 2L * ws]
        zc <- stats::qnorm(1 - noise_alpha / (2 * max(1, sum(nb %/% ws))))
        for (w in ws) {
            js <- w:(nb - w)
            rs <- cs[js + w + 1L] - cs[js + 1L]
            ls <- cs[js + 1L] - cs[js - w + 1L]
            zs <- (rs - ls) / sqrt(pmax(rs + ls, 1))
            sig_dn[js] <- sig_dn[js] | zs < -zc
            sig_up[js] <- sig_up[js] | zs > zc
        }
    }
    best <- NULL
    cands <- list()
    for (i in seq_len(length(pk) - 1L)) {
        for (j in (i + 1L):length(pk)) {
            a <- pk[i]
            b <- pk[j]
            if (ctr[b] - ctr[a] < min_gap) {
                next
            }
            vi <- a + which.min(ys[a:b]) - 1L
            if (ctr[vi] <= floor || ctr[vi] >= ceiling) {
                next
            }
            lo <- min(ys[a], ys[b])
            depth <- lo - ys[vi]
            if (depth <= 0) {
                next
            }
            # RELATIVE depth: how completely the two modes separate, independent
            # of how tall they are. The previous scoring used depth *
            # min(height), which is an ABSOLUTE quantity and therefore preferred
            # whichever peak pair contained the most events. That is wrong
            # whenever the positive population is a minority: in a sample where
            # CD45+ cells are ~5% of events, a shallow ripple inside the
            # enormous negative peak scores higher than the clean, deep
            # separation between negative and positive, so the threshold lands
            # inside the negative distribution and calls background positive.
            # For CD45 that would change every population, because all of them
            # lie inside its gate.
            rel <- depth / lo
            if (rel < min_rel_depth) {
                next
            }
            # The upper mode must be a population, not a tail artefact.
            if (sum(ys[vi:length(ys)], na.rm = TRUE) < min_upper_frac * tot) {
                next
            }
            # And, when the lowest valley is wanted, so must the lower one.
            if (
                prefer == "lowest" &&
                    sum(ys[seq_len(vi)], na.rm = TRUE) < min_lower_frac * tot
            ) {
                next
            }
            # A dip counting noise could have made; see noise_alpha.
            if (
                is.finite(noise_alpha) &&
                    !(any(sig_dn[a:vi]) && any(sig_up[vi:b]))
            ) {
                next
            }
            # Among candidates that genuinely separate, prefer the deepest
            # separation and break ties toward the wider peak spacing (a
            # better-resolved pair).
            cands[[length(cands) + 1L]] <- list(
                score = rel + 0.05 * (ctr[b] - ctr[a]) / diff(range(ctr)),
                cut = ctr[vi],
                rel_depth = rel
            )
        }
    }
    for (cd in cands) {
        better <- if (prefer == "lowest") {
            is.null(best) ||
                cd$cut < best$cut ||
                (cd$cut == best$cut && cd$score > best$score)
        } else {
            is.null(best) || cd$score > best$score
        }
        if (better) best <- cd
    }
    if (is.null(best)) {
        return(none("no peak pair separates enough"))
    }
    if (details) {
        list(
            cut = best$cut,
            rel_depth = best$rel_depth,
            n_peaks = length(pk),
            reason = NA_character_
        )
    } else {
        best$cut
    }
}

#' Resolve a threshold for one marker, recording where the value came from
#'
#' The first rule that applies is used:
#'
#' 0. manual override for this sample;
#' 1. value from the config, for every sample;
#' 2. density valley within the parent, for markers with two modes;
#' 3. quantile of a control, for markers with one mode;
#' 4. tail gate, for markers with one mode and no control (`needs_review`);
#' 5. quantile of the sample, where no tail gate can be placed (`needs_review`).
#'
#' A valley below the value from the control is rejected, because it lies inside
#' the background.
#'
#' The tail gate comes before the quantile because a cut at the 90th percentile
#' reports 10% positive cells in every sample. The tail gate lies a fixed number
#' of robust standard deviations above the dominant mode, so a sample without
#' positive cells reports almost none. It serves the same case as openCyto's
#' `gate_tail`, one mode with a positive tail (Finak et al. 2014), with a
#' different rule; see [tail_threshold()]. It assumes that the dominant mode is
#' negative, which one mode cannot confirm (see [tail_gate_cut()]), so the cut
#' is flagged for review. The quantile remains for distributions without a
#' measurable spread.
#'
#' An override (0) changes the cut of one sample, while a value under
#' `thresholds:` (1) changes it for every sample. The two have different
#' `source` values: `manual` is a cut that a person moved in one sample, with a
#' recorded reason, and `config` a cut declared for the assay.
#'
#' @param marker Marker name.
#' @param x_parent The x parent.
#' @param cfg_value The cfg value.
#' @param control_x The control x.
#' @param control_q The control q. Default `0.995`.
#' @param fallback_q The fallback q. Default `0.9`.
#' @param override Optional list for this sample and marker carrying
#'   `threshold`, and optionally `reason` and `set_by`. See
#'   [sample_override()].
#' @param adaptive Sweep the kernel bandwidth and try the tail and Otsu rules
#'   before falling back to a quantile. See [best_threshold()]. `FALSE` by
#'   default, because it moves thresholds and a threshold that moves moves
#'   every frequency beneath it.
#' @param control_kind What `control_x` is, which decides the `source` string
#'   recorded. `"control_q995"` for an unstained tube, `"fmo_q995"` for a
#'   fluorescence-minus-one control, `"fmm_q995"` for a tube missing several
#'   reagents at once, whose negative is narrower than a true FMO's, so the
#'   cut it anchors is permissive. The arithmetic is identical in all three
#'   cases; they are named apart because they are different experiments and
#'   support different claims. See [parse_fmo_map()].
#' @param prefer Passed to [density_valley()] and [best_threshold()]: `"lowest"`
#'   for a gate that should remove only the negative mode, such as CD45.
#'   Default `"deepest"`.
#' @param floor No derived cut is accepted at or below this value; see
#'   [density_valley()]. Pass `transform$fn(0, marker)` for a fluorescence
#'   marker. Default `-Inf`. A manual, config or control cut is not floored:
#'   each is a decision someone made, not one the density made.
#' @param control_threshold A cut already placed on the control by the caller,
#'   used in place of `control_q` of `control_x`. [control_cut()] produces one
#'   and refuses a control that is brighter than the sample, which a minus
#'   control cannot be. `NULL` by default, in which case the quantile is taken
#'   here as before.
#' @param fmo_sets_cut When `TRUE` and the control is a true FMO
#'   (`control_kind = "fmo_q995"`), the FMO's cut is used even where the
#'   sample's own valley sits higher, and the source reads
#'   `fmo_q995_valley_lowered`. The FMO is the published reference for where
#'   positivity starts (Maecker & Trotter 2006; Cossarizza et al. 2019), so
#'   events between its edge and a higher valley are dim positives, not
#'   negatives. `FALSE` by default: an FMO argues a cut down validly only
#'   where its negative is the sample's own, the same cells stained the same
#'   day, and one FMO tube serves every sample of its panel or `control_group`,
#'   which this package cannot check against each sample; a valley is evidence
#'   from the sample itself. Raising a valley that sits below the FMO's edge is
#'   applied by default, since that errs towards fewer false positives. Never
#'   applied to an unstained or minus-multiple tube: their negatives lack the
#'   panel's spreading and sit too low to argue a cut down.
#' @param tail_gate whether a cut with no density minimum may be a tail gate
#'   above the dominant mode. Default: not under `prefer = "lowest"`, since
#'   for CD45 the dominant mode may be the positive cells. The viability gate
#'   passes `TRUE`: its floor is the live mode, so a tail gate sits above the
#'   living cells.
#' @param min_rel_depth passed to [density_valley()]. Default `0.30`; the
#'   viability gate passes a lower value (see [apply_gate_hierarchy()]).
#' @param tail which side of the dominant mode a tail gate goes, where one is
#'   needed: `"upper"` (default) takes the mode to be the negative population;
#'   `"lower"` is the analyst's declaration that it is the positive one, read
#'   from `thresholds: <marker>: {tail: lower}`. See [tail_gate_cut()].
#' @param low_peak search for a minimum below a weak bright population when
#'   the usual search finds none ([low_peak_valley()]). Default TRUE.
#' @return a list: `threshold`, `source` (which rule placed it),
#'   `needs_review`, `override_reason` and `override_by` for a manual cut,
#'   `derived_threshold` and `derived_source` (the cut the sample's own density
#'   gave, when a control placed it), the settings used (`floor`, `prefer`,
#'   `tail`, `min_rel_depth`) and `main_peak`.
#' @examples
#' set.seed(1)
#' values <- c(rnorm(3000, 0, 0.4), rnorm(1500, 4, 0.5))
#' r <- resolve_threshold("CD8", values)
#' r$threshold
#' r$source
#' @export
resolve_threshold <- function(
    marker,
    x_parent,
    cfg_value = NULL,
    control_x = NULL,
    control_q = 0.995,
    fallback_q = 0.90,
    override = NULL,
    control_kind = c("control_q995", "fmo_q995", "fmm_q995"),
    control_threshold = NULL,
    adaptive = FALSE,
    floor = -Inf,
    prefer = c("deepest", "lowest"),
    fmo_sets_cut = FALSE,
    tail = c("upper", "lower"),
    tail_gate = !identical(prefer, "lowest"),
    min_rel_depth = 0.30,
    low_peak = TRUE
) {
    prefer <- match.arg(prefer)
    tail <- match.arg(tail)
    control_kind <- match.arg(control_kind)
    # A pair projection or contour level is not an ion count, even on a mass
    # run: it is centred on the parent's median, and the count rules (values at
    # or below one count dropped, the background limit) removed half its cells.
    # On one public bone-marrow CyTOF set pair(CD4, -CD8) within T cells went
    # from a valley with 0.996 agreement with the manual gates to a tail gate
    # with 0.438.
    if (isTRUE(is_derived_key(marker[1]))) {
        withr::local_options(list(cyraven.count_scale = NULL))
    }
    out <- function(
        threshold,
        source,
        needs_review,
        reason = NA_character_,
        by = NA_character_,
        derived = NA_real_,
        derived_source = NA_character_
    ) {
        list(
            threshold = if (source %in% c("manual", "config")) {
                threshold
            } else {
                untie_cut(
                    x_parent,
                    threshold,
                    if (identical(source, "quantile_fallback")) {
                        1 - fallback_q
                    } else {
                        NA_real_
                    }
                )
            },
            source = source,
            needs_review = needs_review,
            override_reason = reason,
            override_by = by,
            # Carried so a control-anchored cut can still be compared against
            # the cut the sample's own density implied. Without this the
            # agreement diagnostic compares the control against itself and
            # reports zero.
            derived_threshold = derived,
            derived_source = derived_source,
            # Kept so threshold_uncertainty() re-derives the cut under the same
            # rule.
            floor = floor,
            prefer = prefer,
            tail = tail,
            min_rel_depth = min_rel_depth,
            main_peak = if (
                source %in%
                    c("tailgate", "quantile_fallback") &&
                    identical(tail, "upper")
            ) {
                main_peak_above_zero(x_parent, floor)
            } else {
                c(peak = NA_real_, sd = NA_real_)
            }
        )
    }

    ov <- suppressWarnings(as.numeric(override$threshold %||% NA_real_))
    if (is.finite(ov)) {
        return(out(
            ov,
            "manual",
            FALSE,
            reason = as.character(override$reason %||% NA_character_)[1],
            by = as.character(override$set_by %||% NA_character_)[1]
        ))
    }

    if (!is.null(cfg_value) && is.finite(cfg_value)) {
        return(out(cfg_value, "config", FALSE))
    }
    # A caller that has already placed and validated the cut on the control
    # passes it here; see control_cut(). Everything downstream is identical
    # either way.
    ctrl <- suppressWarnings(as.numeric(control_threshold %||% NA_real_))[1]
    if (!is.finite(ctrl)) {
        ctrl <- if (!is.null(control_x) && length(control_x) > 100L) {
            untie_cut(
                control_x,
                as.numeric(quantile(control_x, control_q, na.rm = TRUE)),
                1 - control_q
            )
        } else {
            NA_real_
        }
    }
    # Adaptive. `best_threshold()` tries several bandwidths, adds the tail gate
    # and Otsu's threshold, and scores every candidate in the same way. Off by
    # default, because a different cut changes every frequency below it.
    #
    # When a cut from a control is used:
    # * The derived cut has no support (`quantile_fallback`). The control is
    #   used whether it is higher or lower, and the review flag is removed
    #   (`control_q995`, `fmo_q995`, `fmm_q995`).
    # * The derived cut lies below the control. The control shows that the
    #   negative population reaches further than the density of the sample
    #   suggested. The control is used, and the derived cut stays in the row.
    #
    # A derived cut above the control is kept. The negative population of an
    # unstained or minus-multiple tube lacks the spreading of the panel and is
    # at most as wide as that of the sample. A true FMO has this spreading; with
    # fmo_sets_cut it defines positivity in both directions.
    take_control <- function(b) {
        if (!is.finite(ctrl)) {
            return(NULL)
        }
        # No density minimum: the quantile and the tail gate both stand in for a
        # cut the data did not show, and an independent control beats either.
        blind <- b$source %in%
            c("quantile_fallback", "tailgate", "count_background")
        lower <- isTRUE(fmo_sets_cut) &&
            identical(control_kind, "fmo_q995") &&
            b$threshold > ctrl
        if (!blind && !(b$threshold < ctrl) && !lower) {
            return(NULL)
        }
        out(
            ctrl,
            if (blind) {
                control_kind
            } else if (lower) {
                paste0(control_kind, "_valley_lowered")
            } else {
                paste0(control_kind, "_valley_rejected")
            },
            FALSE,
            derived = b$threshold,
            derived_source = b$source
        )
    }

    # A weak bright population. density_valley() does not accept a mode below 2%
    # of the height of the negative one, so a rare bright population would get a
    # tail gate; see low_peak_valley().
    lp <- if (isTRUE(low_peak) && identical(tail, "upper")) {
        low_peak_valley(
            x_parent,
            floor = floor,
            prefer = prefer,
            min_rel_depth = min_rel_depth
        )
    } else {
        NA_real_
    }
    if (isTRUE(adaptive)) {
        b <- best_threshold(
            x_parent,
            fallback_q = fallback_q,
            floor = floor,
            prefer = prefer,
            tail = tail
        )
        if (
            is.finite(lp) &&
                (identical(b$source, "quantile_fallback") ||
                    startsWith(b$source %||% "", "tailgate") ||
                    !is.finite(b$threshold))
        ) {
            b <- list(threshold = lp, source = "valley_low_peak")
        }
        if (is.finite(b$threshold)) {
            tc <- take_control(b)
            if (!is.null(tc)) {
                return(tc)
            }
            # No density minimum (a fixed quantile or a tail rule) is flagged
            # for review on this path as on the default one below: a tail cut is
            # a convention, not a boundary the data show.
            return(out(
                b$threshold,
                b$source,
                identical(b$source, "quantile_fallback") ||
                    startsWith(b$source %||% "", "tailgate")
            ))
        }
    }

    v <- density_valley(
        x_parent,
        floor = floor,
        prefer = prefer,
        min_rel_depth = min_rel_depth
    )
    if (is.finite(v)) {
        tc <- take_control(list(threshold = v, source = "valley"))
        if (!is.null(tc)) {
            return(tc)
        }
        return(out(v, "valley", FALSE))
    }
    if (is.finite(lp)) {
        tc <- take_control(list(threshold = lp, source = "valley_low_peak"))
        if (!is.null(tc)) {
            return(tc)
        }
        return(out(lp, "valley_low_peak", FALSE))
    }
    # No minimum. The tail gate above the dominant mode, where it can be placed
    # sensibly; see tail_gate_cut(). The quantile it used to fall through to
    # reported 10% positive whatever the sample held.
    tg <- if (!isTRUE(tail_gate)) {
        NA_real_
    } else {
        tail_gate_cut(x_parent, floor, tail)
    }
    # Ion counts have a true zero. Mass cytometry counts the metal ions of the
    # antibody tags (Bandura et al. 2009, https://doi.org/10.1021/ac901049w). A
    # cell without the tag shows a few counts at most, from oxide and isotope
    # spillover, and there is no autofluorescence.
    #
    # Where a marker has no minimum but most events lie above the background
    # limit, most cells carry the tag, and the limit is the cut, as for CD45
    # with --platform mass. The tail gate would lie above the positive cells: in
    # one public PBMC data set it put the CD3 cut above every event in all eight
    # files. The same applies where the tail gate leaves no event above it while
    # a quarter or more lie above the limit. In an open bone-marrow file each
    # CD3 isotope had 34-46% of the events above 10 counts.
    #
    # Where fewer events lie above the limit, or the negative cells themselves
    # reach far above 10 counts, the tail gate is used. It is also used when the
    # caller sets a floor above the limit, because the dominant mode is then
    # negative. The viability gate does this, since live cells take up some
    # intercalator.
    .cs <- count_scale()
    if (
        !is.null(.cs) &&
            is.finite(.cs$background %||% NA_real_) &&
            isTRUE(tail_gate) &&
            identical(tail, "upper") &&
            !(is.finite(floor) && floor >= .cs$background)
    ) {
        .above <- mean(x_parent > .cs$background, na.rm = TRUE)
        if (
            .above > 0.5 ||
                (.above >= 0.25 &&
                    is.finite(tg) &&
                    !any(x_parent > tg, na.rm = TRUE))
        ) {
            tc <- take_control(list(
                threshold = .cs$background,
                source = "count_background"
            ))
            if (!is.null(tc)) {
                return(tc)
            }
            return(out(.cs$background, "count_background", TRUE))
        }
    }
    if (is.finite(tg)) {
        tc <- take_control(list(threshold = tg, source = "tailgate"))
        if (!is.null(tc)) {
            return(tc)
        }
        return(out(tg, "tailgate", TRUE))
    }
    # Floored like every derived cut: a quantile below zero signal would call
    # events positive that no stain put there.
    qf <- untie_cut(
        x_parent,
        max(as.numeric(quantile(x_parent, fallback_q, na.rm = TRUE)), floor),
        1 - fallback_q
    )
    tc <- take_control(list(threshold = qf, source = "quantile_fallback"))
    if (!is.null(tc)) {
        return(tc)
    }
    out(qf, "quantile_fallback", TRUE)
}

#' The fixed cut a `thresholds:` configuration entry declares, if any
#'
#' An entry is a bare number, or a list carrying `threshold` and optionally
#' `tail` (other fields, such as `source`, are ignored).
#' @param v the entry, or NULL.
#' @return a number, or NULL.
#' @keywords internal
cfg_threshold <- function(v) if (is.list(v)) v$threshold else v

#' The tail-gate side a `thresholds:` configuration entry declares
#'
#' `{tail: lower}` declares that the marker's dominant mode in its parent is
#' the positive population; see [tail_gate_cut()].
#' @param v the entry, or NULL.
#' @return `"lower"` where declared, `"upper"` otherwise.
#' @keywords internal
cfg_tail <- function(v) {
    if (
        is.list(v) && identical(tolower(as.character(v$tail %||% "")), "lower")
    ) {
        "lower"
    } else {
        "upper"
    }
}

#' Whether a cut was placed without a density minimum
#'
#' `quantile_fallback` and the default path's `tailgate` both mean the sample's
#' density showed no minimum for this marker. Counted together wherever the
#' run reports how often that happened, so the count does not fall just
#' because the tail gate now stands in for the quantile.
#' @param source `source` strings from [resolve_threshold()].
#' @return logical vector.
#' @keywords internal
no_minimum <- function(source) {
    as.character(source) %in% c("quantile_fallback", "tailgate")
}

#' Whether a cut was placed from a control tube rather than the sample's data
#'
#' True for every source a control produced: `control_q995`, `fmo_q995`,
#' `fmm_q995` and their `_valley_rejected` / `_valley_lowered` variants, and
#' `background_q999`, a cut set on an unstimulated well (R/background.R).
#' @param source the `source` column of thresholds_used.csv
#' @return logical vector
#' @noRd
control_anchored <- function(source) {
    grepl("^(control|fmo|fmm)_q995|^background_q999", as.character(source))
}

#' Move a cut off a block of identical values
#'
#' Populations are scored with `>` and `<`, so an event equal to the cut belongs
#' to neither side. This matters where many events share one value, as in
#' integer channel data or with the capped values of `--keep-margin-events`. If
#' the top 15% of the events have the same value, a high quantile equals that
#' value and `> cut` selects nothing.
#'
#' The cut is moved to the midpoint between the shared value and its nearest
#' neighbour on one side. With `target_above` (the intended positive fraction of
#' a quantile) the side that comes closer to the target is taken. Without it the
#' block stays below the cut.
#'
#' @param x the values the cut is applied to.
#' @param cut the proposed cut.
#' @param target_above intended fraction of `x` above the cut, or NA.
#' @return the cut, unchanged unless some value of `x` equals it.
#' @keywords internal
untie_cut <- function(x, cut, target_above = NA_real_) {
    if (length(cut) != 1L || !is.finite(cut)) {
        return(cut)
    }
    x <- x[is.finite(x)]
    if (!any(x == cut)) {
        return(cut)
    }
    below <- x[x < cut]
    above <- x[x > cut]
    step <- max(abs(cut), 1) * 1e-9
    # block counted above
    lo <- if (length(below)) (max(below) + cut) / 2 else cut - step
    # block counted below
    hi <- if (length(above)) (cut + min(above)) / 2 else cut + step
    if (!is.finite(target_above)) {
        return(hi)
    }
    if (abs(mean(x > lo) - target_above) <= abs(mean(x > hi) - target_above)) {
        lo
    } else {
        hi
    }
}

#' Look up a per-sample, per-marker threshold override
#'
#' Reads the `sample_overrides:` block of the config, which is keyed on sample
#' identifier and then on marker:
#'
#' ```yaml
#' sample_overrides:
#'   D07:
#'     CCR7:
#'       threshold: 2.15
#'       reason: "valley found inside the negative mode, see gating_qc.png"
#'       set_by: "initials or name"
#' ```
#'
#' Sample and marker names must match `thresholds_used.csv` exactly. Entries for
#' samples or markers that are not in the run have no effect, so that a config
#' can be used for several cohorts. They are listed once by
#' [report_unused_overrides()].
#'
#' @param overrides the `sample_overrides` list, or NULL
#' @param sample_id sample identifier
#' @param marker marker name
#' @return a list carrying at least `threshold`, or NULL when none applies
#' @examples
#' overrides <- list(
#'     S01 = list(
#'         CCR7 = list(
#'             threshold = 2.1,
#'             reason = "shoulder, not a valley",
#'             set_by = "analyst"
#'         )
#'     )
#' )
#' sample_override(overrides, "S01", "CCR7")$threshold
#' sample_override(overrides, "S02", "CCR7")
#' @export
sample_override <- function(overrides, sample_id, marker) {
    if (is.null(overrides) || !length(overrides)) {
        return(NULL)
    }
    s <- overrides[[as.character(sample_id)]]
    if (is.null(s) || !length(s)) {
        return(NULL)
    }
    e <- s[[as.character(marker)]]
    if (is.null(e)) {
        return(NULL)
    }
    # A number alone is accepted; it then has no reason and no name.
    if (!is.list(e)) {
        e <- list(threshold = e)
    }
    if (!is.finite(suppressWarnings(as.numeric(e$threshold %||% NA_real_)))) {
        return(NULL)
    }
    e
}

#' Report override entries that matched nothing
#'
#' An override silently applying to no sample is the failure mode this guards:
#' the analyst believes a cut was corrected, the run says nothing, and the
#' uncorrected number is published.
#'
#' @param overrides the `sample_overrides` list, or NULL
#' @param applied character vector of "sample\\rmarker" keys that were used
#' @return invisibly, the character vector of unused keys
#' @keywords internal
report_unused_overrides <- function(overrides, applied) {
    if (is.null(overrides) || !length(overrides)) {
        return(invisible(character(0)))
    }
    want <- unlist(
        lapply(names(overrides), function(s) {
            paste0(s, "\r", names(overrides[[s]]))
        }),
        use.names = FALSE
    )
    unused <- setdiff(want, applied)
    if (length(unused)) {
        log_msg(
            "WARNING ",
            length(unused),
            " sample_overrides entr(y/ies) matched no ",
            "sample and marker in this run and were NOT applied:"
        )
        for (u in utils::head(unused, 8L)) {
            log_msg("    ", sub("\r", " / ", u))
        }
        if (length(unused) > 8L) {
            log_msg("    ... and ", length(unused) - 8L, " more")
        }
        log_msg(
            "  names are matched exactly as they appear in thresholds_used.csv"
        )
    }
    invisible(unused)
}

# =============================================================================

#' Compare each sample's cut with the same cut in the other samples
#'
#' A cut far from those of the other samples of the panel (robust z above
#' `z_max` against the median of the others, scaled by their MAD floored at
#' `mad_floor`) is a scale outlier. The other samples must number at least
#' `min_peers`: with two donors measured twice each, the median of the other
#' three is the other donor's cut, and the check only says that the donors
#' differ (on an open mass cytometry set it flagged all four CD66 cuts and a
#' MIP1b cut at robust z 18.5).
#'
#' The robust z is the modified z-score of Iglewicz and Hoaglin (1993, How to
#' Detect and Handle Outliers, ASQC Quality Press): [stats::mad()] already
#' scales the MAD by 1.4826, so |cut - median| / mad equals their
#' 0.6745 |cut - median| / MAD, and 3.5 is the limit they recommend. The
#' floor of 0.25 keeps peers that agree closely from flagging a cut that
#' differs only by its own sampling error: on the final runs of the open
#' data, the peers' MAD was under 0.25 in 63% of 193 panel-marker sets with
#' five or more samples, and with the floor a cut is flagged only beyond
#' 3.5 x 0.25 = 0.875 units, the 99th percentile of the standard uncertainty
#' of a single cut (0.88; median 0.12, 3,689 cuts in
#' `threshold_uncertainty.csv`).
#' @param v cuts, one per sample.
#' @param peer logical, which samples are peers (controls and samples that
#'   failed staining QC are judged but are not peers).
#' @param min_peers fewest other peer samples a sample is compared with.
#'   Default 4.
#' @param z_max,mad_floor see above. Defaults 3.5 and 0.25.
#' @return data.frame(peer_median, robust_z, scale_outlier, n_peers).
#' @keywords internal
cut_scale_outliers <- function(
    v,
    peer,
    min_peers = 4L,
    z_max = 3.5,
    mad_floor = 0.25
) {
    n <- length(v)
    out <- data.frame(
        peer_median = rep(NA_real_, n),
        robust_z = NA_real_,
        scale_outlier = FALSE,
        n_peers = NA_integer_
    )
    if (sum(is.finite(v[peer])) < min_peers + 1L) {
        return(out)
    }
    for (j in seq_len(n)) {
        others <- v[-j][peer[-j]]
        others <- others[is.finite(others)]
        if (length(others) < min_peers || !is.finite(v[j])) {
            next
        }
        med <- stats::median(others)
        z <- abs(v[j] - med) / max(stats::mad(others), mad_floor)
        out$peer_median[j] <- round(med, 4)
        out$robust_z[j] <- round(z, 2)
        out$scale_outlier[j] <- z > z_max
        out$n_peers[j] <- length(others)
    }
    out
}

#' Do the cuts of one marker fall into two groups?
#'
#' When the valley search picks a different minimum in different files, the
#' cuts fall into two groups, and the spread of the peers is itself widened by
#' the split, so the per-sample robust z flags at most one of them: on an open
#' data set the all-cell CD45RA cuts were 1.58-1.76 in three files and
#' 2.87-4.37 in seven, and only one of the three was flagged. Here the sorted
#' cuts are split at their largest gap; a gap of at least `min_gap` with at
#' least `min_side` samples on each side is reported as two groups, since then
#' no single sample is the outlier. Over the open data sets the largest gap
#' between the cuts of one marker had a median of 0.1-0.7 per set, and the
#' splits that were real (two staining groups, as above) 1.1-1.6. Retested on
#' the final runs of all 19 setups: of 189 panel and marker pairs with at
#' least four samples, the largest gap with two samples on each side had a
#' median of 0.2, and 27 reached 1. Of those, 22 separate tissues or a cut
#' without a minimum from minima, and the other 5 separate different minima
#' (CD45RA, CD4 with its monocyte mode, CD66 with one donor's background):
#' each is a difference the warning should name.
#' @param v cuts, named by sample.
#' @param min_gap smallest gap on the analysis scale. Default 1.
#' @param min_side fewest samples on each side. Default 2.
#' @return NULL, or list(low, high, gap) with `low` and `high` the sample
#'   names of the two groups.
#' @keywords internal
cut_two_groups <- function(v, min_gap = 1, min_side = 2L) {
    v <- v[is.finite(v)]
    if (length(v) < 2L * min_side) {
        return(NULL)
    }
    o <- sort(v)
    g <- diff(o)
    ok <- seq_along(g) >= min_side & seq_along(g) <= length(o) - min_side
    if (!any(ok)) {
        return(NULL)
    }
    i <- which(ok)[which.max(g[ok])]
    if (g[i] < min_gap) {
        return(NULL)
    }
    list(
        low = names(o)[seq_len(i)],
        high = names(o)[-seq_len(i)],
        gap = unname(g[i])
    )
}

#' The populations whose definition uses one cut
#' @param spec resolved specification (attribute `cut_scope`).
#' @param marker the marker.
#' @param within the parent the cut is derived in, or NA for the all-cell cut.
#' @return character vector of population names.
#' @keywords internal
populations_using_cut <- function(spec, marker, within = NA_character_) {
    cs <- attr(spec, "cut_scope") %||% list()
    Filter(
        function(P) {
            if (!marker %in% names(spec[[P]])) {
                return(FALSE)
            }
            sc <- cs[[P]][[marker]] %||% NA_character_
            if (is.na(within)) is.na(sc) else identical(sc, within)
        },
        names(spec)
    )
}

#' Upper limit of a marker's negative population from cells known to lack it
#'
#' On ion counts the negative population has a long right tail, so a tail gate
#' from the spread of the mode's core falls inside it. On an open bone-marrow
#' mass cytometry file CD34 had no density minimum (the bright mode was 2% of
#' the negative mode's height), the cut fell to the background limit of 10
#' counts, and 14.8% of cells were called CD34+ progenitors. Cells that the
#' configuration itself places outside every population defined as positive
#' for the marker are a negative reference measured in the same tube: when
#' every population with `marker: above` requires CD3 `below`, CD3+ cells are
#' negative for the marker. The cut is the 99.5th percentile of the marker on
#' them, and replaces the sample's own cut only when it is higher.
#'
#' Why the 99.5th and not the 99.9th. Where a marker does have a density
#' minimum, the 99.9th percentile of such a reference lies nearer to it: on
#' the final runs of the open mass cytometry sets it was the nearest of 99th,
#' 99.5th and 99.9th for 49 of 53 cuts at a minimum (median 2,640 reference
#' events), changing the positive share by a median 0.8% against 2.9% for the
#' 99.5th. But this rule acts only where there is no minimum, that is where
#' the negatives' tail runs into the positive cells, and there the 99.9th cut
#' into them. With it the six open mass sets in which the rule acts were run
#' again: B cells fell from 4.21% to 3.49% of CD45+ cells (Crowell), CD16+ NK
#' cells from 0.48% to 0.09% and CD16- NK cells from 2.16% to 0.92% (Levine),
#' NK cells from 0.88% to 0.59% (CytoNorm controls) and CD16+ NK cells from
#' 0.74% to 0.59% (Figure 2 CyTOF). The 99.5th percentile is kept.
#'
#' Cell conjugates that pass the singlet gate carry both markers, so the top
#' of the reference can be the positive population itself: in one whole-blood
#' donor of the same data set, 0.5-1% of CD3+ or CD66+ singlets were CD19
#' bright, the 99.5th percentile rose from 2.0 (99th) to 3.2, and 88% of the
#' events above it were reference cells, which leaves almost no B cell. So
#' the raised cut is `accepted` only when the events above it hold a smaller
#' share of reference cells than the events above the current cut: a cut in
#' the negatives' tail makes the positives purer, a cut in the conjugates
#' makes them less pure.
#'
#' A smaller share alone is not enough. In an open whole-blood data set 4-9%
#' of the CD66+ reference cells sat on the CD3+ T-cell mode (conjugates, or T
#' cells with some CD66 background), so the 99.5th percentile (about 5) lay
#' inside the T cells in every batch. The share above the cut fell only from
#' 19% to 18%, and the T cells fell from 22% to 1.5% of the cells. The events
#' between the two cuts are a mixture of negatives and positives. Their share
#' of reference cells sits between the share among the negatives (events below
#' the current cut) and the share among the positives (events above the raised
#' cut), and its position estimates the fraction of negatives in that band:
#' `(band - above) / (below - above)`. The raise is accepted only when that
#' fraction is at least one half, i.e. it moves more negatives out of the
#' positive population than positives out of it (the cut with fewest
#' misclassified events, with both errors weighed the same). Where the
#' negatives hold no larger share of reference cells than the events above the
#' raised cut, the mixture cannot be read, and the raise is accepted only when
#' the band is richer in reference cells than both sides (the reference's own
#' tail); `negative_frac_band` is then 1.
#' @param m the marker.
#' @param x matrix of the parent's events, on the analysis scale, with a
#'   column for `m` and for each excluding marker.
#' @param thr named cuts of this sample.
#' @param spec resolved specification.
#' @param q quantile of the reference. Default 0.995; see above.
#' @param min_events fewest reference events. Default 500, the fewest values
#'   [density_valley()] places a cut on (see there for the open-data retest).
#'   On the 53 open mass cuts above, the 99.5th percentile of 500 reference
#'   events changed the positive share by a median 3.4%, against 2.9% with
#'   all of them.
#' @param current the sample's own cut, or NULL (then `accepted` is TRUE).
#' @return NULL, or list(threshold, n, from, ref_share_current,
#'   ref_share_raised, ref_share_below, ref_share_band, negative_frac_band,
#'   accepted): `from` the excluding markers; the shares are the fraction of
#'   reference cells among the events above each cut, below the current cut
#'   and between the two cuts; `negative_frac_band` the estimated fraction of
#'   negatives among the events between the cuts.
#' @keywords internal
negative_reference_cut <- function(
    m,
    x,
    thr,
    spec,
    q = 0.995,
    min_events = 500L,
    current = NULL
) {
    r <- negative_reference_cells(m, x, thr, spec)
    if (is.null(r)) {
        return(NULL)
    }
    ok <- is.finite(x[, m])
    v <- x[r$ref & ok, m]
    if (length(v) < min_events) {
        return(NULL)
    }
    cut <- as.numeric(stats::quantile(v, q, names = FALSE))
    share <- function(z) {
        a <- ok & x[, m] > z
        if (!any(a)) NA_real_ else mean(r$ref[a])
    }
    out <- list(
        threshold = cut,
        n = length(v),
        from = r$from,
        ref_share_current = NA_real_,
        ref_share_raised = NA_real_,
        ref_share_below = NA_real_,
        ref_share_band = NA_real_,
        negative_frac_band = NA_real_,
        accepted = TRUE
    )
    if (!is.null(current) && is.finite(current)) {
        out$ref_share_current <- share(current)
        out$ref_share_raised <- share(cut)
        below <- ok & x[, m] <= current
        band <- ok & x[, m] > current & x[, m] <= cut
        if (any(below)) {
            out$ref_share_below <- mean(r$ref[below])
        }
        if (any(band)) {
            out$ref_share_band <- mean(r$ref[band])
        }
        sb <- out$ref_share_below
        sa <- out$ref_share_raised
        sd <- out$ref_share_band
        if (is.finite(sb) && is.finite(sa) && is.finite(sd) && sb > sa) {
            out$negative_frac_band <- min(1, max(0, (sd - sa) / (sb - sa)))
        }
        # Where the negatives hold no larger share of reference cells than the
        # events above the raised cut, the mixture cannot be read; a band richer
        # in reference cells than both sides is then the reference's own tail.
        band_is_tail <- is.finite(sb) &&
            is.finite(sa) &&
            is.finite(sd) &&
            sb <= sa &&
            sd > sa
        if (band_is_tail) {
            out$negative_frac_band <- 1
        }
        out$accepted <- is.finite(out$ref_share_current) &&
            is.finite(sa) &&
            sa < out$ref_share_current &&
            is.finite(out$negative_frac_band) &&
            out$negative_frac_band >= 0.5
    }
    out
}

#' Cells the configuration places outside every population positive for a marker
#'
#' When every population defined with `m: above` (at the scope of all cells)
#' requires CD3 `below`, CD3+ cells are negative for `m`. Used by
#' [negative_reference_cut()] and [valley_by_reference()].
#' @param m the marker.
#' @param x matrix of the parent's events, on the analysis scale.
#' @param thr named cuts of this sample.
#' @param spec resolved specification.
#' @return NULL, or list(ref, from): a logical vector over the rows of `x` and
#'   the excluding markers.
#' @keywords internal
negative_reference_cells <- function(m, x, thr, spec) {
    cs <- attr(spec, "cut_scope") %||% list()
    ps <- Filter(
        function(P) {
            identical(spec[[P]][[m]], "above") &&
                is.na(cs[[P]][[m]] %||% NA_character_)
        },
        names(spec)
    )
    if (!length(ps)) {
        return(NULL)
    }
    ex <- Reduce(
        intersect,
        lapply(ps, function(P) {
            d <- spec[[P]]
            names(d)[vapply(
                names(d),
                function(k) {
                    identical(d[[k]], "below") &&
                        is.na(cs[[P]][[k]] %||% NA_character_)
                },
                logical(1)
            )]
        })
    )
    ex <- setdiff(ex[!is_derived_key(ex)], m)
    ex <- ex[ex %in% colnames(x) & ex %in% names(thr)]
    ex <- ex[is.finite(unlist(thr[ex]))]
    if (!length(ex) || !m %in% colnames(x)) {
        return(NULL)
    }
    list(
        ref = Reduce(
            `|`,
            lapply(ex, function(k) is.finite(x[, k]) & x[, k] > thr[[k]])
        ),
        from = ex
    )
}

#' Choose between the lowest and the deepest density minimum
#'
#' A marker with a negative, an intermediate and a bright mode has two minima,
#' and the intermediate cells may belong to either side. On an open mass
#' cytometry data set of whole blood, CD66 had three modes in one donor: the
#' intermediate cells (asinh 1 to 2.3) were half CD3+ T cells with low CD11b,
#' so they were negatives with a raised background and the upper minimum was
#' right; the lower one called 45% of the cells granulocytes instead of 35%.
#' The data decide: cells positive for a marker that the configuration
#' excludes from every population positive for `m` (see
#' [negative_reference_cells()]) are negative for `m`. If they lie above the
#' lower minimum at least as often as the other cells do, that minimum is
#' inside the negative population and the deepest one is taken. Without
#' enough reference cells the deepest minimum is kept, as for any cut.
#' @param m the marker.
#' @param x matrix of the parent's events, on the analysis scale.
#' @param thr named cuts of this sample.
#' @param spec resolved specification.
#' @param low,deep the lowest and the deepest density minimum.
#' @param min_events fewest events among the reference cells and among the
#'   others. Default 500.
#' @return list(choice ("lowest" or "deepest"), threshold, n_reference,
#'   ref_above_low, other_above_low, ref_above_deep, other_above_deep, from);
#'   the shares are NA without a reference.
#' @keywords internal
valley_by_reference <- function(m, x, thr, spec, low, deep, min_events = 500L) {
    r <- negative_reference_cells(m, x, thr, spec)
    v <- if (m %in% colnames(x)) x[, m] else numeric(0)
    ok <- is.finite(v)
    out <- list(
        choice = "deepest",
        threshold = deep,
        n_reference = 0L,
        ref_above_low = NA_real_,
        other_above_low = NA_real_,
        ref_above_deep = NA_real_,
        other_above_deep = NA_real_,
        from = if (is.null(r)) character(0) else r$from
    )
    if (is.null(r)) {
        return(out)
    }
    ref <- r$ref & ok
    oth <- !r$ref & ok
    out$n_reference <- sum(ref)
    if (sum(ref) < min_events || sum(oth) < min_events) {
        return(out)
    }
    out$ref_above_low <- mean(v[ref] > low)
    out$other_above_low <- mean(v[oth] > low)
    out$ref_above_deep <- mean(v[ref] > deep)
    out$other_above_deep <- mean(v[oth] > deep)
    if (out$ref_above_low < out$other_above_low) {
        out$choice <- "lowest"
        out$threshold <- low
    }
    out
}

#' Share of reference cells among the events above each cut
#'
#' The reference cells are those the configuration excludes from every
#' population positive for `m` ([negative_reference_cells()]). A cut that
#' separates the marker's own positives leaves few of them above it; a cut
#' between the negatives and a bright population of excluded cells leaves
#' mostly them. On an open whole-blood mass cytometry file a weak bright CD16
#' mode at asinh 4-5 was CD66+ neutrophils; the minimum below it (3.86) left
#' 0.02% CD16+ NK cells where the other files had about 1%.
#' @param m the marker.
#' @param x matrix of the parent's events, on the analysis scale.
#' @param thr named cuts of this sample.
#' @param spec resolved specification.
#' @param cuts numeric vector of cuts.
#' @param min_events fewest reference events. Default 500.
#' @return numeric vector, one share per cut (NA where no event is above), or
#'   NULL without a reference.
#' @keywords internal
reference_share_above <- function(m, x, thr, spec, cuts, min_events = 500L) {
    r <- negative_reference_cells(m, x, thr, spec)
    if (is.null(r)) {
        return(NULL)
    }
    ok <- is.finite(x[, m])
    if (sum(r$ref & ok) < min_events) {
        return(NULL)
    }
    vapply(
        cuts,
        function(z) {
            a <- ok & x[, m] > z
            if (!any(a)) NA_real_ else mean(r$ref[a])
        },
        numeric(1)
    )
}

#' A density minimum below a weak bright population
#'
#' [density_valley()] counts a mode only above 2% of the tallest one's height.
#' A rare bright population beside a broad shoulder of the negatives is then
#' no peak, and the tail gate that follows lands in the shoulder: on an open
#' spectral data set CD41 had a flat bright population from 3 to 7 at 0.5% of
#' the negative mode's height, the tail gate (0.6-1.2) cut into the shoulder,
#' and megakaryocytes came out 10 to 30 times the authors' counts. This
#' searches again with modes down to 0.5% of the tallest, and accepts the
#' minimum only when the events above it are a population: at least
#' `min_upper` of all events, reaching at least `min_extent` units above the
#' minimum (their 90th percentile), so a ripple at the end of the negative
#' tail does not qualify. The noise test of [density_valley()] still applies.
#' The three limits were set on that case: the authors' megakaryocyte counts
#' are 0.3-1.0% of events, above `min_upper`, and the plateau reaches 4 units
#' above its minimum. Unchanged, they also placed the CD25 cut in an open
#' mouse spleen at 2.92, giving 8.8% CD25+ CD127- cells among CD4 T cells
#' where an ordinary minimum in lymph node of the same panel gave 10.3%.
#' @param x values on the analysis scale.
#' @param floor,prefer,min_rel_depth as [density_valley()].
#' @param peak_frac smallest mode height, relative to the tallest.
#'   Default 0.005.
#' @param min_upper smallest share of events above the minimum. Default 0.002.
#' @param min_extent smallest reach of the upper population above the minimum,
#'   in units of the analysis scale. Default 1.5.
#' @return the cut, or `NA_real_`.
#' @keywords internal
low_peak_valley <- function(
    x,
    floor = -Inf,
    prefer = "deepest",
    min_rel_depth = 0.30,
    peak_frac = 0.005,
    min_upper = 0.002,
    min_extent = 1.5
) {
    x <- x[is.finite(x)]
    if (length(x) < 500L) {
        return(NA_real_)
    }
    v <- density_valley(
        x,
        floor = floor,
        prefer = prefer,
        min_rel_depth = min_rel_depth,
        peak_frac = peak_frac
    )
    if (!is.finite(v)) {
        return(NA_real_)
    }
    up <- x[x > v]
    if (length(up) < min_upper * length(x)) {
        return(NA_real_)
    }
    if (as.numeric(stats::quantile(up, 0.9, names = FALSE)) - v < min_extent) {
        return(NA_real_)
    }
    v
}
