# Spillover spreading
#
# Compensation and unmixing subtract the expected contribution of a fluorochrome
# to another detector. The subtraction is right on average, but the counting
# noise of that contribution stays. A channel that receives spillover from a
# bright neighbour therefore has a negative population that is correctly centred
# and too wide. Two modes can merge, and `resolve_threshold()` then finds no
# minimum. This table shows which markers are affected; the remedy is a change
# of the panel. On spectral instruments spreading limits the size of a panel
# more than the number of detectors (Mage et al. 2026, Cytometry A 109:436).
#
# The published spillover spreading matrix (SSM) is computed from single-stain
# controls. From stained samples only its effect can be measured: for each
# ordered pair of markers, the spread of the receiver's negative population is
# compared between cells negative and cells positive for the source. Using only
# the negatives of the receiver separates spreading from co-expression, which
# changes the positive cells.
#
# The result is a ranking of the pairs in this panel and not an SSM value. With
# --single-stains the published SSM is computed (spillover_spreading_matrix()).
# Source-positive cells are often another cell type with its own
# autofluorescence, so a part of the difference can come from the cell type.
#
# Errors of compensation and unmixing. Compensation is right when the median of
# the receiver does not change with the brightness of the source (Roederer
# 2001). `trend_rho` is the rank correlation between source and receiver among
# cells positive for the source and negative for the receiver. Cells negative
# for both are not used, because autofluorescence differs between cell types
# there (Roederer et al. 2016). A rank correlation does not depend on the
# transform. CompensAID (Olsman et al. 2026) screens stained samples with a
# validated rule: it divides the source-positive population of each pair into
# segments and flags the pair when the Secondary Stain Index of the last one is
# below -1.

#' Spreading received by each marker from each other marker
#'
#' @param tmat transformed marker matrix for one sample
#' @param thr named threshold vector for the same markers
#' @param parent logical mask of the cells to use, normally the parent gate
#' @param min_cells smallest group of cells that can support a spread estimate
#' @return a data.frame with one row per ordered (source, receiver) pair, or
#'   NULL
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' p <- x$pops$S01
#' head(spreading_pairs(p$tmat, p$thresholds, x$gates$S01$masks$cd45_pos))
#' @export
spreading_pairs <- function(tmat, thr, parent = NULL, min_cells = 200L) {
    if (is.null(tmat) || !ncol(tmat)) {
        return(NULL)
    }
    mk <- intersect(colnames(tmat), names(thr))
    mk <- mk[is.finite(thr[mk])]
    if (length(mk) < 2L) {
        return(NULL)
    }
    if (is.null(parent)) {
        parent <- rep(TRUE, nrow(tmat))
    }
    if (sum(parent) < min_cells * 2L) {
        return(NULL)
    }

    rows <- list()
    for (rec in mk) {
        yv <- tmat[, rec]
        # The receiver's own negative population, which is the distribution
        # whose width spreading inflates. Positive cells are excluded because a
        # real signal there is biology, not optics.
        neg <- parent & is.finite(yv) & yv < thr[[rec]]
        if (sum(neg) < min_cells * 2L) {
            next
        }
        for (src in setdiff(mk, rec)) {
            xv <- tmat[, src]
            lo <- neg & is.finite(xv) & xv < thr[[src]]
            hi <- neg & is.finite(xv) & xv >= thr[[src]]
            if (sum(lo) < min_cells || sum(hi) < min_cells) {
                next
            }
            s_lo <- stats::mad(yv[lo], na.rm = TRUE)
            s_hi <- stats::mad(yv[hi], na.rm = TRUE)
            if (!is.finite(s_lo) || !is.finite(s_hi) || s_lo <= 0) {
                next
            }
            ih <- which(hi)
            if (length(ih) > 5000L) {
                ih <- ih[unique(round(seq(1, length(ih), length.out = 5000L)))]
            }
            rho <- suppressWarnings(stats::cor(
                xv[ih],
                yv[ih],
                method = "spearman"
            ))
            # The receiver's width at a given source level: deviations from the
            # median of its source decile. A trend widens the marginal spread
            # above and leaves this one alone, so it separates spreading from a
            # compensation error that the marginal width cannot.
            dec <- findInterval(
                xv[ih],
                stats::quantile(xv[ih], seq(0.1, 0.9, 0.1))
            )
            s_cond <- stats::mad(
                yv[ih] - stats::ave(yv[ih], dec, FUN = stats::median)
            )
            rows[[length(rows) + 1L]] <- data.frame(
                source = src,
                receiver = rec,
                n_source_neg = sum(lo),
                n_source_pos = sum(hi),
                spread_source_neg = round(s_lo, 4),
                spread_source_pos = round(s_hi, 4),
                spreading = round(s_hi - s_lo, 4),
                spreading_ratio = round(s_hi / s_lo, 3),
                spreading_ratio_given_source = round(s_cond / s_lo, 3),
                trend_rho = round(rho, 3),
                stringsAsFactors = FALSE
            )
        }
    }
    if (!length(rows)) {
        return(NULL)
    }
    do.call(rbind, rows)
}

#' Spillover spreading across a cohort
#'
#' Aggregates [spreading_pairs()] over the samples and adds how the threshold of
#' each receiving marker was obtained. A marker that receives much spreading and
#' whose cut fell back to a quantile may be resolved better by a change of the
#' panel.
#'
#' @param pops per-sample scoring results, carrying `tmat` and `thresholds`
#' @param gates per-sample gate objects
#' @param thr_all the thresholds table, used for the fallback rate per marker
#' @param panel_of named character vector mapping sample to panel
#' @param exclude sample ids kept out: declared controls and staining-QC
#'   failures, which are not samples of the cohort.
#' @param max_samples cap on samples contributing, since the ranking stabilises
#'   long before every sample is used
#' @param flag_ratio spreading ratio at or above which a pair is called
#'   substantial
#' @param trend_flag absolute rank correlation at or above which a pair is
#'   flagged as a possible compensation or unmixing error. Default 0.3, a
#'   conventional moderate correlation, not a validated cut. A negative trend
#'   on a pair whose receiver is `flag_ratio` times wider at a given source
#'   level is reported as `trend_unresolved` instead, since truncation at the
#'   receiver's cut produces one from spreading alone.
#' @return list(pairs, receivers), each a data.frame, or NULL
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' r <- run_spreading_report(x$pops, x$gates, x$thresholds, x$panel_of)
#' r$receivers
#' @export
run_spreading_report <- function(
    pops,
    gates,
    thr_all = NULL,
    panel_of = NULL,
    max_samples = 8L,
    flag_ratio = 1.25,
    trend_flag = 0.3,
    exclude = character(0)
) {
    if (is.null(pops) || !length(pops)) {
        return(NULL)
    }
    # The cohort's samples only, as every other cohort-wide estimate: a declared
    # control or a staining-QC failure is not one of the cohort. Evenly spaced
    # rather than the first few, which were whichever files sorted first.
    sids <- setdiff(names(pops), exclude)
    if (!length(sids)) {
        sids <- names(pops)
    }
    if (length(sids) > max_samples) {
        sids <- sids[unique(round(seq(
            1,
            length(sids),
            length.out = max_samples
        )))]
    }

    rows <- list()
    for (s in sids) {
        P <- pops[[s]]
        g <- gates[[s]]
        if (is.null(P$tmat) || is.null(P$thresholds) || is.null(g)) {
            next
        }
        r <- tryCatch(
            spreading_pairs(P$tmat, P$thresholds, g$masks$cd45_pos),
            error = function(e) NULL
        )
        if (is.null(r)) {
            next
        }
        r$sample_id <- s
        r$panel <- panel_of[[s]] %||% NA_character_
        rows[[length(rows) + 1L]] <- r
    }
    if (!length(rows)) {
        return(NULL)
    }
    pairs <- do.call(rbind, rows)

    key <- paste(pairs$panel, pairs$source, pairs$receiver, sep = "\r")
    agg <- do.call(
        rbind,
        lapply(split(pairs, key), function(d) {
            data.frame(
                panel = d$panel[1],
                source = d$source[1],
                receiver = d$receiver[1],
                n_samples = nrow(d),
                median_spreading = round(
                    stats::median(d$spreading, na.rm = TRUE),
                    4
                ),
                median_ratio = round(
                    stats::median(d$spreading_ratio, na.rm = TRUE),
                    3
                ),
                median_ratio_given_source = round(
                    stats::median(d$spreading_ratio_given_source, na.rm = TRUE),
                    3
                ),
                median_trend_rho = round(
                    stats::median(d$trend_rho, na.rm = TRUE),
                    3
                ),
                stringsAsFactors = FALSE
            )
        })
    )
    rownames(agg) <- NULL
    agg$substantial <- is.finite(agg$median_ratio) &
        agg$median_ratio >= flag_ratio
    # A moderate rank correlation (Cohen's 0.3) in the median sample points to
    # the NxN plot of that pair. It is a screen and not a verdict.
    #
    # Spreading alone makes the trend negative. It is read among cells below the
    # cut of the receiver, and brighter source cells have a wider receiver
    # distribution and lose more of its upper half to that cut. A negative trend
    # on a pair whose receiver is much wider at a given source level can
    # therefore not be told from overcompensation (`trend_unresolved`). A
    # positive trend is still flagged. The width at a given source level decides
    # and not `substantial`, because a trend itself widens the marginal spread.
    # Single-stain controls (`--single-stains`) can decide such a pair.
    trend <- is.finite(agg$median_trend_rho) &
        abs(agg$median_trend_rho) >= trend_flag
    agg$trend_unresolved <- trend &
        agg$median_trend_rho < 0 &
        is.finite(agg$median_ratio_given_source) &
        agg$median_ratio_given_source >= flag_ratio
    agg$possible_subtraction_error <- trend & !agg$trend_unresolved
    agg <- agg[
        order(-replace(agg$median_ratio, !is.finite(agg$median_ratio), -1)),
    ]

    # Per receiver: how much it takes in total, from whom, and whether its own
    # threshold is one this package could not resolve.
    rkey <- paste(agg$panel, agg$receiver, sep = "\r")
    rec <- do.call(
        rbind,
        lapply(split(agg, rkey), function(d) {
            w <- d[
                which.max(replace(
                    d$median_ratio,
                    !is.finite(d$median_ratio),
                    -1
                )),
            ]
            data.frame(
                panel = d$panel[1],
                receiver = d$receiver[1],
                n_sources = nrow(d),
                worst_source = w$source,
                worst_ratio = w$median_ratio,
                total_spreading = round(
                    sum(pmax(d$median_spreading, 0), na.rm = TRUE),
                    4
                ),
                n_substantial_sources = sum(d$substantial, na.rm = TRUE),
                n_trend_flags = sum(d$possible_subtraction_error, na.rm = TRUE),
                n_trend_unresolved = sum(d$trend_unresolved, na.rm = TRUE),
                stringsAsFactors = FALSE
            )
        })
    )
    rownames(rec) <- NULL

    rec$fallback_rate <- NA_real_
    if (!is.null(thr_all) && nrow(thr_all) && "source" %in% names(thr_all)) {
        thr_all <- thr_all[!thr_all$sample_id %in% exclude, , drop = FALSE]
        fb <- do.call(
            rbind,
            lapply(
                split(
                    thr_all,
                    paste(thr_all$panel, thr_all$marker, sep = "\r")
                ),
                function(d) {
                    data.frame(
                        panel = d$panel[1],
                        receiver = d$marker[1],
                        fallback_rate = mean(
                            no_minimum(d$source),
                            na.rm = TRUE
                        ),
                        stringsAsFactors = FALSE
                    )
                }
            )
        )
        k <- match(
            paste(rec$panel, rec$receiver, sep = "\r"),
            paste(fb$panel, fb$receiver, sep = "\r")
        )
        rec$fallback_rate <- round(fb$fallback_rate[k], 3)
    }
    # Markers whose cut was not resolved and that receive substantial spreading,
    # which probably explains it.
    rec$verdict <- ifelse(
        is.finite(rec$fallback_rate) &
            rec$fallback_rate > 0.5 &
            rec$n_substantial_sources > 0,
        "unresolved and heavily spread: a panel design problem, not a gating one",
        ifelse(
            rec$n_substantial_sources > 0,
            "receives substantial spreading",
            "no substantial spreading detected"
        )
    )
    rec <- rec[order(-rec$total_spreading), ]

    list(pairs = agg, receivers = rec)
}

#' Negatives matched to the positives on scatter
#'
#' For each positive event, its `k` nearest negative events in log10 FSC-A x
#' log10 SSC-A, with repetition, as in spectracle and AutoSpectral. The positive
#' cells of a control are often another cell type than its negatives, with a
#' different autofluorescence. Matching on scatter reduces that difference.
#'
#' @param fp,sp FSC-A and SSC-A of the positives (linear)
#' @param fn,sn FSC-A and SSC-A of the negatives (linear)
#' @param k neighbours per positive
#' @param max_pos,max_neg evenly spaced caps on the events compared
#' @return integer indices into the negatives, or NULL when scatter is unusable
#' @keywords internal
scatter_matched_negatives <- function(
    fp,
    sp,
    fn,
    sn,
    k = 5L,
    max_pos = 2000L,
    max_neg = 20000L
) {
    okp <- which(is.finite(fp) & is.finite(sp) & fp > 0 & sp > 0)
    okn <- which(is.finite(fn) & is.finite(sn) & fn > 0 & sn > 0)
    if (length(okp) < 10L || length(okn) < k) {
        return(NULL)
    }
    even <- function(i, m) {
        if (length(i) > m) {
            i[unique(round(seq(1, length(i), length.out = m)))]
        } else {
            i
        }
    }
    okp <- even(okp, max_pos)
    okn <- even(okn, max_neg)
    P <- cbind(log10(fp[okp]), log10(sp[okp]))
    N <- cbind(log10(fn[okn]), log10(sn[okn]))
    out <- integer(0)
    for (ch in split(seq_len(nrow(P)), ceiling(seq_len(nrow(P)) / 200L))) {
        d2 <- outer(P[ch, 1], N[, 1], "-")^2 + outer(P[ch, 2], N[, 2], "-")^2
        nn <- apply(d2, 1L, function(r) order(r)[seq_len(min(k, length(r)))])
        out <- c(out, okn[as.vector(nn)])
    }
    out
}

#' Spillover spreading matrix from single-stain controls
#'
#' The published measure (Nguyen et al. 2013). The control of fluorochrome i is
#' split into its positive population P and negative population N on its primary
#' detector. The spreading coefficient into detector j is
#'
#'     SS_ij = sqrt(max(0, sigma(P, j)^2 - sigma(N, j)^2)) / sqrt(F(P, i) - F(N, i))
#'
#' where sigma is the robust standard deviation (84.13th minus 50th percentile)
#' of the compensated values and F the median. Dividing by the square root of
#' the intensity difference removes the brightness of the control, so the
#' coefficient describes the pair of fluorochrome and detector on this
#' instrument and can be compared with published values and between panels.
#'
#' The primary detector of a control is the one where it is brightest: the
#' highest 99th percentile, less the 99th percentile of the unstained control on
#' that detector when one is given. The positive and negative populations are
#' divided at the density minimum on that detector, on an arcsinh scale with
#' cofactor 150, or at the median where there is no minimum.
#'
#' The controls are checked as in GateLab (`spilloverEstimate.ts`):
#'
#' * refused with "no signal" when the positives are not above the negatives on
#'   the control's own detector;
#' * refused with "saturated" when the median of the positives is at 99% of the
#'   range of the detector or above; more than 1% of the positives there gives a
#'   warning;
#' * a warning when the median of another detector rises more than that of the
#'   primary one (`spill_scatter_matched` > 1, or `spill` where no match was
#'   made).
#'
#' `spill` is the median spillover coefficient and `spill_se` its standard
#' error, from 1.2533 robust SD / sqrt(n) for each median (GateLab).
#' `ss_scatter_matched` and `spill_scatter_matched` repeat both with negatives
#' matched to the positives on scatter ([scatter_matched_negatives()]). With an
#' unstained control, `secondary_spill` and `secondary_ssi` follow
#' AutoSpectral's calculate.ssi(): the 500 brightest positives above the
#' unstained 99th percentile on the primary detector against 500 unstained
#' events, SSI = delta median / (2 x MAD of the unstained).
#'
#' @param stains named list of reads from [read_fcs_resolved()], compensated.
#' @param min_events fewest events each of P and N must hold. Default 200.
#' @param unstained name, in `stains`, of an unstained control, or NULL. It is
#'   not itself a row.
#' @param core_reference the samples' median log10 scatter-core area
#'   ([scatter_core_table()]); a control ten times tighter is called bead-like.
#' @param k scatter neighbours per positive; 0 skips the matching.
#' @return data.frame, one row per used control and receiving detector:
#'   `control`, `source_detector`, `receiver_detector`, `n_positive`,
#'   `n_negative`, `delta_median`, `spread_positive`, `spread_negative`, `ss`,
#'   `ss_scatter_matched`, `spill`, `spill_se`, `spill_scatter_matched`,
#'   `secondary_spill`, `secondary_ssi`; attribute `controls` holds one row per
#'   control with its status, reason, warnings and particle type. NULL when no
#'   control was read.
#' @examples
#' set.seed(1)
#' control <- function(dye, file) {
#'     bright <- ifelse(runif(2000) < 0.5, 20000, 0) * exp(rnorm(2000, 0, 0.3))
#'     ex <- cbind(
#'         rnorm(2000, 9e4, 5e3),
#'         rnorm(2000, 3e4, 3e3),
#'         rnorm(2000, 0, 50),
#'         rnorm(2000, 0, 50)
#'     )
#'     ex[, 2 + dye] <- ex[, 2 + dye] + bright
#'     # the other detector receives spreading, but no spillover
#'     ex[, 5 - dye] <- ex[, 5 - dye] + rnorm(2000, 0, sqrt(bright))
#'     colnames(ex) <- c("FSC-A", "SSC-A", "FITC-A", "PE-A")
#'     flowCore::write.FCS(flowCore::flowFrame(ex), file)
#' }
#' dir <- tempfile("controls")
#' dir.create(dir)
#' files <- file.path(dir, c("FITC.fcs", "PE.fcs"))
#' for (i in 1:2) {
#'     suppressWarnings(control(i, files[i]))
#' }
#' stains <- lapply(files, read_fcs_resolved)
#' names(stains) <- basename(files)
#' m <- spillover_spreading_matrix(stains)
#' m[, c("source_detector", "receiver_detector", "ss", "spill")]
#' @export
spillover_spreading_matrix <- function(
    stains,
    min_events = 200L,
    unstained = NULL,
    core_reference = NA_real_,
    k = 5L
) {
    rsd <- function(x) {
        as.numeric(
            stats::quantile(x, 0.8413, na.rm = TRUE) -
                stats::median(x, na.rm = TRUE)
        )
    }
    se_med <- function(x) {
        1.2533 * stats::mad(x, na.rm = TRUE) / sqrt(sum(is.finite(x)))
    }
    un <- if (!is.null(unstained) && unstained %in% names(stains)) {
        stains[[unstained]]
    } else {
        NULL
    }
    rows <- list()
    ctl <- list()
    for (nm in setdiff(names(stains), unstained)) {
        rd <- stains[[nm]]
        ex <- rd$exprs
        mc <- rd$marker_cols
        if (is.null(ex) || length(mc) < 2L) {
            next
        }
        det <- rd$channel_names[unname(mc)] %||% names(mc)
        # The fluorochrome's own detector is where it is brightest: spillover
        # into any other detector is a fraction of the primary signal. On raw
        # spectral detectors the brightest autofluorescent cells outshine a dim
        # stain (OMIP-069: CD25 PE-Fire 700, NKG2C PE, PD-1 BV785 and CD314
        # BUV615 on PBMC all peaked in UV7, the autofluorescence peak), so with
        # an unstained control the score is the rise above it, in which
        # autofluorescence cancels.
        q99 <- function(v) stats::quantile(v, 0.99, na.rm = TRUE, names = FALSE)
        score <- vapply(unname(mc), function(j) q99(ex[, j]), numeric(1))
        if (!is.null(un)) {
            base <- vapply(
                det,
                function(dn) {
                    uj <- match(dn, un$channel_names)
                    if (is.na(uj)) NA_real_ else q99(un$exprs[, uj])
                },
                numeric(1)
            )
            if (all(is.finite(base))) score <- score - base
        }
        # An extracted autofluorescence channel is never a stain's own detector.
        af_ch <- is_autofluorescence_channel(sub("[-.]?[AH]$", "", det)) |
            is_autofluorescence_channel(names(mc))
        if (any(af_ch) && !all(af_ch)) {
            score[af_ch] <- -Inf
        }
        pj <- unname(mc)[which.max(score)]
        pdet <- det[match(pj, unname(mc))]
        x <- ex[, pj]
        v <- density_valley(asinh(x / 150))
        cut <- if (is.finite(v)) {
            150 * sinh(v)
        } else {
            stats::median(x, na.rm = TRUE)
        }
        P <- is.finite(x) & x > cut
        N <- is.finite(x) & x <= cut
        sc <- rd$scatter_cols
        has_sc <- all(c("FSC-A", "SSC-A") %in% names(sc))
        core <- if (has_sc) {
            scatter_core_area(ex[, sc[["FSC-A"]]], ex[, sc[["SSC-A"]]])
        } else {
            NA_real_
        }
        top <- rd$channel_range[[pdet]] %||% NA_real_
        c_row <- data.frame(
            control = nm,
            source_detector = pdet,
            n_positive = sum(P),
            n_negative = sum(N),
            positive_median = NA_real_,
            detector_top = top,
            fraction_at_top = NA_real_,
            log10_core_area = round(core, 3),
            particle = if (!is.finite(core) || !is.finite(core_reference)) {
                NA_character_
            } else if (core < core_reference - 1) {
                "bead-like"
            } else {
                "cell-like"
            },
            status = "used",
            reason = "",
            warnings = "",
            stringsAsFactors = FALSE
        )
        refuse <- function(why) {
            c_row$status <- "refused"
            c_row$reason <- why
            c_row
        }
        if (sum(P) < min_events || sum(N) < min_events) {
            ctl[[nm]] <- refuse(sprintf(
                "fewer than %d positive or negative events",
                min_events
            ))
            next
        }
        dF <- stats::median(x[P]) - stats::median(x[N])
        c_row$positive_median <- signif(stats::median(x[P]), 6)
        if (!is.finite(dF) || dF <= 0) {
            ctl[[nm]] <- refuse(
                "no signal: positives not above negatives on its own detector"
            )
            next
        }
        warn <- character(0)
        if (is.finite(top) && top > 0) {
            c_row$fraction_at_top <- round(mean(x[P] >= 0.99 * top), 4)
            if (stats::median(x[P]) >= 0.99 * top) {
                ctl[[nm]] <- refuse(
                    "saturated: the positive median is at the top of the detector's range"
                )
                next
            }
            if (c_row$fraction_at_top > 0.01) {
                warn <- c(
                    warn,
                    sprintf(
                        "%.1f%% of positives at the top of the range",
                        100 * c_row$fraction_at_top
                    )
                )
            }
        }
        Nm <- if (k > 0L && has_sc) {
            which(N)[
                scatter_matched_negatives(
                    ex[P, sc[["FSC-A"]]],
                    ex[P, sc[["SSC-A"]]],
                    ex[N, sc[["FSC-A"]]],
                    ex[N, sc[["SSC-A"]]],
                    k = k
                ) %||%
                    integer(0)
            ]
        } else {
            integer(0)
        }
        dFm <- if (length(Nm)) {
            stats::median(x[P]) - stats::median(x[Nm])
        } else {
            NA_real_
        }
        # AutoSpectral's secondary spill and SSI against the unstained control
        sec <- NULL
        if (!is.null(un) && pdet %in% un$channel_names) {
            uj <- match(pdet, un$channel_names)
            thr_u <- stats::quantile(
                un$exprs[, uj],
                0.99,
                na.rm = TRUE,
                names = FALSE
            )
            pos <- which(is.finite(x) & x > thr_u)
            if (length(pos) > 500L) {
                pos <- pos[order(x[pos], decreasing = TRUE)[seq_len(500L)]]
            }
            ui <- seq_len(nrow(un$exprs))
            if (length(ui) > 500L) {
                ui <- withr::with_seed(42, sample(ui, 500L))
            }
            if (length(pos) >= 10L) {
                sec <- list(
                    pos = pos,
                    ui = ui,
                    own = stats::median(x[pos]) -
                        stats::median(un$exprs[ui, uj])
                )
            } else {
                warn <- c(
                    warn,
                    "fewer than 10 events above the unstained 99th percentile"
                )
            }
        }
        sp_i <- se_med(x[P])
        sn_i <- se_med(x[N])
        above_one <- character(0)
        for (kk in seq_along(mc)) {
            j <- unname(mc)[kk]
            if (j == pj) {
                next
            }
            sP <- rsd(ex[P, j])
            sN <- rsd(ex[N, j])
            dj <- stats::median(ex[P, j]) - stats::median(ex[N, j])
            spill <- dj / dF
            spill_se <- sqrt(
                (se_med(ex[P, j])^2 + se_med(ex[N, j])^2) +
                    spill^2 * (sp_i^2 + sn_i^2)
            ) /
                dF
            # Judged on the matched coefficient where there is one: a positive
            # cell type with more autofluorescence than the negatives (dendritic
            # cells, monocytes) otherwise reads as brighter in the
            # autofluorescence detectors.
            ssm <- spm <- NA_real_
            if (length(Nm) && is.finite(dFm) && dFm > 0) {
                ssm <- sqrt(max(0, sP^2 - rsd(ex[Nm, j])^2)) / sqrt(dFm)
                spm <- (stats::median(ex[P, j]) - stats::median(ex[Nm, j])) /
                    dFm
            }
            s_chk <- if (is.finite(spm)) spm else spill
            if (is.finite(s_chk) && s_chk > 1) {
                above_one <- c(above_one, det[kk])
            }
            s_sp <- s_ssi <- NA_real_
            if (!is.null(sec) && det[kk] %in% un$channel_names) {
                uk <- match(det[kk], un$channel_names)
                dk <- stats::median(ex[sec$pos, j]) -
                    stats::median(un$exprs[sec$ui, uk])
                s_sp <- dk / sec$own
                s_ssi <- dk / (2 * stats::mad(un$exprs[sec$ui, uk]))
            }
            rows[[length(rows) + 1L]] <- data.frame(
                control = nm,
                source_detector = pdet,
                receiver_detector = det[kk],
                n_positive = sum(P),
                n_negative = sum(N),
                delta_median = round(dF, 2),
                spread_positive = round(sP, 3),
                spread_negative = round(sN, 3),
                ss = round(sqrt(max(0, sP^2 - sN^2)) / sqrt(dF), 4),
                ss_scatter_matched = round(ssm, 4),
                spill = signif(spill, 4),
                spill_se = signif(spill_se, 3),
                spill_scatter_matched = signif(spm, 4),
                secondary_spill = signif(s_sp, 4),
                secondary_ssi = round(s_ssi, 3),
                stringsAsFactors = FALSE
            )
        }
        if (length(above_one)) {
            warn <- c(
                warn,
                paste0(
                    "brighter in ",
                    paste(above_one, collapse = ", "),
                    " than on ",
                    pdet,
                    ": check which detector it was meant for"
                )
            )
        }
        # The primary is taken as the brightest detector, so a misassigned
        # control shows as a file name that names another one
        # (`PE-Cy7_control.fcs` brightest on PE). The longest detector name
        # found in the file name wins.
        hit <- detector_in_file_name(nm, det)
        if (!is.na(hit) && hit != match(pj, unname(mc))) {
            warn <- c(
                warn,
                paste0(
                    "the file name names ",
                    gsub(
                        "^[-._ ]+|[-._ ]+$",
                        "",
                        sub(
                            "[-.]?[AH]$",
                            "",
                            gsub(
                                "\\[|\\]",
                                "",
                                sub("^X(?=[.])", "", det[hit], perl = TRUE)
                            )
                        )
                    ),
                    " but the control is brightest on ",
                    pdet,
                    ": check which detector it was meant for"
                )
            )
        }
        c_row$warnings <- paste(warn, collapse = "; ")
        ctl[[nm]] <- c_row
    }
    if (!length(ctl)) {
        return(NULL)
    }
    out <- if (length(rows)) do.call(rbind, rows) else data.frame()
    ct <- do.call(rbind, ctl)
    rownames(ct) <- NULL
    attr(out, "controls") <- ct
    out
}
