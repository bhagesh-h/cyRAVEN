# Bead calibration to MESF or ERF units
#
# Intensities are in arbitrary units of the instrument. They can be compared
# within a run, and with `--baseline` on one instrument over time, but not
# between instruments.
#
# Calibration beads carry known amounts of a fluorophore, assigned in MESF
# (molecules of equivalent soluble fluorochrome) or ERF (equivalent reference
# fluorophores). A bead file from the instrument that measured the samples gives
# a map from channel units to these units (Wang et al. 2008, Cytometry A 73:279;
# Wang & Hoffman 2017, Curr Protoc Cytom 79:1.3.1).
#
# The response of a detector is linear in the number of fluorophores plus an
# offset (Wang et al. 2008), so the map is a straight line in linear units:
#
#     assigned_value = slope * channel_value + intercept
#
# It is fitted over the bead populations of the channel and reported with its R
# squared and residuals.
#
# The calibration does not correct spillover and does not make two panels
# comparable. It is optional because it changes the scale of every threshold and
# median.

#' Locate bead populations in one channel
#'
#' Bead sets are discrete populations, so the peaks of the density are the
#' populations. Peaks are returned in ascending order, which is the order
#' assigned-value tables conventionally use.
#'
#' @param x channel values for the bead file, in linear instrument units
#' @param n_expected how many populations the bead set has
#' @param bins,smooth density resolution and smoothing
#' @param min_frac smallest share of events a population must hold
#' @param min_sep_log10 minimum separation between two populations, in decades.
#'   Bead populations are narrow, so histogram noise readily splits one of them
#'   into two adjacent maxima; without a separation rule the split pair occupies
#'   two of the expected slots and the brightest real population is dropped.
#' @return numeric vector of peak locations, ascending, or NULL
#' @examples
#' set.seed(1)
#' beads <- unlist(lapply(c(200, 2000, 20000), function(m) {
#'     rnorm(500, m, m * 0.03)
#' }))
#' bead_peaks(beads, n_expected = 3)
#' @export
bead_peaks <- function(
    x,
    n_expected,
    bins = 256L,
    smooth = 5,
    min_frac = 0.005,
    min_sep_log10 = 0.15
) {
    x <- x[is.finite(x) & x > 0]
    if (length(x) < 500L) {
        return(NULL)
    }
    # Beads span decades, so peaks are found on a log scale where they are
    # comparably wide, then mapped back.
    lx <- log10(x)
    h <- graphics::hist(lx, breaks = bins, plot = FALSE)
    y <- h$counts
    if (smooth > 1) {
        y <- as.numeric(stats::filter(y, rep(1 / smooth, smooth), sides = 2))
    }
    y[!is.finite(y)] <- 0
    ctr <- h$mids
    tot <- sum(y)
    if (!is.finite(tot) || tot <= 0) {
        return(NULL)
    }

    # A local maximum that holds a meaningful share of the events.
    is_pk <- c(
        FALSE,
        y[-c(1, length(y))] > y[-c(length(y) - 1, length(y))] &
            y[-c(1, 2)] <= y[-c(1, length(y))],
        FALSE
    )
    pk <- which(is_pk & y >= min_frac * tot)
    if (!length(pk)) {
        return(NULL)
    }

    # Merge maxima closer together than one population is wide, tallest first,
    # so a split population contributes one peak rather than two.
    pk <- pk[order(-y[pk])]
    kept <- integer(0)
    for (i in pk) {
        if (!length(kept) || all(abs(ctr[i] - ctr[kept]) >= min_sep_log10)) {
            kept <- c(kept, i)
        }
    }

    # Then the n_expected tallest, restored to ascending order so they line up
    # with the assigned-value table.
    if (length(kept) > n_expected) {
        kept <- kept[seq_len(n_expected)]
    }
    10^sort(ctr[kept])
}

#' Fit a channel-units to assigned-units calibration from a bead acquisition
#'
#' Beads carry no antibody, so the channels of a bead file have detector names
#' (`FITC-A`) and not marker names (`CD3`). The table of assigned values may use
#' either. With `channel_names` supplied, a detector name is looked up there,
#' and the detector of each row is returned in `channel`, so that the fit is
#' applied to the samples by detector (`$PnN`, Spidlen et al. 2010).
#'
#' @param bead_exprs the bead file's expression matrix, linear units
#' @param channel_cols named integer vector, marker or channel name to column
#' @param assigned data.frame with a `marker` column and one column per bead
#'   population, or a long form carrying `marker`, `peak` and `value`
#' @param min_r2 fit quality below which a channel is reported as not calibrated
#' @param channel_names the bead file's `$PnN` values, as read, or NULL.
#' @return a data.frame, one row per channel
#' @examples
#' set.seed(1)
#' # five bead populations with known values, on a detector with gain 20
#' assigned <- c(100, 1000, 5000, 20000, 80000)
#' beads <- cbind(
#'     PE = unlist(lapply(assigned * 20, function(m) rnorm(400, m, m * 0.03)))
#' )
#' known <- data.frame(
#'     marker = "CD8",
#'     p1 = 100,
#'     p2 = 1000,
#'     p3 = 5000,
#'     p4 = 20000,
#'     p5 = 80000
#' )
#' fit_bead_calibration(beads, c(CD8 = 1L), known)
#' @export
fit_bead_calibration <- function(
    bead_exprs,
    channel_cols,
    assigned,
    min_r2 = 0.98,
    channel_names = NULL
) {
    if (is.null(bead_exprs) || is.null(assigned) || !nrow(assigned)) {
        return(NULL)
    }
    names(assigned) <- tolower(names(assigned))
    if (!"marker" %in% names(assigned)) {
        stop(
            "the assigned-value table needs a 'marker' column naming the ",
            "channel",
            call. = FALSE
        )
    }

    long <- if (all(c("peak", "value") %in% names(assigned))) {
        assigned[, c("marker", "peak", "value")]
    } else {
        vcols <- setdiff(names(assigned), "marker")
        do.call(
            rbind,
            lapply(seq_len(nrow(assigned)), function(i) {
                data.frame(
                    marker = assigned$marker[i],
                    peak = seq_along(vcols),
                    value = suppressWarnings(as.numeric(unlist(assigned[
                        i,
                        vcols
                    ]))),
                    stringsAsFactors = FALSE
                )
            })
        )
    }
    long <- long[is.finite(long$value), , drop = FALSE]
    if (!nrow(long)) {
        return(NULL)
    }

    rows <- list()
    for (mk in unique(long$marker)) {
        av <- sort(long$value[long$marker == mk])
        # `[[` on a named vector errors rather than returning NULL for an absent
        # name, and a marker the bead file does not carry is an ordinary state,
        # not a fault: the assigned-value table describes the bead lot, not this
        # panel.
        j <- if (mk %in% names(channel_cols)) {
            channel_cols[[mk]]
        } else if (
            !is.null(channel_names) &&
                any(channel_names %in% c(mk, make.names(mk)))
        ) {
            which(channel_names %in% c(mk, make.names(mk)))[1]
        } else {
            NA_integer_
        }
        row <- data.frame(
            marker = mk,
            channel = if (!is.null(channel_names) && !is.na(j)) {
                channel_names[j]
            } else {
                NA_character_
            },
            n_assigned = length(av),
            n_peaks = 0L,
            slope = NA_real_,
            intercept = NA_real_,
            r_squared = NA_real_,
            max_residual_pct = NA_real_,
            verdict = "channel absent from the bead file",
            stringsAsFactors = FALSE
        )
        if (!is.null(j) && !is.na(j) && j <= ncol(bead_exprs)) {
            pk <- bead_peaks(bead_exprs[, j], n_expected = length(av))
            row$n_peaks <- length(pk %||% numeric(0))
            if (!is.null(pk) && length(pk) >= 2L) {
                n <- min(length(pk), length(av))
                # Both ascending, matched by rank. A bead set whose dimmest
                # population is lost in background gives fewer peaks than
                # assigned values, so the BRIGHTEST n are matched and the count
                # is reported.
                px <- utils::tail(pk, n)
                ay <- utils::tail(av, n)
                fit <- stats::lm(ay ~ px)
                pred <- stats::fitted(fit)
                r2 <- suppressWarnings(summary(fit)$r.squared)
                resid_pct <- 100 * max(abs(pred - ay) / pmax(ay, 1e-9))
                row$slope <- unname(stats::coef(fit)[2])
                row$intercept <- unname(stats::coef(fit)[1])
                row$r_squared <- round(r2, 5)
                row$max_residual_pct <- round(resid_pct, 2)
                row$verdict <- if (!is.finite(r2) || r2 < min_r2) {
                    "fit too poor to calibrate"
                } else if (n < length(av)) {
                    paste0(
                        "calibrated on the brightest ",
                        n,
                        " of ",
                        length(av),
                        " populations"
                    )
                } else {
                    "calibrated"
                }
            } else {
                row$verdict <- "fewer than two bead populations resolved"
            }
        }
        rows[[length(rows) + 1L]] <- row
    }
    if (!length(rows)) {
        return(NULL)
    }
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}

#' Apply a fitted calibration to a sample's linear channel values
#'
#' Only channels whose fit was accepted are converted. A channel that was not
#' calibrated is returned untouched, and the caller must not present the two as
#' the same units.
#'
#' @param exprs a sample's expression matrix, linear units
#' @param channel_cols named integer vector, marker to column
#' @param calib the table from [fit_bead_calibration()]
#' @param channel_names the sample's `$PnN` values, as read, or NULL. Where
#'   given and `calib` records the detector each fit came from, the fit is
#'   applied to the sample's channel of that detector.
#' @return list(exprs = converted matrix, applied = character vector of markers)
#' @examples
#' set.seed(1)
#' assigned <- c(100, 1000, 5000, 20000, 80000)
#' beads <- cbind(
#'     PE = unlist(lapply(assigned * 20, function(m) rnorm(400, m, m * 0.03)))
#' )
#' known <- data.frame(
#'     marker = "CD8",
#'     p1 = 100,
#'     p2 = 1000,
#'     p3 = 5000,
#'     p4 = 20000,
#'     p5 = 80000
#' )
#' fit <- fit_bead_calibration(beads, c(CD8 = 1L), known)
#' cells <- cbind(PE = c(2000, 20000, 200000))
#' apply_bead_calibration(cells, c(CD8 = 1L), fit)
#' @export
apply_bead_calibration <- function(
    exprs,
    channel_cols,
    calib,
    channel_names = NULL
) {
    applied <- character(0)
    if (is.null(calib) || !nrow(calib)) {
        return(list(exprs = exprs, applied = applied))
    }
    ok <- calib[
        grepl("^calibrated", calib$verdict) & is.finite(calib$slope),
        ,
        drop = FALSE
    ]
    for (i in seq_len(nrow(ok))) {
        det <- if ("channel" %in% names(ok)) ok$channel[i] else NA_character_
        j <- if (
            !is.null(channel_names) && !is.na(det) && det %in% channel_names
        ) {
            match(det, channel_names)
        } else if (ok$marker[i] %in% names(channel_cols)) {
            channel_cols[[ok$marker[i]]]
        } else {
            NULL
        }
        if (is.null(j) || is.na(j) || j > ncol(exprs)) {
            next
        }
        exprs[, j] <- ok$intercept[i] + ok$slope[i] * exprs[, j]
        applied <- c(applied, ok$marker[i])
    }
    list(exprs = exprs, applied = applied)
}
