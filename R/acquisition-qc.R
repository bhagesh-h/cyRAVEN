# Quality control over the acquisition time
#
# Every number reported for a sample comes from all of its events together: one
# cofactor, one threshold per marker, one frequency per population. This assumes
# that the instrument did not change during the acquisition. A clog, an air
# bubble, a pressure change or a drift of the laser changes the event rate or
# the signal within a file, and the later checks compare samples with each other
# and do not see it.
#
# The Time channel is divided into intervals of equal width, and two quantities
# are followed:
# * event rate: events per interval. A clog is a drop, a bubble a spike. The
#   intervals have equal width in time, because intervals with equal numbers of
#   events cannot show a change of the rate.
# * channel location: the mean rank of a marker's values in the interval, among
#   all values of the file. It shows drift and steps that leave the rate
#   unchanged.
#
# The median is not used for the location. Where about half of the events carry
# a marker, the median lies in the gap between the negative and the positive
# cells and jumps between them by chance: in simulated stable files with 20
# markers, 56-100% had a flagged interval, and none with the mean rank. flowCut
# and flowAI use the mean (Meskas et al. 2023, Monaco et al. 2016), PeacoQC the
# density peaks, flowClean the cell frequencies. Ranks are used because the
# values are not transformed here and a few bright events would decide a plain
# mean.
#
# Both are judged by a robust z-score against the median over the intervals.
#
# Nothing is removed by default. The run reports the flagged intervals and how
# far each frequency would change without them. `--drop-unstable-events` removes
# them and is recorded in the manifest.
#
# Emmaneel et al. 2022, Cytometry A 101:325 describes the approach and compares
# PeacoQC with flowAI, flowClean and flowCut. PeacoQC can be run with --peacoqc.

#' Locate the Time channel in a read FCS file
#'
#' The reading stage keeps Time out of `marker_cols` and `scatter_cols` on
#' purpose, so it cannot drive a gate or an embedding. This finds it in the raw
#' matrix for the one use it does have.
#'
#' @param rd a list from [read_fcs_resolved()]
#' @return the column index, or NA when the file carries no Time channel
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' find_time_column(x$reads$S01)
#' @export
find_time_column <- function(rd) {
    nm <- rd$channel_names %||% colnames(rd$exprs)
    if (is.null(nm)) {
        return(NA_integer_)
    }
    hit <- which(grepl("^time", nm, ignore.case = TRUE))
    if (!length(hit)) {
        return(NA_integer_)
    }
    as.integer(hit[1])
}

#' Flag acquisition intervals whose rate or signal departs from the file
#'
#' The signal of a channel in an interval is the mean rank of its values among
#' all values of the file, from 0 to 1. Unlike the median, it changes little by
#' chance where about half of the events carry the marker.
#'
#' @param time numeric acquisition time per event, in the file's own units
#' @param mat matrix of channel values on the analysis scale, one column per
#'   channel, same number of rows as `time`
#' @param n_bins number of equal-width time intervals
#' @param mad_k robust z above which a bin is flagged
#' @param min_events_per_bin bins holding fewer events than this are not judged
#'   on their channels, because a few events say little; they are still judged
#'   on their rate
#' @return list(bins = data.frame, flagged = logical per event, reason)
#' @examples
#' set.seed(1)
#' time <- sort(runif(20000, 0, 100))
#' signal <- cbind(CD3 = rnorm(20000, 2, 0.3))
#' bad <- time > 50 & time < 60
#' signal[bad, ] <- signal[bad, ] + 1.5
#' r <- detect_time_anomalies(time, signal)
#' r$reason
#' range(time[r$flagged])
#' @export
detect_time_anomalies <- function(
    time,
    mat,
    n_bins = 40L,
    mad_k = 5,
    min_events_per_bin = 50L
) {
    none <- function(reason) {
        list(bins = NULL, flagged = rep(FALSE, length(time)), reason = reason)
    }
    time <- as.numeric(time)
    ok <- is.finite(time)
    if (sum(ok) < 200L) {
        return(none("fewer than 200 events with a finite Time value"))
    }
    rng <- range(time[ok])
    if (!is.finite(diff(rng)) || diff(rng) <= 0) {
        return(none(
            "Time does not advance; the channel is present but constant"
        ))
    }

    n_bins <- max(4L, as.integer(n_bins))
    brk <- seq(rng[1], rng[2], length.out = n_bins + 1L)
    bin <- .bincode(time, brk, include.lowest = TRUE)
    cnt <- tabulate(bin, nbins = n_bins)

    # Rate. A clog is a sustained drop and a bubble a spike; both are departures
    # from the file's own typical bin occupancy.
    rate_med <- stats::median(cnt)
    rate_mad <- max(stats::mad(cnt), 1)
    rate_z <- abs(cnt - rate_med) / rate_mad

    # Channel location. One robust z per channel per bin, reduced to the worst
    # channel, so a single misbehaving detector is not diluted by the others.
    chan_z <- matrix(0, nrow = n_bins, ncol = max(1L, ncol(mat)))
    worst <- rep(NA_character_, n_bins)
    # Lower limit of the scale. The denominator is the spread of the mean ranks
    # over the intervals. Where they agree closely it approaches zero and small
    # differences give a large z. One unit is therefore at least a shift by a
    # twentieth of the channel's event-level MAD; for normal values it moves the
    # mean rank by this much.
    floor_rank <- stats::pnorm(0.05 * stats::qnorm(0.75) / sqrt(2)) - 0.5
    if (!is.null(mat) && ncol(mat) > 0L) {
        for (j in seq_len(ncol(mat))) {
            v <- mat[, j]
            use <- is.finite(v) & !is.na(bin)
            if (!any(use)) {
                next
            }
            k <- tabulate(bin[use], nbins = n_bins)
            rk <- (data.table::frank(v[use]) - 0.5) / sum(use)
            sums <- numeric(n_bins)
            sums[k > 0L] <- rowsum(rk, bin[use])[, 1L]
            m <- ifelse(k < min_events_per_bin, NA_real_, sums / k)
            # Under a stable signal the mean of k ranks has the standard error 1
            # / sqrt(12 k), as in the Wilcoxon and Kruskal-Wallis tests. A bin
            # with few events varies more than the others and is judged by its
            # own error.
            s <- pmax(
                stats::mad(m, na.rm = TRUE),
                floor_rank,
                1 / sqrt(12 * k),
                na.rm = TRUE
            )
            z <- abs(m - stats::median(m, na.rm = TRUE)) / s
            z[!is.finite(z)] <- 0
            chan_z[, j] <- z
        }
        cn <- colnames(mat) %||% paste0("ch", seq_len(ncol(mat)))
        worst <- cn[apply(chan_z, 1, which.max)]
    }
    chan_worst_z <- apply(chan_z, 1, max)

    flagged_bin <- (rate_z > mad_k) | (chan_worst_z > mad_k)
    bins <- data.frame(
        bin = seq_len(n_bins),
        time_from = brk[-length(brk)],
        time_to = brk[-1],
        n_events = cnt,
        rate_z = round(rate_z, 2),
        worst_channel = worst,
        worst_channel_z = round(chan_worst_z, 2),
        flagged = flagged_bin,
        stringsAsFactors = FALSE
    )

    list(
        bins = bins,
        flagged = !is.na(bin) & flagged_bin[pmax(bin, 1L)],
        reason = NA_character_
    )
}

#' Acquisition-time QC for one sample
#'
#' Runs before gating, so it judges the marker channels as stored, compensated
#' and linear, rather than on the fitted analysis transform, which does not
#' exist yet. The test uses ranks, so a monotone transform would not change it.
#'
#' @param rd a list from [read_fcs_resolved()]
#' @param tmat transformed marker matrix for the same events. When NULL, the
#'   marker columns as stored are used.
#' @param n_bins,mad_k passed to [detect_time_anomalies()]
#' @return list(summary = one-row data.frame, bins, flagged)
#' @keywords internal
acquisition_qc_one <- function(rd, tmat = NULL, n_bins = 40L, mad_k = 5) {
    if (is.null(tmat) && length(rd$marker_cols %||% integer(0))) {
        tmat <- rd$exprs[, unname(rd$marker_cols), drop = FALSE]
        colnames(tmat) <- names(rd$marker_cols)
    }
    tcol <- find_time_column(rd)
    base <- data.frame(
        sample_id = rd$sample_id,
        n_events = rd$n_events %||% NA_integer_,
        n_bins = NA_integer_,
        n_bins_flagged = NA_integer_,
        pct_events_flagged = NA_real_,
        worst_channel = NA_character_,
        max_rate_z = NA_real_,
        max_channel_z = NA_real_,
        verdict = "no Time channel",
        stringsAsFactors = FALSE
    )
    if (is.na(tcol)) {
        return(list(summary = base, bins = NULL, flagged = NULL))
    }

    res <- detect_time_anomalies(
        rd$exprs[, tcol],
        tmat,
        n_bins = n_bins,
        mad_k = mad_k
    )
    if (is.null(res$bins)) {
        base$verdict <- res$reason
        return(list(summary = base, bins = NULL, flagged = NULL))
    }
    b <- res$bins
    nf <- sum(b$flagged)
    pct <- 100 * sum(res$flagged) / max(1L, length(res$flagged))
    base$n_bins <- nrow(b)
    base$n_bins_flagged <- nf
    base$pct_events_flagged <- round(pct, 3)
    base$max_rate_z <- max(b$rate_z, na.rm = TRUE)
    base$max_channel_z <- max(b$worst_channel_z, na.rm = TRUE)
    base$worst_channel <- if (nf) {
        w <- b$worst_channel[b$flagged]
        names(sort(table(w[!is.na(w)]), decreasing = TRUE))[1] %||%
            NA_character_
    } else {
        NA_character_
    }
    base$verdict <- if (!nf) {
        "stable"
    } else if (pct < 5) {
        "unstable, minor"
    } else {
        "unstable"
    }
    b$sample_id <- rd$sample_id
    list(summary = base, bins = b, flagged = res$flagged)
}

#' Run acquisition-time QC across a cohort
#'
#' @param reads named list of [read_fcs_resolved()] results
#' @param pops per-sample scoring results, used for the transformed matrix
#' @param n_bins,mad_k detector settings
#' @return list(summary, bins, flagged) where `flagged` is a named list of
#'   per-event logical vectors
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2, n_cells = 4000)
#' # make CD3 brighter for a tenth of the measurement of S02
#' x$pops$S02$tmat[1601:2000, "CD3"] <- x$pops$S02$tmat[1601:2000, "CD3"] + 1
#' qc <- run_acquisition_qc(x$reads, x$pops, n_bins = 20)
#' qc$summary
#' @export
run_acquisition_qc <- function(reads, pops = NULL, n_bins = 40L, mad_k = 5) {
    if (is.null(reads) || !length(reads)) {
        return(NULL)
    }
    srows <- list()
    brows <- list()
    flags <- list()
    for (s in names(reads)) {
        rd <- reads[[s]]
        # The fitted transform is used when a scored run supplies it; otherwise
        # acquisition_qc_one() falls back to the stored values, which is what
        # makes this runnable before gating.
        tm <- pops[[s]]$tmat
        if (!is.null(tm) && nrow(tm) != nrow(rd$exprs)) {
            tm <- NULL
        }
        r <- tryCatch(
            acquisition_qc_one(rd, tm, n_bins = n_bins, mad_k = mad_k),
            error = function(e) NULL
        )
        if (is.null(r)) {
            next
        }
        srows[[length(srows) + 1L]] <- r$summary
        if (!is.null(r$bins)) {
            brows[[length(brows) + 1L]] <- r$bins
        }
        if (!is.null(r$flagged)) flags[[s]] <- r$flagged
    }
    if (!length(srows)) {
        return(NULL)
    }
    list(
        summary = do.call(rbind, srows),
        bins = if (length(brows)) do.call(rbind, brows) else NULL,
        flagged = flags
    )
}

#' Change of each frequency when flagged intervals are excluded
#'
#' The quantity that turns a QC flag into a decision. A file with a visible
#' anomaly that moves no population by more than its own gate uncertainty does
#' not need re-acquiring.
#'
#' @param tmat transformed marker matrix for one sample
#' @param thr named threshold vector
#' @param parent logical parent-gate mask
#' @param spec population specification
#' @param keep logical, TRUE for events to retain
#' @param scoped cuts derived within parent populations, or NULL; held fixed.
#' @return data.frame with the reported and cleaned percentage per population
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' p <- x$pops$S01
#' keep <- seq_len(nrow(p$tmat)) > 200 # leave out the first 200 events
#' frequency_delta_if_cleaned(
#'     p$tmat,
#'     p$thresholds,
#'     x$gates$S01$masks$cd45_pos,
#'     x$spec,
#'     keep
#' )
#' @export
frequency_delta_if_cleaned <- function(
    tmat,
    thr,
    parent,
    spec,
    keep,
    scoped = NULL
) {
    if (is.null(tmat) || !length(keep) || all(keep)) {
        return(NULL)
    }
    pct_at <- function(p) {
        if (!sum(p)) {
            return(NULL)
        }
        hi <- derive_intermediate_bounds(tmat, thr, p, spec)
        sp <- score_populations(
            tmat,
            thr,
            p,
            spec,
            hi_thr = hi,
            quiet = TRUE,
            scoped = scoped,
            labels = FALSE
        )
        vapply(sp$masks, function(m) 100 * sum(m) / sum(p), numeric(1))
    }
    a <- pct_at(parent)
    b <- pct_at(parent & keep)
    if (is.null(a) || is.null(b)) {
        return(NULL)
    }
    pops <- intersect(names(a), names(b))
    if (!length(pops)) {
        return(NULL)
    }
    data.frame(
        population = pops,
        pct_reported = round(unname(a[pops]), 4),
        pct_if_cleaned = round(unname(b[pops]), 4),
        pct_delta_if_cleaned = round(unname(b[pops] - a[pops]), 4),
        row.names = NULL,
        stringsAsFactors = FALSE
    )
}

# =============================================================================
# PeacoQC, opt-in (--peacoqc)
# =============================================================================
#
# The detector above reports unstable intervals and removes them only on
# request, because a home-made rule should not change every count by default.
# PeacoQC (Emmaneel et al. 2022, Cytometry A 101:325) is a published, validated
# method for the same job, and under --peacoqc the events it flags are removed
# before any gate is derived. Its input is prepared as its vignette prescribes:
# margins removed before compensation (done at reading here), compensated, and
# logicle-transformed with flowCore's estimateLogicle() on the fluorescence
# channels; it then judges the scatter and fluorescence channels together,
# with both its isolation-tree and MAD criteria ("all"). The transform is only
# PeacoQC's input; the analysis transform is derived later as usual.

#' Run PeacoQC on one read, prepared as its vignette prescribes
#'
#' @param rd a list from [read_fcs_resolved()], compensated.
#' @return list(good = logical per event or NULL, pct_removed, pct_it, pct_mad,
#'   pct_consecutive, reason).
#' @keywords internal
peacoqc_one <- function(rd) {
    none <- function(reason) {
        list(
            good = NULL,
            pct_removed = NA_real_,
            pct_it = NA_real_,
            pct_mad = NA_real_,
            pct_consecutive = NA_real_,
            reason = reason
        )
    }
    if (!requireNamespace("PeacoQC", quietly = TRUE)) {
        stop("--peacoqc needs the Bioconductor package PeacoQC", call. = FALSE)
    }
    tcol <- find_time_column(rd)
    if (is.na(tcol)) {
        return(none("no Time channel"))
    }
    ex <- rd$exprs
    cn <- colnames(ex)
    fl <- cn[unname(rd$marker_cols)]
    sc <- cn[unname(rd$scatter_cols[intersect(
        c("FSC-A", "SSC-A"),
        names(rd$scatter_cols)
    )])]
    if (!length(fl)) {
        return(none("no fluorescence channel"))
    }
    ff <- flowCore::flowFrame(ex)
    tl <- tryCatch(flowCore::estimateLogicle(ff, fl), error = function(e) NULL)
    if (is.null(tl)) {
        return(none("estimateLogicle failed on this file"))
    }
    ff <- flowCore::transform(ff, tl)
    out <- tempfile("peacoqc_")
    on.exit(unlink(out, recursive = TRUE), add = TRUE)
    # PeacoQC draws a text progress bar on stdout; captured so it stays out of
    # the run log.
    res <- NULL
    utils::capture.output(
        res <- tryCatch(
            suppressMessages(suppressWarnings(
                PeacoQC::PeacoQC(
                    ff,
                    channels = unique(c(sc, fl)),
                    determine_good_cells = "all",
                    plot = FALSE,
                    save_fcs = FALSE,
                    report = FALSE,
                    output_directory = out,
                    time_channel_parameter = cn[tcol]
                )
            )),
            error = function(e) e
        ),
        type = "output"
    )
    if (inherits(res, "error")) {
        return(none(paste("PeacoQC failed:", conditionMessage(res))))
    }
    # PeacoQC runs its isolation tree only on 150 or more time bins (force_IT)
    # and otherwise warns, which is suppressed above, so the skip is said here.
    pct_it <- res$ITPercentage %||% NA_real_
    list(
        good = as.logical(res$GoodCells),
        pct_removed = res$PercentageRemoved,
        pct_it = pct_it,
        pct_mad = res$MADPercentage %||% NA_real_,
        pct_consecutive = res$ConsecutiveCellsPercentage %||% NA_real_,
        reason = if (is.na(pct_it)) {
            "isolation tree not run: fewer than 150 time bins (PeacoQC's minimum)"
        } else {
            NA_character_
        }
    )
}
