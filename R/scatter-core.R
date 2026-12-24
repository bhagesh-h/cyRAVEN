# Beads or cells? The area of the scatter core
#
# A declared control sets cuts (unstained or FMO). Beads have no scatter or
# autofluorescence of cells, so a bead tube used as a negative puts every cut at
# the background of the beads, and a bead file among the samples is gated as a
# sample.
#
# Beads are almost identical particles, so in log10 FSC-A x log10 SSC-A their
# core is much tighter than that of cells. The tightest ellipse with a quarter
# of the events is found by concentration steps, as in FAST-MCD (Rousseeuw and
# Van Driessen 1999), and its area pi sqrt(det S), with the covariance S of the
# subset, is reported on a log10 scale. The area does not depend on the gain of
# the detector. A file whose core is more than ten times tighter than the median
# of the samples is flagged as bead-like. The rule is relative to the cohort,
# because no bead files were available to set an absolute limit.

#' The log10 area of the scatter core of one file
#'
#' @param fsc,ssc linear FSC-A and SSC-A values.
#' @param h share of events the core holds. Default 0.25.
#' @param n_max events used, an evenly spaced subset above it. Default 20000L.
#' @param starts random starts. Default 10L.
#' @param seed local seed; the global RNG stream is left untouched. Default 1L.
#' @return log10 of the core ellipse's area, or NA.
#' @keywords internal
scatter_core_area <- function(
    fsc,
    ssc,
    h = 0.25,
    n_max = 20000L,
    starts = 10L,
    seed = 1L
) {
    ok <- is.finite(fsc) & is.finite(ssc) & fsc > 0 & ssc > 0
    X <- cbind(log10(fsc[ok]), log10(ssc[ok]))
    if (nrow(X) < 200L) {
        return(NA_real_)
    }
    if (nrow(X) > n_max) {
        X <- X[
            unique(round(seq(1, nrow(X), length.out = n_max))),
            ,
            drop = FALSE
        ]
    }
    n <- nrow(X)
    hn <- max(3L, floor(h * n))
    csteps <- function(idx) {
        best <- Inf
        for (it in seq_len(50L)) {
            mu <- colMeans(X[idx, , drop = FALSE])
            S <- stats::cov(X[idx, , drop = FALSE])
            dS <- det(S)
            if (!is.finite(dS) || dS <= 0) {
                return(list(det = Inf))
            }
            if (dS >= best - 1e-15) {
                break
            }
            best <- dS
            dm <- stats::mahalanobis(X, mu, S)
            idx <- order(dm)[seq_len(hn)]
        }
        list(det = best)
    }
    dets <- withr::with_seed(seed, {
        vapply(
            seq_len(starts),
            function(i) csteps(sample.int(n, hn))$det,
            numeric(1)
        )
    })
    d <- min(dets)
    if (!is.finite(d)) {
        return(NA_real_)
    }
    log10(pi * sqrt(d))
}

#' Scatter-core areas for every file, with a bead-like flag
#'
#' @param reads named list of [read_fcs_resolved()] results.
#' @param controls declared control sample ids.
#' @param fold how many times tighter than the samples' median core a file must
#'   be to be called bead-like. Default 10.
#' @return data.frame(sample_id, log10_core_area, is_control, bead_like).
#' @keywords internal
scatter_core_table <- function(reads, controls = character(0), fold = 10) {
    rows <- lapply(names(reads), function(s) {
        rd <- reads[[s]]
        sc <- rd$scatter_cols
        a <- if (all(c("FSC-A", "SSC-A") %in% names(sc))) {
            scatter_core_area(
                rd$exprs[, sc[["FSC-A"]]],
                rd$exprs[, sc[["SSC-A"]]]
            )
        } else {
            NA_real_
        }
        data.frame(
            sample_id = s,
            log10_core_area = round(a, 3),
            is_control = s %in% controls,
            stringsAsFactors = FALSE
        )
    })
    tab <- do.call(rbind, rows)
    ref <- stats::median(tab$log10_core_area[!tab$is_control], na.rm = TRUE)
    tab$bead_like <- is.finite(tab$log10_core_area) &
        is.finite(ref) &
        tab$log10_core_area < ref - log10(fold)
    tab
}
