# A spillover matrix from single stains
#
# Conventional files normally carry the matrix of the acquisition software, and
# that matrix is used. For files without one, --compute-spillover computes it
# from the single stains given to --single-stains. It is off by default.
#
# In a single stain every other detector receives a fixed share of the signal of
# the dye, so the coefficient is the slope of the receiver on the detector of
# the dye. It is fitted by robust regression (Huber's M-estimator, MASS::rlm)
# with an intercept, on the linear scale and on the main scatter population, as
# in AutoSpill (Roca et al. 2021, Nat Commun 12:2890,
# doi:10.1038/s41467-021-23126-8). AutoSpill then compensates the controls and
# refines the matrix. On four sets of conventional controls this did not lower
# the error on held-out events and is left out.
#
# A dim control, or one with several cell types, gives a wrong coefficient
# without an error. Three estimates are therefore compared: regression on the
# main scatter population, regression on all events, and the difference of the
# medians of positives and negatives. On 127 public single stains with a known
# matrix (beads and cells; conventional files, and raw spectral files used as a
# numerical test), the 78 whose estimates agreed within 0.05 were all within
# 0.031 of the known values. Among the other 49 were errors of up to 0.49. The
# agreement does not show a control that is too dim, because noise on the
# detector of the dye lowers all three estimates by its share of the variance
# there. That share may be 5% at most. A refused control stops the run.

#' The control's detector as its file name states it
#'
#' Names arrive in flowCore's `make.names()` form (`PE.Cy7.A`, `X..RB613...A`),
#' so the brackets and the X are dropped and a name is matched as its runs of
#' letters and digits with any separator or none between them: `PE.Cy7.A` is
#' found in `PE-Cy7 ctrl.fcs`, `APC.Fire810.A` in `CD38 APC-Fire 810
#' (Cells).fcs` (OMIP-069, where `APC` alone had matched). FACSDiva writes a "/"
#' of a detector name as `,2f,` in the file name. The longest name found wins.
#'
#' @param file file name.
#' @param det detector names of the file.
#' @return index into `det`, or NA when the file name holds none of them.
#' @keywords internal
detector_in_file_name <- function(file, det) {
    file <- gsub(",2f,", " ", file, fixed = TRUE)
    tok <- gsub(
        "^[-._ ]+|[-._ ]+$",
        "",
        sub(
            "[-.]?[AH]$",
            "",
            gsub("\\[|\\]", "", sub("^X(?=[.])", "", det, perl = TRUE))
        )
    )
    hit <- which(vapply(
        tok,
        function(t) {
            parts <- regmatches(t, gregexpr("[A-Za-z]+|[0-9]+", t))[[1]]
            length(parts) > 0L &&
                grepl(
                    paste0(
                        "(^|[^A-Za-z0-9])",
                        paste(parts, collapse = "[-._ ]*"),
                        "([^A-Za-z0-9]|$)"
                    ),
                    file,
                    ignore.case = TRUE
                )
        },
        logical(1)
    ))
    if (length(hit)) unname(hit[which.max(nchar(tok[hit]))]) else NA_integer_
}

#' Events of the main scatter population
#'
#' The region around the highest point of the FSC-A / SSC-A density where the
#' density is above a third of that maximum, as in AutoSpill's gate. The outer
#' 1% of each axis is left out of the density and of the region.
#'
#' @param fsc,ssc linear scatter values.
#' @param n grid points per axis. Default 100L.
#' @param share the density level, as a share of the maximum. Default 0.33.
#' @return logical vector; all FALSE when no density can be computed.
#' @keywords internal
main_scatter_events <- function(fsc, ssc, n = 100L, share = 0.33) {
    none <- rep(FALSE, length(fsc))
    fin <- is.finite(fsc) & is.finite(ssc)
    if (sum(fin) < 200L) {
        return(none)
    }
    q <- function(v) stats::quantile(v[fin], c(0.01, 0.99), names = FALSE)
    qx <- q(fsc)
    qy <- q(ssc)
    ok <- fin & fsc > qx[1] & fsc < qx[2] & ssc > qy[1] & ssc < qy[2]
    k <- tryCatch(MASS::kde2d(fsc[ok], ssc[ok], n = n), error = function(e) {
        NULL
    })
    if (is.null(k) || !all(is.finite(k$z))) {
        return(none)
    }
    high <- k$z > share * max(k$z)
    # flood fill from the maximum: only the region connected to it
    region <- matrix(FALSE, n, n)
    todo <- which(k$z == max(k$z))[1]
    while (length(todo)) {
        region[todo] <- TRUE
        r <- (todo - 1L) %% n + 1L
        cl <- (todo - 1L) %/% n + 1L
        nb <- c(
            todo[r > 1L] - 1L,
            todo[r < n] + 1L,
            todo[cl > 1L] - n,
            todo[cl < n] + n
        )
        todo <- unique(nb[high[nb] & !region[nb]])
    }
    i <- findInterval(fsc, k$x)
    j <- findInterval(ssc, k$y)
    ok & i > 0L & j > 0L & region[cbind(pmax(i, 1L), pmax(j, 1L))]
}

#' Slopes of every receiver on the dye's own detector
#'
#' @param x numeric matrix, detectors in columns.
#' @param own column of the dye's own detector.
#' @return named numeric, 1 for `own`, NA where no slope could be fitted.
#' @keywords internal
spillover_slopes <- function(x, own) {
    D <- cbind(1, x[, own])
    vapply(
        stats::setNames(seq_len(ncol(x)), colnames(x)),
        function(j) {
            if (j == own) {
                return(1)
            }
            tryCatch(
                unname(suppressWarnings(
                    stats::coef(MASS::rlm(x = D, y = x[, j], maxit = 100))
                )[2]),
                error = function(e) NA_real_
            )
        },
        numeric(1)
    )
}

#' Spillover matrix from single-stain controls
#'
#' Row i holds the share of dye i's signal that every other detector receives.
#' Each coefficient is the slope of a robust linear regression of the receiver
#' on the dye's own detector, on the main scatter population (AutoSpill's first
#' step, Roca et al. 2021), or on all events where fewer than `min_events` lie
#' in that population. Events saturated in a fluorescence detector must have
#' been removed, as [read_fcs_resolved()] does.
#'
#' A control is accepted when three estimates agree within `tolerance` for every
#' receiver: the regression on the main scatter population, the regression on
#' all events, and the difference of the medians of positives and negatives. At
#' least 1 - `tolerance` of its variation on its own detector must also be
#' signal: noise there lowers a slope by its share of the variance
#' (attenuation), equally in all three estimates, so a control without any stain
#' gives coefficients of zero that agree. The matrix is `complete` when every
#' detector in `required` has an accepted control.
#'
#' The dye's own detector is the one the file name states, and otherwise the
#' brightest (highest 99th percentile, less the unstained control's).
#'
#' @param stains named list of reads from [read_fcs_resolved()], not
#'   compensated, named by file.
#' @param required detectors that need a control; NULL for every detector of the
#'   controls.
#' @param unstained name, in `stains`, of an unstained control, or NULL.
#' @param settings data.frame of the samples' detector settings (`detector`,
#'   `voltage`, `gain`), or NULL. A control recorded at other settings is
#'   refused: a coefficient is a ratio of two detectors' signals and changes
#'   with the gain of either.
#' @param tolerance largest difference between the estimates. Default 0.05.
#' @param min_events fewest events for an estimate. Default 200L.
#' @param n_max events used per control, evenly spaced. Default 20000L.
#' @return list of `matrix` (square, detectors in rows and columns; the row of a
#'   refused control holds its unconfirmed estimate, that of a missing one
#'   zeros), `complete`, `missing` (required detectors without an accepted
#'   control), `controls` (one row per control) and `pairs` (one row per control
#'   and receiver).
#' @examples
#' set.seed(1)
#' # 5% of FITC reaches the PE detector and 1% of PE the FITC detector
#' truth <- rbind("FITC-A" = c(1, 0.05), "PE-A" = c(0.01, 1))
#' control <- function(dye, file) {
#'     bright <- ifelse(runif(2000) < 0.5, 20000, 0) * exp(rnorm(2000, 0, 0.3))
#'     signal <- cbind(
#'         if (dye == 1) bright else 0,
#'         if (dye == 2) bright else 0
#'     ) %*%
#'         truth
#'     ex <- cbind(
#'         rnorm(2000, 9e4, 5e3),
#'         rnorm(2000, 3e4, 3e3),
#'         signal + rnorm(4000, 0, 50)
#'     )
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
#' s <- compute_spillover(stains)
#' s$matrix
#' s$controls
#' @export
compute_spillover <- function(
    stains,
    required = NULL,
    unstained = NULL,
    settings = NULL,
    tolerance = 0.05,
    min_events = 200L,
    n_max = 20000L
) {
    if (!requireNamespace("MASS", quietly = TRUE)) {
        stop(
            "computing a spillover matrix needs the R package MASS",
            call. = FALSE
        )
    }
    q99 <- function(v) stats::quantile(v, 0.99, na.rm = TRUE, names = FALSE)
    un <- if (!is.null(unstained)) stains[[unstained]]
    stains <- stains[setdiff(names(stains), unstained)]
    if (!length(stains)) {
        stop("no single-stain control was given", call. = FALSE)
    }
    # an extracted autofluorescence channel is no stain's own detector
    det_of <- function(rd) {
        d <- rd$channel_names[unname(rd$marker_cols)]
        d[!is_autofluorescence_channel(sub("[-.]?[AH]$", "", d))]
    }
    dets <- unique(c(
        required,
        unlist(lapply(stains, det_of), use.names = FALSE)
    ))
    if (is.null(required)) {
        required <- dets
    }

    ctl <- lapply(names(stains), function(nm) {
        rd <- stains[[nm]]
        d <- det_of(rd)
        x <- rd$exprs[, match(d, rd$channel_names), drop = FALSE]
        colnames(x) <- d
        bright <- apply(x, 2L, q99)
        base <- if (!is.null(un)) {
            vapply(
                d,
                function(k) {
                    j <- match(k, un$channel_names)
                    if (is.na(j)) NA_real_ else q99(un$exprs[, j])
                },
                numeric(1)
            )
        }
        top <- which.max(
            if (!is.null(base) && all(is.finite(base))) {
                bright - base
            } else {
                bright
            }
        )
        named <- detector_in_file_name(nm, d)
        own <- if (is.na(named)) top else named
        list(
            name = nm,
            rd = rd,
            x = x,
            own = d[own],
            brightest = d[top],
            by = if (is.na(named)) "brightest detector" else "file name",
            q99 = unname(bright[own]),
            above = if (is.null(base)) {
                NA_real_
            } else {
                unname(bright[own] / base[own])
            }
        )
    })
    # Detectors of the matrix: those required and those with a control. A
    # detector with neither has no row to fill and nothing to correct for.
    dets <- dets[dets %in% c(required, vapply(ctl, `[[`, "", "own"))]

    est <- lapply(ctl, function(k) {
        miss <- setdiff(dets, colnames(k$x))
        r <- list(refused = "", n = nrow(k$x), n_main = 0L)
        if (length(miss)) {
            r$refused <- paste0(
                "the file has no detector ",
                paste(miss, collapse = ", ")
            )
            return(r)
        }
        if (nrow(k$x) < min_events) {
            r$refused <- sprintf("fewer than %d unsaturated events", min_events)
            return(r)
        }
        i <- seq_len(nrow(k$x))
        if (length(i) > n_max) {
            i <- unique(round(seq(1, length(i), length.out = n_max)))
        }
        x <- k$x[i, dets, drop = FALSE]
        own <- match(k$own, dets)
        sc <- k$rd$scatter_cols
        main <- if (all(c("FSC-A", "SSC-A") %in% names(sc))) {
            main_scatter_events(
                k$rd$exprs[i, sc[["FSC-A"]]],
                k$rd$exprs[i, sc[["SSC-A"]]]
            )
        } else {
            rep(FALSE, length(i))
        }
        r$n <- length(i)
        r$n_main <- sum(main)
        r$all <- spillover_slopes(x, own)
        r$main <- if (r$n_main >= min_events) {
            spillover_slopes(x[main, , drop = FALSE], own)
        }
        v <- density_valley(asinh(x[, own] / 150))
        P <- x[, own] >
            if (is.finite(v)) 150 * sinh(v) else stats::median(x[, own])
        # Background on the own detector, from the lower half of the negatives
        # and of the unstained control. The smaller of the two: stained cells
        # below the cut only widen the negatives (an APC control with a third,
        # very bright population was cut above most of its stained cells). With
        # neither, the whole control.
        uj <- if (is.null(un)) NA_integer_ else match(k$own, un$channel_names)
        half <- function(b) {
            unname(stats::median(b) - stats::quantile(b, 0.1587))
        }
        noise <- c(
            if (is.finite(v)) half(x[!P, own]),
            if (!is.na(uj)) half(un$exprs[, uj])
        )
        noise <- if (length(noise)) min(noise) else half(x[, own])
        r$signal <- max(
            0,
            1 -
                noise^2 /
                    stats::var(
                        if (r$n_main >= min_events) x[main, own] else x[, own]
                    )
        )
        dm <- apply(x[P, , drop = FALSE], 2L, stats::median) -
            apply(x[!P, , drop = FALSE], 2L, stats::median)
        r$medians <- dm / dm[own]
        r$value <- r$main %||% r$all
        r$differ <- pmax(
            abs(r$value - r$all),
            abs(r$value - r$medians),
            abs(r$all - r$medians)
        )
        w <- which.max(r$differ)
        if (anyNA(r$differ)) {
            r$refused <- paste0(
                "no estimate for ",
                paste(dets[is.na(r$differ)], collapse = ", ")
            )
        } else {
            r$worst <- dets[w]
            r$largest <- unname(r$differ[w])
            if (r$largest > tolerance) {
                r$refused <- sprintf(
                    paste(
                        "its estimates differ by %.3f in %s (%.2f allowed):",
                        "too dim, too few positives, or several cell types"
                    ),
                    r$largest,
                    r$worst,
                    tolerance
                )
            } else if (!is.finite(r$signal) || r$signal < 1 - tolerance) {
                r$refused <- sprintf(
                    paste(
                        "too dim: only %.0f%% of its variation on %s is",
                        "signal, so its coefficients would be that share of",
                        "the true ones (%.0f%% needed)"
                    ),
                    100 * r$signal,
                    k$own,
                    100 * (1 - tolerance)
                )
            }
        }
        if (!is.null(settings)) {
            other <- setting_differences(
                k$rd,
                settings[settings$detector %in% dets, , drop = FALSE]
            )
            if (length(other)) {
                r$refused <- paste0(
                    "recorded at other detector settings than the samples: ",
                    paste(utils::head(other, 4L), collapse = "; ")
                )
            }
        }
        r
    })

    # Two controls of one detector: the accepted one, then the brighter one.
    own <- vapply(ctl, `[[`, "", "own")
    good <- !nzchar(vapply(est, `[[`, "", "refused"))
    use <- rep(FALSE, length(ctl))
    for (d in unique(own)) {
        i <- which(own == d)
        use[i[order(!good[i], -vapply(ctl[i], `[[`, numeric(1), "q99"))[
            1
        ]]] <- TRUE
    }
    accepted <- own[use & good]
    # A refused control of a detector the samples do not use has no place in the
    # matrix, and must not stop the run.
    keep <- dets %in% c(required, accepted)
    M <- diag(length(dets))
    dimnames(M) <- list(dets, dets)
    for (i in which(use)) {
        if (!is.null(est[[i]]$value)) M[own[i], ] <- est[[i]]$value
    }
    M[is.na(M)] <- 0

    controls <- do.call(
        rbind,
        lapply(seq_along(ctl), function(i) {
            k <- ctl[[i]]
            r <- est[[i]]
            data.frame(
                control = k$name,
                detector = k$own,
                detector_from = k$by,
                n_events = r$n,
                n_main_population = r$n_main,
                n_saturated_removed = k$rd$margin$n %||% NA_integer_,
                brightness_over_unstained = signif(k$above, 4),
                signal_share = if (is.null(r$signal)) {
                    NA_real_
                } else {
                    round(r$signal, 4)
                },
                estimate_used = if (is.null(r$value)) {
                    NA_character_
                } else if (is.null(r$main)) {
                    "all events"
                } else {
                    "main scatter population"
                },
                largest_difference = if (is.null(r$largest)) {
                    NA_real_
                } else {
                    round(r$largest, 4)
                },
                difference_in = r$worst %||% NA_character_,
                status = if (!good[i]) {
                    "refused"
                } else if (use[i]) {
                    "used"
                } else {
                    "not used"
                },
                reason = if (!good[i]) {
                    r$refused
                } else if (use[i]) {
                    ""
                } else {
                    "another control of this detector is brighter"
                },
                warnings = if (k$own == k$brightest) {
                    ""
                } else {
                    paste0(
                        "brightest on ",
                        k$brightest,
                        ", but the file name states ",
                        k$own
                    )
                },
                stringsAsFactors = FALSE
            )
        })
    )
    pairs <- do.call(
        rbind,
        lapply(which(use), function(i) {
            r <- est[[i]]
            if (is.null(r$value)) {
                return(NULL)
            }
            j <- which(dets != own[i] & keep)
            if (!length(j) || !keep[match(own[i], dets)]) {
                return(NULL)
            }
            data.frame(
                source_detector = own[i],
                receiver_detector = dets[j],
                spillover = unname(r$value[j]),
                main_population = if (is.null(r$main)) {
                    NA_real_
                } else {
                    unname(r$main[j])
                },
                all_events = unname(r$all[j]),
                medians = unname(r$medians[j]),
                largest_difference = unname(r$differ[j]),
                control_status = if (good[i]) "used" else "refused",
                stringsAsFactors = FALSE
            )
        })
    )
    missing <- setdiff(required, accepted)
    list(
        matrix = M[keep, keep, drop = FALSE],
        complete = !length(missing),
        missing = missing,
        controls = controls,
        pairs = pairs
    )
}

#' Detector settings of a control that differ from the samples'
#'
#' @param rd a read from [read_fcs_resolved()].
#' @param settings data.frame of `detector`, `voltage`, `gain`, one row per
#'   detector and distinct setting among the samples.
#' @return character vector, one text per differing detector.
#' @keywords internal
setting_differences <- function(rd, settings) {
    num <- function(v) suppressWarnings(as.numeric(v %||% NA))[1]
    out <- character(0)
    for (i in seq_len(nrow(settings))) {
        p <- match(settings$detector[i], rd$channel_names)
        if (is.na(p)) {
            next
        }
        for (w in c("voltage", "gain")) {
            a <- num(rd$keywords[[paste0(
                "$P",
                p,
                if (w == "voltage") "V" else "G"
            )]])
            b <- settings[[w]][i]
            if (
                is.finite(a) &&
                    is.finite(b) &&
                    abs(a - b) > 1e-6 * max(1, abs(b))
            ) {
                out <- c(
                    out,
                    sprintf(
                        "%s %s %g, samples %g",
                        settings$detector[i],
                        w,
                        a,
                        b
                    )
                )
            }
        }
    }
    out
}

#' What the samples' headers say about their detectors
#'
#' @param paths FCS files.
#' @param ignore channels the run ignores.
#' @return list of `detectors` (all fluorescence detectors, `make.names` form),
#'   `labelled` (those carrying a marker name in `$PnS` in any file), `original`
#'   (their `$PnN` as written), `settings`, and `not_conventional`: a text when
#'   the files are spectral, unmixed or already compensated, else NULL.
#' @keywords internal
sample_detectors <- function(paths, ignore = NULL) {
    why <- NULL
    rows <- list()
    for (f in paths) {
        kw <- as.list(flowCore::read.FCSheader(f)[[1]])
        n <- suppressWarnings(as.integer(kw[["$PAR"]]))
        g <- function(s) {
            vapply(
                seq_len(n),
                function(i) {
                    trimws(as.character(
                        kw[[paste0("$P", i, s)]] %||% NA_character_
                    )[1])
                },
                ""
            )
        }
        nm <- g("N")
        lab <- g("S")
        cyt <- as.character(kw[["$CYT"]] %||% "")[1]
        un <- declared_unmixed(kw)
        why <- why %||%
            if (is_spectral_instrument(cyt)) {
                paste0(
                    basename(f),
                    " comes from a spectral instrument (",
                    cyt,
                    "), whose data are unmixed, not compensated"
                )
            } else if (!is.null(un)) {
                paste0(basename(f), " is declared unmixed by ", un)
            } else if (any(grepl("^Comp-", nm))) {
                paste0(
                    basename(f),
                    " has channels named Comp-..., the name ",
                    "FlowJo gives to values already compensated"
                )
            }
        alt <- make.names(nm)
        rc <- resolve_channels(alt, lab, features = g("FEATURE"))$markers
        rc <- rc[
            !is_autofluorescence_channel(names(rc)) &
                !is_autofluorescence_channel(sub("[-.]?[AH]$", "", alt[rc]))
        ]
        if (length(ignore) && length(rc)) {
            rc <- rc[!ignore_channel_match(names(rc), ignore)]
        }
        rc <- unname(rc)
        rows[[f]] <- data.frame(
            file = basename(f),
            detector = alt[rc],
            original = nm[rc],
            labelled = !is.na(lab[rc]) & nzchar(lab[rc]) & lab[rc] != nm[rc],
            voltage = suppressWarnings(as.numeric(g("V")[rc])),
            gain = suppressWarnings(as.numeric(g("G")[rc])),
            stringsAsFactors = FALSE
        )
    }
    d <- do.call(rbind, rows)
    o <- d[!duplicated(d$detector), ]
    list(
        detectors = o$detector,
        labelled = unique(d$detector[d$labelled]),
        original = stats::setNames(o$original, o$detector),
        settings = unique(d[, c("detector", "voltage", "gain")]),
        not_conventional = why
    )
}

#' Compute the run's spillover matrix and write it
#'
#' Reads the single stains, computes the matrix ([compute_spillover()]) for the
#' detectors that carry a marker in the samples, and writes
#' `spillover_controls.csv`, `spillover_check.csv` and the matrix. The matrix is
#' `spillover_matrix.csv` when every such detector has an accepted control.
#' Otherwise it is written as `spillover_matrix_unconfirmed.csv` and the run
#' stops, naming the controls.
#'
#' @param opt the run's options.
#' @param fcs the samples' FCS files.
#' @param ignore channels the run ignores.
#' @return path of the matrix.
#' @keywords internal
run_compute_spillover <- function(opt, fcs, ignore = NULL) {
    dir <- opt[["single_stains", exact = TRUE]]
    sd <- sample_detectors(fcs, ignore)
    if (!is.null(sd$not_conventional)) {
        stop("--compute-spillover: ", sd$not_conventional, call. = FALSE)
    }
    files <- list.files(
        dir,
        pattern = "[.]fcs$",
        full.names = TRUE,
        ignore.case = TRUE
    )
    if (!length(files)) {
        stop("--compute-spillover: no FCS file in ", dir, call. = FALSE)
    }
    cd <- sample_detectors(files)
    if (!is.null(cd$not_conventional)) {
        stop("--compute-spillover: ", cd$not_conventional, call. = FALSE)
    }
    log_msg(
        "computing the spillover matrix from ",
        length(files),
        " file(s) in ",
        dir
    )
    st <- lapply(files, read_fcs_resolved, ignore_channels = ignore)
    names(st) <- basename(files)
    un <- names(st)[grepl("unstain|autofluor", names(st), ignore.case = TRUE)]
    required <- if (length(sd$labelled)) sd$labelled else sd$detectors
    r <- compute_spillover(
        st[!names(st) %in% un[-1]],
        required = required,
        unstained = if (length(un)) un[1],
        settings = sd$settings
    )

    # the matrix the samples carry, for comparison only
    own <- tryCatch(
        {
            kw <- flowCore::keyword(flowCore::read.FCS(
                fcs[1],
                transformation = FALSE,
                which.lines = 1L,
                truncate_max_range = FALSE
            ))
            m <- kw[[intersect(SPILL_KEYWORDS, names(kw))[1]]]
            if (is.matrix(m) && nrow(m) == ncol(m)) {
                colnames(m) <- make.names(colnames(m))
                m
            }
        },
        error = function(e) NULL
    )
    if (!is.null(r$pairs)) {
        i <- match(r$pairs$source_detector, colnames(own))
        j <- match(r$pairs$receiver_detector, colnames(own))
        r$pairs$file_value <- if (is.null(own)) {
            NA_real_
        } else {
            unname(own[cbind(i, j)])
        }
        r$pairs$difference_to_file <- r$pairs$spillover - r$pairs$file_value
        num <- vapply(r$pairs, is.numeric, logical(1))
        r$pairs[num] <- lapply(r$pairs[num], round, 5)
        write.csv(
            r$pairs,
            out_file(opt$outdir, "spillover_check.csv"),
            row.names = FALSE
        )
    }
    write.csv(
        r$controls,
        out_file(opt$outdir, "spillover_controls.csv"),
        row.names = FALSE
    )
    M <- r$matrix
    as_written <- c(sd$original, cd$original)
    colnames(M) <- unname(as_written[colnames(M)])
    path <- out_file(
        opt$outdir,
        if (r$complete) {
            "spillover_matrix.csv"
        } else {
            "spillover_matrix_unconfirmed.csv"
        }
    )
    write.csv(M, path, row.names = FALSE)
    for (i in which(r$controls$status != "used")) {
        log_msg(
            "  NOTE control ",
            r$controls$control[i],
            " ",
            r$controls$status[i],
            ": ",
            r$controls$reason[i]
        )
    }
    for (i in which(nzchar(r$controls$warnings))) {
        log_msg(
            "  NOTE control ",
            r$controls$control[i],
            ": ",
            r$controls$warnings[i]
        )
    }
    if (!r$complete) {
        none <- setdiff(r$missing, r$controls$detector)
        stop(
            "--compute-spillover: no confirmed spillover for ",
            paste(as_written[r$missing], collapse = ", "),
            if (length(none)) {
                paste0(
                    " (no control found for ",
                    paste(as_written[none], collapse = ", "),
                    ")"
                )
            },
            ". The reason for each control is in spillover_controls.csv. Give ",
            "better controls (a file is matched to its detector when the file ",
            "name holds the detector's name), or check ",
            path,
            " and pass the corrected matrix with --spillover instead of ",
            "--compute-spillover",
            call. = FALSE
        )
    }
    d <- if (!is.null(r$pairs)) abs(r$pairs$difference_to_file) else NA
    log_msg(
        "wrote spillover_matrix.csv (",
        ncol(M),
        " detectors), spillover_check.csv and spillover_controls.csv",
        if (any(is.finite(d))) {
            sprintf(
                ". Difference to the files' own matrix: median %.4f, largest %.3f",
                stats::median(d, na.rm = TRUE),
                max(d, na.rm = TRUE)
            )
        }
    )
    path
}
