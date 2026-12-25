# How well the unmixing fits: raw detector values against the unmixed channels
#
# Ordinary least-squares unmixing describes the detector values O of an event as
# A %*% M, with the unmixed values A and the reference spectra M. The residual E
# = O - A %*% M measures the fit. A missing spectrum (a dye, or
# autofluorescence) or a reference from another lot leaves a residual.
#
# Unmixed files do not carry M. With raw and unmixed values of the same events A
# = O %*% U is a linear system, so U is solved from it and M is its
# pseudo-inverse (Kmet & Novo 2026).
#
# This holds only if one matrix was applied to every event. Weighted unmixing,
# or an autofluorescence spectrum chosen per cell, uses different ones; O %*% U
# then does not return A and nothing is computed.
#
# Per dye, E is regressed on A. For a small error of the reference spectrum of a
# dye, the coefficients are the part of the error outside the spectra of the
# panel, per unit of the dye. They are reported as a share of the reference with
# a standard error.
#
# An error that consists of the panel's own spectra, such as a reference
# contaminated by another dye of the panel, leaves no residual;
# residual_spillover_pairs() looks for that. A component that was unmixed but
# not exported to the file looks like a poor fit.

#' Fluorescence area channels of a raw or unmixed file
#' @param nm `$PnN` values
#' @return indices: no scatter, time, width, or height where the area is there
#' @keywords internal
fluorescence_columns <- function(nm) {
    ok <- !grepl(
        "FSC|SSC|time|event|index|width|[-._ ]W$",
        nm,
        ignore.case = TRUE
    )
    area <- ok & grepl("([-._ ]A|Area)$", nm)
    which(if (any(area)) area else ok & !grepl("([-._ ]H|Height)$", nm))
}

#' Find the raw file of an unmixed one
#'
#' The file must hold as many events, and the same ones: equal forward scatter
#' or equal time, event by event. The file name only decides which candidate is
#' read first, because exports of one acquisition are named freely.
#'
#' @param path unmixed FCS file
#' @param raw_paths candidate raw files
#' @param raw_events events in each candidate
#' @param unmixed the unmixed file's matrix, as stored
#' @return list(path, exprs) or list(reason)
#' @keywords internal
match_raw_file <- function(path, raw_paths, raw_events, unmixed) {
    cand <- raw_paths[raw_events == nrow(unmixed)]
    if (!length(cand)) {
        return(list(
            reason = sprintf("no raw file with %d events", nrow(unmixed))
        ))
    }
    key <- function(x) gsub("raw|unmixed|[^a-z0-9]", "", tolower(basename(x)))
    cand <- cand[order(utils::adist(key(path), key(cand))[1, ])]
    col <- function(m, re) {
        j <- grep(re, colnames(m), ignore.case = TRUE)
        if (length(j)) m[, j[1]]
    }
    same <- function(a, b) {
        !is.null(a) &&
            !is.null(b) &&
            stats::sd(a) > 0 &&
            max(abs(a - b)) <= 1e-5 * max(abs(a))
    }
    for (f in cand) {
        r <- flowCore::exprs(flowCore::read.FCS(
            f,
            transformation = FALSE,
            truncate_max_range = FALSE
        ))
        if (
            same(col(unmixed, "^FSC.*A$"), col(r, "^FSC.*A$")) ||
                same(col(unmixed, "^Time$"), col(r, "^Time$"))
        ) {
            return(list(path = f, exprs = r))
        }
    }
    list(
        reason = sprintf(
            "%d raw file(s) with %d events, none with the same events",
            length(cand),
            nrow(unmixed)
        )
    )
}

#' What ordinary least-squares unmixing left unexplained
#'
#' @param raw events x detectors, raw values
#' @param unmixed events x unmixed channels, the same events in the same order.
#'   Every unmixed channel belongs in it, extracted autofluorescence included
#' @param top optional top of range per detector. Events at it in any detector
#'   are left out, because a clipped value is not a sum of spectra
#' @param max_events events used, evenly spaced
#' @param tol largest relative error at which `raw %*% U` counts as returning
#'   the unmixed values
#' @return list with `status`, and where the unmixing was one linear map
#'   `spectra` (channels x detectors), `rmse` (per event), `summary` (one row)
#'   and `dyes` (one row per unmixed channel) with `residual_spectra`
#' @details
#' `dyes$residual_share` is the size of a dye's leftover spectrum against its
#' reference spectrum. `readable` is FALSE where it says nothing: the dye's 99th
#' percentile is below 100 times the median RMSE, or the share is within three
#' standard errors of zero. The 100 is a convention, set on two public Aurora
#' sets in which dyes absent from the cells stayed below it.
#' @references Kmet R, Novo D (2026), https://doi.org/10.1002/cytoa.70005, the
#'   recovery of the matrix from the two files.
#' @examples
#' set.seed(1)
#' # three dyes on twelve detectors; the reference of dye 2 is slightly wrong
#' spectrum <- function(peak) exp(-(1:12 - peak)^2 / 4)
#' used <- rbind(spectrum(3), spectrum(6), spectrum(10))
#' true <- rbind(spectrum(3), spectrum(6.5), spectrum(10))
#' amount <- matrix(rexp(12000, 1 / 20000) * rbinom(12000, 1, 0.4), ncol = 3)
#' raw <- amount %*% true + rnorm(4000 * 12, sd = 60)
#' colnames(raw) <- paste0("CH", 1:12, "-A")
#' unmixed <- raw %*% t(used) %*% solve(used %*% t(used))
#' colnames(unmixed) <- c("dye1-A", "dye2-A", "dye3-A")
#' r <- unmixing_residual(raw, unmixed)
#' r$status
#' r$dyes
#' @export
unmixing_residual <- function(
    raw,
    unmixed,
    top = NULL,
    max_events = 50000L,
    tol = 1e-3
) {
    stopifnot(nrow(raw) == nrow(unmixed))
    fail <- function(why, err = NA_real_) {
        list(
            status = why,
            summary = data.frame(
                n_events = NA_integer_,
                n_detectors = ncol(raw),
                n_channels = ncol(unmixed),
                linear_error = signif(err, 3),
                rmse_median = NA_real_,
                rmse_p99 = NA_real_,
                residual_pct_median = NA_real_,
                pc1_share = NA_real_,
                pc1_detector = NA_character_
            )
        )
    }
    ok <- rowSums(!is.finite(raw)) == 0L & rowSums(!is.finite(unmixed)) == 0L
    if (!is.null(top)) {
        top <- as.numeric(top)
        top[!is.finite(top)] <- Inf
        ok <- ok & rowSums(sweep(raw, 2, top, ">=")) == 0L
    }
    ix <- which(ok)
    if (length(ix) > max_events) {
        ix <- ix[unique(round(seq(1, length(ix), length.out = max_events)))]
    }
    if (length(ix) < 10L * ncol(raw)) {
        return(fail("too few events to recover the matrix"))
    }
    if (ncol(unmixed) >= ncol(raw)) {
        return(fail(
            "as many unmixed channels as detectors: no residual is left"
        ))
    }
    O <- raw[ix, , drop = FALSE]
    A <- unmixed[ix, , drop = FALSE]
    q <- qr(O)
    if (q$rank < ncol(O)) {
        return(fail("detectors are not independent in these events"))
    }
    U <- qr.coef(q, A)
    spread <- sqrt(colSums(sweep(A, 2, colMeans(A))^2))
    err <- max(
        sqrt(colSums((O %*% U - A)^2)) / pmax(spread, .Machine$double.eps)
    )
    if (!is.finite(err) || err > tol) {
        return(fail(
            "not one matrix for every event (weighted, or autofluorescence chosen per cell)",
            err
        ))
    }
    M <- pseudo_inverse(U)
    dimnames(M) <- list(colnames(A), colnames(O))
    E <- O - A %*% M
    rmse <- sqrt(rowMeans(E^2))
    # One further spectrum common to the residuals is what a missing dye or
    # unmodelled autofluorescence looks like; noise spreads over the detectors.
    ev <- eigen(crossprod(E) / nrow(E), symmetric = TRUE)
    free <- ncol(O) - ncol(A)
    # Ten disjoint subsets: the median is not moved by a few aggregates, and the
    # scatter between subsets says whether this dye has enough signal here.
    fold <- rep_len(1:10, nrow(A))
    Bf <- vapply(
        1:10,
        function(k) {
            i <- fold == k
            unname(qr.coef(
                qr(cbind(1, A[i, , drop = FALSE])),
                E[i, , drop = FALSE]
            )[-1, , drop = FALSE])
        },
        matrix(0, ncol(A), ncol(O))
    )
    B <- apply(Bf, 1:2, stats::median)
    Bse <- 1.2533 * apply(Bf, 1:2, stats::sd) / sqrt(10)
    dimnames(B) <- dimnames(M)
    worst <- max.col(replace(abs(B), is.na(B), 0), ties.method = "first")
    pk <- apply(M, 1, max)
    signal <- apply(A, 2, stats::quantile, 0.99, names = FALSE)
    dyes <- data.frame(
        channel = colnames(A),
        peak_detector = colnames(O)[max.col(M, ties.method = "first")],
        p99_signal = signif(signal, 4),
        signal_to_rmse = round(signal / stats::median(rmse)),
        residual_share = round(sqrt(rowSums(B^2)) / sqrt(rowSums(M^2)), 4),
        residual_share_se = round(sqrt(rowSums(Bse^2)) / sqrt(rowSums(M^2)), 4),
        worst_detector = colnames(O)[worst],
        worst_pct_of_peak = round(
            100 * B[cbind(seq_along(worst), worst)] / pk,
            2
        ),
        stringsAsFactors = FALSE
    )
    # A dye that hardly varies above the misfit takes up part of it instead:
    # in unstained cells every absent dye shows a share near or above 1.
    dyes$readable <- dyes$signal_to_rmse >= 100 &
        dyes$residual_share > 3 * dyes$residual_share_se
    rownames(dyes) <- NULL
    list(
        status = "computed",
        spectra = M,
        residual_spectra = B,
        rmse = rmse,
        dyes = dyes,
        summary = data.frame(
            n_events = length(ix),
            n_detectors = ncol(O),
            n_channels = ncol(A),
            linear_error = signif(err, 3),
            rmse_median = signif(stats::median(rmse), 4),
            rmse_p99 = signif(stats::quantile(rmse, 0.99, names = FALSE), 4),
            residual_pct_median = round(
                100 * stats::median(sqrt(rowSums(E^2)) / sqrt(rowSums(O^2))),
                2
            ),
            pc1_share = round(ev$values[1] / sum(ev$values[seq_len(free)]), 3),
            pc1_detector = colnames(O)[which.max(abs(ev$vectors[, 1]))],
            stringsAsFactors = FALSE
        )
    )
}

#' Unmixing residuals of every sample with a raw file
#'
#' @param paths named unmixed files, by sample id
#' @param raw_dir directory of the raw files, searched with its subdirectories
#' @param max_events see [unmixing_residual()]
#' @return list(samples, dyes, residual_spectra). `samples` has one row per file
#'   with the raw file found, the status and `matrix_id`, equal where the
#'   recovered spectra agree within 1% of the peak in every detector
#' @examples
#' set.seed(1)
#' # a raw file of twelve detectors and the file unmixed from it
#' spectrum <- function(peak) exp(-(1:12 - peak)^2 / 4)
#' ref <- rbind(spectrum(3), spectrum(6), spectrum(10))
#' amount <- matrix(rexp(6000, 1 / 20000) * rbinom(6000, 1, 0.4), ncol = 3)
#' raw <- amount %*% ref + rnorm(2000 * 12, sd = 60)
#' colnames(raw) <- paste0("CH", 1:12, "-A")
#' unmixed <- raw %*% t(ref) %*% solve(ref %*% t(ref))
#' colnames(unmixed) <- c("dye1-A", "dye2-A", "dye3-A")
#' dir <- tempfile("raw")
#' dir.create(dir)
#' time <- cumsum(rexp(2000))
#' write_fcs <- function(m, file) {
#'     suppressWarnings(
#'         flowCore::write.FCS(flowCore::flowFrame(cbind(m, Time = time)), file)
#'     )
#' }
#' write_fcs(raw, file.path(dir, "raw_S01.fcs"))
#' file <- write_fcs(unmixed, tempfile(fileext = ".fcs"))
#' r <- run_unmixing_residual(c(S01 = file), dir)
#' r$samples
#' @export
run_unmixing_residual <- function(paths, raw_dir, max_events = 50000L) {
    if (!dir.exists(raw_dir)) {
        stop("directory not found: ", raw_dir, call. = FALSE)
    }
    rf <- list.files(
        raw_dir,
        "[.]fcs$",
        full.names = TRUE,
        recursive = TRUE,
        ignore.case = TRUE
    )
    rf <- setdiff(normalizePath(rf), normalizePath(paths, mustWork = FALSE))
    if (!length(rf)) {
        stop(
            "no FCS file in ",
            raw_dir,
            " beside the samples themselves",
            call. = FALSE
        )
    }
    tot <- vapply(
        rf,
        function(f) {
            suppressWarnings(as.integer(tryCatch(
                flowCore::read.FCSheader(f)[[1]][["$TOT"]],
                error = function(e) NA
            )))
        },
        integer(1)
    )
    rows <- list()
    dyes <- list()
    spectra <- list()
    resid <- list()
    for (s in names(paths)) {
        r <- tryCatch(
            {
                ff <- flowCore::read.FCS(
                    paths[[s]],
                    transformation = FALSE,
                    truncate_max_range = FALSE
                )
                u <- flowCore::exprs(ff)
                m <- match_raw_file(
                    paths[[s]],
                    rf[!is.na(tot)],
                    tot[!is.na(tot)],
                    u
                )
                if (is.null(m$path)) {
                    list(status = m$reason)
                } else {
                    h <- flowCore::read.FCSheader(m$path)[[1]]
                    det <- fluorescence_columns(colnames(m$exprs))
                    top <- suppressWarnings(as.numeric(h[paste0(
                        "$P",
                        det,
                        "R"
                    )]))
                    c(
                        unmixing_residual(
                            m$exprs[, det, drop = FALSE],
                            u[,
                                fluorescence_columns(colnames(u)),
                                drop = FALSE
                            ],
                            top = top,
                            max_events = max_events
                        ),
                        raw_file = basename(m$path)
                    )
                }
            },
            error = function(e) {
                list(status = paste("failed:", conditionMessage(e)))
            }
        )
        if (is.null(r$summary)) {
            r$summary <- unmixing_residual(
                matrix(0, 1, 2),
                matrix(0, 1, 1)
            )$summary[0, ][1, ]
        }
        rows[[s]] <- cbind(
            sample_id = s,
            raw_file = r$raw_file %||% NA_character_,
            status = r$status,
            r$summary,
            stringsAsFactors = FALSE
        )
        if (!is.null(r$dyes)) {
            dyes[[s]] <- cbind(sample_id = s, r$dyes, stringsAsFactors = FALSE)
            spectra[[s]] <- r$spectra / apply(r$spectra, 1, max)
            resid[[s]] <- 100 * r$residual_spectra / apply(r$spectra, 1, max)
        }
    }
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out$matrix_id <- NA_integer_
    if (length(spectra)) {
        seen <- list()
        for (s in names(spectra)) {
            hit <- which(vapply(
                seen,
                function(m) {
                    identical(dimnames(m), dimnames(spectra[[s]])) &&
                        max(abs(m - spectra[[s]])) < 0.01
                },
                logical(1)
            ))
            if (!length(hit)) {
                seen[[length(seen) + 1L]] <- spectra[[s]]
                hit <- length(seen)
            }
            out$matrix_id[out$sample_id == s] <- hit[1L]
        }
    }
    d <- if (length(dyes)) do.call(rbind, dyes)
    if (!is.null(d)) {
        rownames(d) <- NULL
    }
    list(samples = out, dyes = d, residual_spectra = resid)
}

#' Draw each dye's residual spectrum
#'
#' @param res result of [run_unmixing_residual()]
#' @param outfile PNG path
#' @param labels optional named vector, unmixed channel to marker
#' @param dpi resolution
#' @return the path, or NULL with nothing to draw
#' @keywords internal
fig_unmixing_residual <- function(res, outfile, labels = NULL, dpi = 200) {
    rs <- res$residual_spectra
    if (!length(rs)) {
        return(NULL)
    }
    d <- do.call(
        rbind,
        lapply(names(rs), function(s) {
            m <- rs[[s]]
            data.frame(
                sample = s,
                channel = rep(rownames(m), ncol(m)),
                detector = rep(colnames(m), each = nrow(m)),
                y = as.vector(m)
            )
        })
    )
    lev <- unique(d$detector)
    d$x <- match(d$detector, lev)
    sh <- tapply(
        res$dyes$residual_share,
        res$dyes$channel,
        stats::median,
        na.rm = TRUE
    )
    lab <- function(ch) {
        mk <- if (!is.null(labels)) unname(labels[ch]) else NA
        mk <- ifelse(is.na(mk) | mk == ch, "", paste0(" (", mk, ")"))
        paste0(
            sub("[-.]A$", "", ch),
            mk,
            "\n",
            ifelse(ok[ch], sprintf("%.1f%%", 100 * sh[ch]), "too little signal")
        )
    }
    ok <- tapply(res$dyes$readable, res$dyes$channel, function(v) {
        mean(v, na.rm = TRUE) >= 0.5
    })
    ch <- names(sh)[order(!ok[names(sh)], -sh)]
    d$clear <- ok[d$channel]
    d$panel <- factor(lab(d$channel), levels = unique(lab(ch)))
    at <- unique(round(seq(1, length(lev), length.out = 8)))
    nc <- min(5L, length(ch))
    nr <- ceiling(length(ch) / nc)
    many <- length(rs) > 8L
    p <- ggplot2::ggplot(
        d,
        ggplot2::aes(x = .data$x, y = .data$y, group = .data$sample)
    ) +
        ggplot2::geom_hline(
            yintercept = 0,
            colour = "grey60",
            linewidth = 0.3
        ) +
        (if (many) {
            ggplot2::geom_line(colour = "#2F6B8F", alpha = 0.4, linewidth = 0.4)
        } else {
            ggplot2::geom_line(
                ggplot2::aes(colour = .data$sample),
                linewidth = 0.5
            )
        }) +
        ggplot2::facet_wrap(~panel, ncol = nc) +
        ggplot2::coord_cartesian(ylim = range(d$y[d$clear %in% TRUE], -1, 1)) +
        ggplot2::scale_x_continuous(
            breaks = at,
            labels = sub("[-.]A$", "", lev[at])
        ) +
        ggplot2::labs(
            x = "Detector",
            y = "Signal left per unit of the dye (% of its peak)",
            colour = NULL,
            title = "Signal not explained by the unmixing, per dye",
            subtitle = paste0(
                "Flat at zero: the reference spectrum fits. The same shape in ",
                "every sample: the ",
                "reference does not match the stain.\n",
                "Percentage: unexplained signal relative to the reference ",
                "spectrum, median over the samples."
            )
        ) +
        ggplot2::theme_bw(base_size = 10) +
        ggplot2::theme(
            legend.position = if (many) "none" else "bottom",
            panel.grid.minor = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_text(
                angle = 90,
                vjust = 0.5,
                hjust = 1
            ),
            plot.title = ggplot2::element_text(face = "bold")
        )
    ggplot2::ggsave(
        outfile,
        p,
        width = max(7, 2.3 * nc),
        height = 2 + 1.7 * nr,
        dpi = dpi,
        limitsize = FALSE
    )
    outfile
}
