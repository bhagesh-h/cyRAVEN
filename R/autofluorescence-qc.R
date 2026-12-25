# Extracted autofluorescence as quality control
#
# Spectral unmixing can write the autofluorescence (AF) it extracted as one or
# more channels (Sony ID7000: "AF color 1"; AutoSpectral: "AF"). They are not
# stains and no gate, embedding or test uses them. They show how much AF a cell
# carries and whether a marker still follows it. AF differs between cell types
# (Wanner et al. 2022; Peixoto et al. 2022), so AF left in the channel of a dim
# marker looks like expression.
#
# * autofluorescence_levels(): median and 95th percentile of each AF channel per
#   sample, in all CD45+ cells and in each population.
# * autofluorescence_spill(): the residual spillover screen with the AF channel
#   as source and every marker as receiver. AF has no positive cells, so the
#   95th percentile of the CD45+ cells is used as its cut by convention.
# * autofluorescence_index(): AutoSpectral's "AF Index", the number of the AF
#   spectrum chosen for each cell. It is a category and is counted.
#
# The cells with the most AF are a different mixture of cell types, so a marker
# that rises with AF may be expressed by them. A marker that falls below the
# negatives in proportion to AF points to AF that was subtracted in excess.
# Levels can be compared between samples only if the same AF reference was used
# for the unmixing, which the files do not record.

#' Is an autofluorescence channel an index rather than an intensity
#' @param x channel names
#' @return a logical vector, one value per element of `x`.
#' @keywords internal
is_af_index <- function(x) grepl("index", x, ignore.case = TRUE)

#' Autofluorescence per sample and population
#'
#' @param reads per-sample reads, with `af`: a matrix of the extracted
#'   autofluorescence channels, one row per event
#' @param gates,pops per-sample gate objects and scoring results
#' @param dates optional named `Date` vector
#' @return data.frame: `sample_id`, `channel`, `population` ("CD45+" first),
#'   `n_cells`, `median_af`, `p95_af`, and `acquisition_date`; or NULL
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' # a spectral file has its autofluorescence channel in `af`
#' reads <- lapply(x$reads, function(r) {
#'     r$af <- cbind("AF color 1" = rnorm(nrow(r$exprs), 500, 100))
#'     r
#' })
#' head(autofluorescence_levels(reads, x$gates, x$pops))
#' @export
autofluorescence_levels <- function(reads, gates, pops, dates = NULL) {
    rows <- list()
    for (s in intersect(names(pops), names(gates))) {
        af <- reads[[s]][["af"]]
        cd45 <- gates[[s]]$masks$cd45_pos
        if (is.null(af) || nrow(af) != length(cd45)) {
            next
        }
        sets <- c(
            list(`CD45+` = cd45),
            lapply(pops[[s]]$scored$masks, function(m) m & cd45)
        )
        for (ch in colnames(af)[!is_af_index(colnames(af))]) {
            for (p in names(sets)) {
                v <- af[which(sets[[p]]), ch]
                v <- v[is.finite(v)]
                rows[[length(rows) + 1L]] <- data.frame(
                    sample_id = s,
                    channel = ch,
                    population = p,
                    n_cells = length(v),
                    median_af = if (length(v)) {
                        signif(stats::median(v), 5)
                    } else {
                        NA_real_
                    },
                    p95_af = if (length(v) >= 20L) {
                        signif(stats::quantile(v, 0.95, names = FALSE), 5)
                    } else {
                        NA_real_
                    },
                    stringsAsFactors = FALSE
                )
            }
        }
    }
    if (!length(rows)) {
        return(NULL)
    }
    out <- do.call(rbind, rows)
    if (!is.null(dates)) {
        out$acquisition_date <- format(dates[out$sample_id])
    }
    out
}

#' Markers that move with the extracted autofluorescence
#'
#' @param reads,gates,pops see [autofluorescence_levels()]
#' @param transforms transforms per panel
#' @param panel_of named vector, sample to panel
#' @param cofactors arcsinh cofactor per panel, used for the AF channel
#' @param exclude samples left out (controls, failed QC)
#' @param cores samples screened at once, by forking
#' @return list(pairs, per_sample), or NULL. `pairs` has one row per AF channel
#'   and marker with the medians over samples and a verdict
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2, n_cells = 8000)
#' # a spectral file has its autofluorescence channel in `af`; here CD38 keeps
#' # 1% of it
#' for (s in names(x$reads)) {
#'     af <- rlnorm(nrow(x$reads[[s]]$exprs), log(3000), 0.9)
#'     x$reads[[s]]$af <- cbind("AF color 1" = af)
#'     cd38 <- x$transform$inv(x$pops[[s]]$tmat[, "CD38"], "CD38")
#'     x$pops[[s]]$tmat[, "CD38"] <- x$transform$fn(cd38 + 0.01 * af, "CD38")
#' }
#' s <- autofluorescence_spill(
#'     x$reads,
#'     x$gates,
#'     x$pops,
#'     list(panel_1 = x$transform),
#'     x$panel_of,
#'     list(panel_1 = x$transform$params$cofactor)
#' )
#' s$pairs[, c("marker", "median_ssi", "median_trend_z", "verdict")]
#' @export
autofluorescence_spill <- function(
    reads,
    gates,
    pops,
    transforms,
    panel_of,
    cofactors,
    exclude = character(0),
    cores = 1L
) {
    ids <- setdiff(intersect(names(pops), names(gates)), exclude)
    ids <- ids[vapply(
        ids,
        function(s) {
            !is.null(reads[[s]][["af"]]) &&
                any(!is_af_index(colnames(reads[[s]][["af"]])))
        },
        logical(1)
    )]
    if (!length(ids)) {
        return(NULL)
    }
    one <- function(s) {
        P <- pops[[s]]
        pn <- panel_of[[s]]
        cf <- as.numeric(cofactors[[pn]])
        cd45 <- gates[[s]]$masks$cd45_pos
        if (
            is.null(P$tmat) ||
                nrow(reads[[s]][["af"]]) != length(cd45) ||
                sum(cd45) < 200L
        ) {
            return(NULL)
        }
        af <- reads[[s]][["af"]]
        af <- asinh(af[, !is_af_index(colnames(af)), drop = FALSE] / cf)
        thr <- c(
            unlist(P$thresholds),
            apply(
                af[cd45, , drop = FALSE],
                2,
                stats::quantile,
                0.95,
                names = FALSE,
                na.rm = TRUE
            )
        )
        names(thr) <- c(names(P$thresholds), colnames(af))
        tr <- transforms[[pn]]
        inv <- function(y, m) {
            if (m %in% colnames(af)) sinh(y) * cf else tr$inv(y, m)
        }
        r <- tryCatch(
            residual_spillover_pairs(
                cbind(P$tmat, af),
                thr,
                cd45,
                inv = inv,
                sources = colnames(af)
            ),
            error = function(e) NULL
        )
        if (is.null(r) || !nrow(r)) {
            return(NULL)
        }
        cbind(sample_id = s, panel = pn, r, stringsAsFactors = FALSE)
    }
    cores <- if (identical(.Platform$OS.type, "windows")) {
        1L
    } else {
        max(1L, as.integer(cores))
    }
    rows <- if (cores > 1L && length(ids) > 1L) {
        parallel::mclapply(
            ids,
            one,
            mc.cores = memory_safe_cores(
                min(cores, length(ids)),
                "autofluorescence QC"
            )
        )
    } else {
        lapply(ids, one)
    }
    rows <- rows[vapply(rows, is.data.frame, logical(1))]
    if (!length(rows)) {
        return(NULL)
    }
    d <- do.call(rbind, rows)
    d$trend_z <- round(
        d$slope_within_positives / d$slope_within_positives_se,
        2
    )
    verdict <- function(ssi, cover, z) {
        v <- residual_spillover_verdict(ssi, cover, z)
        out <- rep("no shift", length(v))
        out[
            v == "too much subtracted"
        ] <- "falls with autofluorescence: subtracted in excess"
        out[grepl("too little|not identifiable", v)] <-
            "rises with autofluorescence: left in the marker, or expressed by these cells"
        out[grepl(
            "without a trend",
            v
        )] <- "differs in high-autofluorescence cells without a trend: cell type"
        out[v == "not measurable"] <- "not measurable"
        out
    }
    d$verdict <- verdict(d$ssi_last_segment, d$coverage, d$trend_z)
    med <- function(v) {
        v <- v[is.finite(v)]
        if (length(v)) stats::median(v) else NA_real_
    }
    p <- do.call(
        rbind,
        lapply(
            split(d, paste(d$panel, d$source, d$receiver, sep = "\r")),
            function(x) {
                data.frame(
                    panel = x$panel[1],
                    af_channel = x$source[1],
                    marker = x$receiver[1],
                    n_samples = sum(is.finite(x$ssi_last_segment)),
                    median_ssi = round(med(x$ssi_last_segment), 3),
                    median_slope = signif(med(x$slope_within_positives), 4),
                    median_trend_z = round(med(x$trend_z), 2),
                    median_coverage = round(med(x$coverage), 3),
                    n_samples_falling = sum(grepl("^falls", x$verdict)),
                    n_samples_rising = sum(grepl("^rises", x$verdict)),
                    stringsAsFactors = FALSE
                )
            }
        )
    )
    p$verdict <- verdict(p$median_ssi, p$median_coverage, p$median_trend_z)
    p <- p[
        order(
            match(
                substr(p$verdict, 1, 5),
                c("falls", "rises", "diffe", "no sh", "not m")
            ),
            -abs(p$median_ssi)
        ),
        ,
        drop = FALSE
    ]
    rownames(p) <- NULL
    names(d)[names(d) %in% c("source", "receiver")] <- c("af_channel", "marker")
    list(pairs = p, per_sample = d[, setdiff(names(d), "band")])
}

#' Cells per AutoSpectral autofluorescence spectrum
#'
#' @param reads,gates,pops see [autofluorescence_levels()]
#' @return data.frame: `sample_id`, `population`, `af_index`, `n_cells`,
#'   `pct_of_population`; or NULL when no file has an index channel
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' # AutoSpectral writes the number of the spectrum it used for each cell
#' reads <- lapply(x$reads, function(r) {
#'     r$af <- cbind("AF Index" = sample(1:3, nrow(r$exprs), TRUE))
#'     r
#' })
#' head(autofluorescence_index(reads, x$gates, x$pops))
#' @export
autofluorescence_index <- function(reads, gates, pops) {
    rows <- list()
    for (s in intersect(names(pops), names(gates))) {
        af <- reads[[s]][["af"]]
        cd45 <- gates[[s]]$masks$cd45_pos
        if (is.null(af) || nrow(af) != length(cd45)) {
            next
        }
        sets <- c(
            list(`CD45+` = cd45),
            lapply(pops[[s]]$scored$masks, function(m) m & cd45)
        )
        for (ch in colnames(af)[is_af_index(colnames(af))]) {
            for (p in names(sets)) {
                t <- table(round(af[which(sets[[p]]), ch]))
                if (!length(t)) {
                    next
                }
                rows[[length(rows) + 1L]] <- data.frame(
                    sample_id = s,
                    population = p,
                    af_index = as.integer(names(t)),
                    n_cells = as.integer(t),
                    pct_of_population = round(100 * as.numeric(t) / sum(t), 2),
                    stringsAsFactors = FALSE
                )
            }
        }
    }
    if (length(rows)) do.call(rbind, rows) else NULL
}
