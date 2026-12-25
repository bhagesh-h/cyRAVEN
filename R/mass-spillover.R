# Spillover between mass cytometry channels
#
# A small part of the signal of a metal appears one mass above and below it, 16
# above (the oxide), and in the other isotopes of the element (impurity). No
# other channel receives any, so the possible pairs are known in advance.
#
# On single-stained beads of 35 metals in two experiments (Chevrier et al. 2018,
# Cell Syst 6:612) the largest share was 4.4% one mass up, 2.9% one mass down,
# 2.0% at the oxide and 1.9% between isotopes. The median pair one mass up
# received 0.4%.
#
# Stained cells cannot separate spillover from co-expression: in the PBMC of the
# same study, pairs without possible spillover had slopes as high as those with
# it. Cells do give an upper limit, because a receiver that is dark beside a
# bright source received little. The smaller of that limit and the maximum of
# the route bounds the spillover, and the positive cells that would fall below
# the cut without it are counted. No cell is changed.
#
# A correction needs a matrix from single-stained beads (--spillover), as from
# CATALYST::computeSpillmat(). It is applied by non-negative least squares, as
# published, because ion counts cannot be negative.

# Highest share seen on the beads above, rounded up.
MASS_SPILL_MAX <- c(
    "M+1" = 0.05,
    "M-1" = 0.03,
    "M+16 (oxide)" = 0.02,
    "isotope of the same element" = 0.02
)
# The cells' slope is trusted down to this share only, and widened by this
# factor: together they kept 99% or more of the 171 bead-measured shares of that
# study inside the bound on its two PBMC samples.
MASS_SPILL_FLOOR <- 0.007
MASS_SPILL_WIDEN <- 3

#' The channel pairs between which a metal can spill
#'
#' @param iso isotopes of the channels, as [mass_isotope()] writes them.
#' @return data.frame `source`, `receiver`, `route`, `route_max`; a pair with
#'   two routes has the one with the higher maximum.
#' @keywords internal
mass_spill_routes <- function(iso) {
    # one isotope per channel; a channel summed over several (Cd110_114) has no
    # single neighbour mass
    iso <- unique(iso[!is.na(iso) & grepl("^[A-Z][a-z]?[0-9]{2,3}$", iso)])
    m <- as.integer(gsub("[^0-9]", "", iso))
    el <- gsub("[0-9]", "", iso)
    g <- expand.grid(s = seq_along(iso), r = seq_along(iso))
    g <- g[g$s != g$r, , drop = FALSE]
    d <- m[g$r] - m[g$s]
    nm <- names(MASS_SPILL_MAX)
    g$route <- ifelse(
        d == 1,
        nm[1],
        ifelse(
            d == -1,
            nm[2],
            ifelse(d == 16, nm[3], ifelse(el[g$s] == el[g$r], nm[4], NA))
        )
    )
    g <- g[!is.na(g$route), , drop = FALSE]
    data.frame(
        source = iso[g$s],
        receiver = iso[g$r],
        route = g$route,
        route_max = unname(MASS_SPILL_MAX[g$route]),
        stringsAsFactors = FALSE
    )
}

#' How much of the receiver rises with the source, in cells without the marker
#'
#' The mean of the receiver in the brightest source cells, over that in cells
#' without the source, per count of source. Cells above the receiver's cut are
#' left out unless the slope found so far explains them.
#'
#' @param x,y ion counts of source and receiver, the same cells.
#' @param cut the receiver's cut in counts.
#' @param bright,min_cells,max_cells a source cell holds more than `bright`
#'   counts; at least `min_cells` of them are needed and the brightest
#'   `max_cells` are used. Below 200 counts a share of 0.5% is one ion.
#' @return c(slope, se), NA where it cannot be read.
#' @keywords internal
mass_spill_slope <- function(
    x,
    y,
    cut,
    bright = 200,
    min_cells = 100L,
    max_cells = 2000L
) {
    none <- c(slope = NA_real_, se = NA_real_)
    b <- which(x > bright)
    if (length(b) < min_cells) {
        return(none)
    }
    if (length(b) > max_cells) {
        b <- b[order(x[b], decreasing = TRUE)[seq_len(max_cells)]]
    }
    lo <- x <= MASS_BACKGROUND & y <= cut
    if (sum(lo) < min_cells) {
        lo <- x <= stats::quantile(x, 0.1, names = FALSE) & y <= cut
    }
    if (sum(lo) < min_cells) {
        return(none)
    }
    b0 <- mean(y[lo])
    x0 <- mean(x[lo])
    xb <- x[b]
    yb <- y[b]
    # from the lower edge up: where spillover lifts every bright source cell
    # over the cut, no cell below it is left to start from
    s <- min(
        max(0, stats::quantile((yb - b0) / xb, 0.05, names = FALSE)),
        max(MASS_SPILL_MAX)
    )
    for (i in 1:50) {
        e <- b0 + s * xb
        k <- yb <= pmax(cut, e + 3 * sqrt(e + 1))
        if (sum(k) < 20L) {
            return(none)
        }
        s1 <- max(0, (mean(yb[k]) - b0) / (mean(xb[k]) - x0))
        if (abs(s1 - s) < 1e-5) {
            break
        }
        s <- s1
    }
    c(slope = s1, se = stats::sd(yb[k]) / sqrt(sum(k)) / mean(xb[k]))
}

#' Positive cells that metal spillover could explain
#'
#' @param counts events x channels, ion counts as measured, columns named by
#'   isotope. Every metal channel belongs in it, with a marker or without.
#' @param cuts named cuts in counts, by isotope.
#' @param marker_of named character: the marker each isotope carries.
#' @param parent logical, the cells to look at.
#' @param masks named list of population masks.
#' @param spec the specification, to mark the positive requirements.
#' @param corrected the same cells after correction with a measured matrix, or
#'   NULL. With it the cells that fell below the cut are counted and no bound is
#'   needed.
#' @param min_positive positive cells below which a row is not written.
#' @return list(pairs, positive) or NULL. `pairs`: `source`, `receiver`,
#'   `route`, `route_max`, `slope`, `bound`. `positive`: `population`, `marker`,
#'   `required`, `n_positive`, `n_explained`, `pct_explained`, `main_source`,
#'   `basis`.
#' @keywords internal
mass_spillover_check <- function(
    counts,
    cuts,
    marker_of,
    parent = NULL,
    masks = list(),
    spec = NULL,
    corrected = NULL,
    min_positive = 50L
) {
    cuts <- unlist(cuts)
    cuts <- cuts[is.finite(cuts) & names(cuts) %in% colnames(counts)]
    if (!length(cuts)) {
        return(NULL)
    }
    if (is.null(parent)) {
        parent <- rep(TRUE, nrow(counts))
    }
    i <- which(parent)
    if (length(i) < 200L) {
        return(NULL)
    }
    x <- counts[i, , drop = FALSE]
    rt <- mass_spill_routes(colnames(x))
    rt <- rt[rt$receiver %in% names(cuts), , drop = FALSE]
    if (!nrow(rt)) {
        return(NULL)
    }
    sl <- t(vapply(
        seq_len(nrow(rt)),
        function(k) {
            mass_spill_slope(
                x[, rt$source[k]],
                x[, rt$receiver[k]],
                cuts[[rt$receiver[k]]]
            )
        },
        numeric(2)
    ))
    rt$slope <- sl[, 1]
    up <- pmax(MASS_SPILL_FLOOR, MASS_SPILL_WIDEN * sl[, 1] + 3 * sl[, 2])
    rt$bound <- ifelse(is.na(up), rt$route_max, pmin(rt$route_max, up))
    sets <- c(
        list(`CD45+` = rep(TRUE, length(i))),
        lapply(masks, function(m) (m & parent)[i])
    )
    rows <- list()
    for (r in unique(rt$receiver)) {
        p <- rt[rt$receiver == r, , drop = FALSE]
        part <- sweep(x[, p$source, drop = FALSE], 2, p$bound, "*")
        pos <- x[, r] > cuts[[r]]
        out <- pos &
            (if (is.null(corrected)) {
                x[, r] - rowSums(part)
            } else {
                corrected[i, r]
            }) <=
                cuts[[r]]
        mk <- marker_of[[r]]
        for (s in names(sets)) {
            np <- sum(pos & sets[[s]], na.rm = TRUE)
            if (np < min_positive) {
                next
            }
            w <- which(out & sets[[s]])
            src <- if (length(w)) {
                p$source[which.max(colSums(part[w, , drop = FALSE]))]
            } else {
                NA_character_
            }
            rows[[length(rows) + 1L]] <- data.frame(
                population = s,
                marker = mk,
                required = if (s %in% names(spec)) {
                    mk %in%
                        names(spec[[s]]) &&
                        any(unlist(spec[[s]][[mk]]) %in% c("above", "bright"))
                } else {
                    NA
                },
                n_positive = np,
                n_explained = length(w),
                pct_explained = round(100 * length(w) / np, 2),
                main_source = if (is.na(src)) {
                    NA_character_
                } else if (src %in% names(marker_of)) {
                    paste0(marker_of[[src]], " (", src, ")")
                } else {
                    src
                },
                basis = if (is.null(corrected)) {
                    "upper bound"
                } else {
                    "supplied matrix"
                },
                stringsAsFactors = FALSE
            )
        }
    }
    rt$source_marker <- unname(marker_of[rt$source])
    rt$receiver_marker <- unname(marker_of[rt$receiver])
    list(pairs = rt, positive = if (length(rows)) do.call(rbind, rows))
}

#' Join the screens of several samples
#'
#' @param screens named list of [mass_spillover_check()] results, NULLs allowed.
#' @return list(pairs, positive): per pair the medians over the samples in which
#'   it was read, and the per-sample counts with `sample_id`; or NULL.
#' @keywords internal
mass_spillover_tables <- function(screens) {
    screens <- Filter(Negate(is.null), screens)
    if (!length(screens)) {
        return(NULL)
    }
    pr <- do.call(rbind, lapply(screens, `[[`, "pairs"))
    key <- paste(pr$source, pr$receiver)
    med <- function(v) {
        if (any(is.finite(v))) stats::median(v, na.rm = TRUE) else NA_real_
    }
    pairs <- do.call(
        rbind,
        lapply(split(pr, factor(key, unique(key))), function(d) {
            data.frame(
                source = d$source[1],
                source_marker = d$source_marker[1],
                receiver = d$receiver[1],
                receiver_marker = d$receiver_marker[1],
                route = d$route[1],
                route_max = d$route_max[1],
                slope = round(med(d$slope), 5),
                bound = round(med(d$bound), 5),
                samples_read = sum(is.finite(d$slope)),
                samples = nrow(d),
                stringsAsFactors = FALSE
            )
        })
    )
    pairs <- pairs[order(-pairs$bound, pairs$source), , drop = FALSE]
    rownames(pairs) <- NULL
    pos <- do.call(
        rbind,
        lapply(names(screens), function(s) {
            if (!is.null(screens[[s]]$positive)) {
                cbind(sample_id = s, screens[[s]]$positive)
            }
        })
    )
    list(pairs = pairs, positive = pos)
}

#' Correct ion counts with a measured spillover matrix
#'
#' Finds, for every event, the non-negative counts whose spill best returns the
#' measured ones. All events are solved together, one channel at a time, until
#' no count moves by more than `tol`; the optimum is unique, so the order has no
#' influence. This is what `CATALYST::compCytof(method = "nnls")` does event by
#' event.
#'
#' @param y events x channels, ion counts.
#' @param s spillover matrix, channels x channels in the order of `y`'s columns;
#'   row i is where channel i's metal goes, with ones on the diagonal.
#' @param tol,max_iter when to stop, in counts and passes.
#' @return matrix like `y`.
#' @keywords internal
nnls_compensate <- function(y, s, tol = 1e-3, max_iter = 500L) {
    h <- tcrossprod(s)
    g <- y %*% t(s)
    x <- pmax(y, 0)
    for (k in seq_len(max_iter)) {
        d <- 0
        for (j in seq_len(ncol(x))) {
            nw <- pmax(0, x[, j] - (drop(x %*% h[, j]) - g[, j]) / h[j, j])
            d <- max(d, abs(nw - x[, j]))
            x[, j] <- nw
        }
        if (d < tol) return(x)
    }
    warning(
        "spillover correction did not settle within ",
        max_iter,
        " passes; the matrix is close to singular",
        call. = FALSE
    )
    x
}

#' Apply a supplied matrix to a mass cytometry file
#'
#' Channels are matched by isotope, so `Yb176Di` in the matrix finds
#' `(Yb176)Di` in the file. Metals only the matrix holds carry no antibody in
#' this panel and are left out.
#' @param x events x channels, ion counts.
#' @param sp matrix from [read_spillover_file()].
#' @return list(exprs, matrix), or NULL when fewer than two channels match.
#' @keywords internal
compensate_mass <- function(x, sp) {
    key <- function(v) {
        i <- mass_isotope(v)
        ifelse(is.na(i), make.names(v), i)
    }
    i <- match(key(colnames(sp)), key(colnames(x)))
    keep <- !is.na(i)
    if (sum(keep) < 2L) {
        return(NULL)
    }
    m <- sp[keep, keep, drop = FALSE]
    cn <- colnames(x)[i[keep]]
    dimnames(m) <- list(cn, cn)
    x[, cn] <- nnls_compensate(x[, cn, drop = FALSE], m)
    list(exprs = x, matrix = m)
}
