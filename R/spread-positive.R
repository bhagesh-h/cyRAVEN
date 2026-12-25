# Cells called positive that spreading alone could have put above the cut
#
# A marker has one cut per sample, but spreading differs between cells. A cell
# that is bright in one dye has a wider background in the detectors into which
# that dye spreads, so some of these negative cells lie above the cut. This
# inflates double-positive populations. spreading_pairs() names the pairs, and
# this function counts the cells.
#
# SS[a,b]^2 is the variance that dye a adds to detector b per unit of its signal
# (Nguyen et al. 2013). The variances of several dyes add, so the additional
# width in cell c is sqrt(sum_a SS[a,b]^2 * x[c,a]). A cell above the cut by
# less than kappa times that could be a spread negative. AutoSpectral uses the
# same quantity for its spread-aware thresholds. kappa = 2 covers about 98% of a
# normal background and is a convention.
#
# The cells are counted and not removed, because a dim positive cell lies in the
# same place; an FMO is needed to tell them apart. Single stains recorded with
# the settings of the samples are required.

#' Positive cells that lie within the spreading they receive
#'
#' @param linear events x markers, compensated or unmixed values on the linear
#'   scale. Every stained marker belongs in it: one without a cut is not counted
#'   but still spreads into the others
#' @param cuts named cuts on the linear scale
#' @param ssm result of [spillover_spreading_matrix()] with `source_marker` and
#'   `receiver_marker`
#' @param parent logical, the cells to count
#' @param masks named list of population masks
#' @param spec the specification, used to mark the positive requirements
#' @param kappa width of the zone above the cut, in standard deviations of the
#'   received spreading
#' @param min_positive positive cells below which a row is not written
#' @return data.frame, one row per marker and population: `n_positive`,
#'   `n_within_spread`, `pct_within_spread`, `main_source` (the dye adding most
#'   of the variance in those cells), `required` (the population's definition
#'   asks for the marker above its cut); or NULL
#' @examples
#' set.seed(1)
#' # B receives spreading from A: its variance grows by 4 per unit of A
#' a <- ifelse(runif(5000) < 0.5, 50000, 0) + rnorm(5000, sd = 100)
#' b <- rnorm(5000, sd = sqrt(100^2 + 4 * pmax(a, 0)))
#' ssm <- data.frame(
#'     source_marker = "A",
#'     receiver_marker = "B",
#'     ss = 2,
#'     ss_scatter_matched = NA
#' )
#' spread_positive_check(cbind(A = a, B = b), c(A = 10000, B = 300), ssm)
#' @export
spread_positive_check <- function(
    linear,
    cuts,
    ssm,
    parent = NULL,
    masks = list(),
    spec = NULL,
    kappa = 2,
    min_positive = 50L
) {
    if (is.null(linear) || is.null(ssm) || !nrow(ssm)) {
        return(NULL)
    }
    ss <- ifelse(
        is.finite(ssm$ss_scatter_matched),
        ssm$ss_scatter_matched,
        ssm$ss
    )
    cuts <- unlist(cuts)
    cut <- cuts[is.finite(cuts) & names(cuts) %in% colnames(linear)]
    ok <- ssm$source_marker %in%
        colnames(linear) &
        ssm$receiver_marker %in% names(cut) &
        is.finite(ss)
    if (!any(ok)) {
        return(NULL)
    }
    # two controls of one dye: the mean of their variances
    s2 <- tapply(
        ss[ok]^2,
        list(ssm$source_marker[ok], ssm$receiver_marker[ok]),
        mean
    )
    if (is.null(parent)) {
        parent <- rep(TRUE, nrow(linear))
    }
    i <- which(parent)
    if (!length(i)) {
        return(NULL)
    }
    lin <- linear[i, , drop = FALSE]
    # Signal above the sample's own negatives. Without a cut the lower quartile
    # stands in, which understates a marker most cells carry.
    sig <- vapply(
        rownames(s2),
        function(m) {
            x <- lin[, m]
            neg <- if (m %in% names(cut)) x[x < cut[[m]]] else numeric(0)
            pmax(
                x -
                    if (length(neg) >= 20L) {
                        stats::median(neg)
                    } else {
                        max(
                            0,
                            stats::quantile(
                                x,
                                0.25,
                                names = FALSE,
                                na.rm = TRUE
                            )
                        )
                    },
                0
            )
        },
        numeric(length(i))
    )
    sig <- matrix(sig, nrow = length(i), dimnames = list(NULL, rownames(s2)))
    sets <- c(
        list(`CD45+` = rep(TRUE, length(i))),
        lapply(masks, function(m) (m & parent)[i])
    )
    rows <- list()
    for (b in colnames(s2)) {
        src <- rownames(s2)[is.finite(s2[, b])]
        if (!length(src)) {
            next
        }
        v <- sweep(sig[, src, drop = FALSE], 2, s2[src, b], "*")
        pos <- lin[, b] > cut[[b]]
        within <- pos & lin[, b] < cut[[b]] + kappa * sqrt(rowSums(v))
        for (p in names(sets)) {
            np <- sum(pos & sets[[p]], na.rm = TRUE)
            if (np < min_positive) {
                next
            }
            w <- which(within & sets[[p]])
            rq <- if (p %in% names(spec)) {
                b %in%
                    names(spec[[p]]) &&
                    any(unlist(spec[[p]][[b]]) %in% c("above", "bright"))
            } else {
                NA
            }
            rows[[length(rows) + 1L]] <- data.frame(
                population = p,
                marker = b,
                required = rq,
                n_positive = np,
                n_within_spread = length(w),
                pct_within_spread = round(100 * length(w) / np, 2),
                main_source = if (length(w)) {
                    src[which.max(colSums(v[w, , drop = FALSE]))]
                } else {
                    NA_character_
                },
                stringsAsFactors = FALSE
            )
        }
    }
    if (length(rows)) do.call(rbind, rows) else NULL
}
