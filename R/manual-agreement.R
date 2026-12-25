# Agreement with manual gating
#
# Reads manual percentages and reports for each population the bias and limits
# of agreement (Bland and Altman 1986) and Lin's concordance correlation
# coefficient (Lin 1989).
#
# A manual percentage is compared only when its parent is CD45+ (the denominator
# of pct_of_cd45_pos) and its population is mapped to a cyRAVEN population.
# Names are not matched by similarity. A manual population without an entry in
# the map is reported.

#' Read manual gating frequencies
#'
#' @param path CSV with columns `sample_id`, `population`, `percent`, `parent`.
#' @param map_path optional CSV with `manual_population`, `cyraven_population`;
#'   without it a manual population is used only if its name equals a cyRAVEN
#'   population exactly.
#' @return data.frame with `sample_id`, `manual_population`, `population`,
#'   `percent`, `parent`.
#' @keywords internal
read_manual_frequencies <- function(path, map_path = NULL) {
    m <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
    need <- c("sample_id", "population", "percent", "parent")
    miss <- setdiff(need, names(m))
    if (length(miss)) {
        stop(
            "--manual-frequencies: ",
            path,
            " lacks column(s) ",
            paste(miss, collapse = ", "),
            call. = FALSE
        )
    }
    m$percent <- suppressWarnings(as.numeric(m$percent))
    names(m)[names(m) == "population"] <- "manual_population"
    m$population <- m$manual_population
    if (!is.null(map_path) && nzchar(map_path)) {
        mp <- utils::read.csv(
            map_path,
            check.names = FALSE,
            stringsAsFactors = FALSE
        )
        if (!all(c("manual_population", "cyraven_population") %in% names(mp))) {
            stop(
                "--manual-map: ",
                map_path,
                " needs columns manual_population, cyraven_population",
                call. = FALSE
            )
        }
        m$population <- mp$cyraven_population[match(
            m$manual_population,
            mp$manual_population
        )]
    }
    m
}

#' Lin's concordance correlation coefficient
#' @param x,y paired values.
#' @return the CCC, or NA.
#' @keywords internal
lin_ccc <- function(x, y) {
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]
    y <- y[ok]
    if (length(x) < 3L) {
        return(NA_real_)
    }
    n <- length(x)
    sxy <- sum((x - mean(x)) * (y - mean(y))) / n
    2 *
        sxy /
        (stats::var(x) *
            (n - 1) /
            n +
            stats::var(y) * (n - 1) / n +
            (mean(x) - mean(y))^2)
}

#' Agreement of cyRAVEN's percentages with manual gating
#'
#' @param freq population_frequencies table.
#' @param manual result of [read_manual_frequencies()].
#' @param parents parent names that mean CD45+ in the manual table.
#' @return list(populations, samples, unmatched), data.frames.
#' @keywords internal
manual_agreement <- function(
    freq,
    manual,
    parents = c("CD45+", "CD45 pos", "CD45pos", "leukocytes")
) {
    manual$parent_ok <- tolower(trimws(manual$parent)) %in% tolower(parents)
    unmatched <- unique(manual[
        is.na(manual$population) |
            !manual$population %in% freq$population |
            !manual$parent_ok,
        c("manual_population", "population", "parent")
    ])
    if (nrow(unmatched)) {
        unmatched$reason <- ifelse(
            !unmatched$parent %in% parents &
                !tolower(trimws(unmatched$parent)) %in% tolower(parents),
            "parent is not CD45+, so not comparable with pct_of_cd45_pos",
            "no cyRAVEN population mapped"
        )
    }
    mm <- manual[manual$parent_ok & !is.na(manual$population), , drop = FALSE]
    j <- merge(
        freq[, c("sample_id", "population", "pct_of_cd45_pos")],
        mm[, c("sample_id", "population", "manual_population", "percent")],
        by = c("sample_id", "population")
    )
    j <- j[is.finite(j$pct_of_cd45_pos) & is.finite(j$percent), , drop = FALSE]
    if (!nrow(j)) {
        return(list(populations = NULL, samples = NULL, unmatched = unmatched))
    }
    j$difference <- j$pct_of_cd45_pos - j$percent
    pops <- do.call(
        rbind,
        lapply(split(j, j$population), function(d) {
            sdd <- if (nrow(d) > 1L) stats::sd(d$difference) else NA_real_
            data.frame(
                population = d$population[1],
                manual_population = d$manual_population[1],
                n = nrow(d),
                median_manual = stats::median(d$percent),
                median_cyraven = stats::median(d$pct_of_cd45_pos),
                bias = mean(d$difference),
                median_abs_error = stats::median(abs(d$difference)),
                loa_low = mean(d$difference) - 1.96 * sdd,
                loa_high = mean(d$difference) + 1.96 * sdd,
                lin_ccc = lin_ccc(d$pct_of_cd45_pos, d$percent),
                spearman = if (nrow(d) >= 3L) {
                    suppressWarnings(
                        stats::cor(
                            d$pct_of_cd45_pos,
                            d$percent,
                            method = "spearman"
                        )
                    )
                } else {
                    NA_real_
                },
                stringsAsFactors = FALSE
            )
        })
    )
    smp <- do.call(
        rbind,
        lapply(split(j, j$sample_id), function(d) {
            k <- which.max(abs(d$difference))
            data.frame(
                sample_id = d$sample_id[1],
                n_populations = nrow(d),
                median_abs_error = stats::median(abs(d$difference)),
                largest_abs_error = abs(d$difference[k]),
                worst_population = d$population[k],
                stringsAsFactors = FALSE
            )
        })
    )
    rownames(pops) <- NULL
    rownames(smp) <- NULL
    list(populations = pops, samples = smp, unmatched = unmatched)
}
