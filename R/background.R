# Unstimulated background wells (intracellular cytokine staining)
#
# A cytokine or degranulation marker in a mostly unresponsive population has one
# mode and a thin tail, so its cut would be a tail gate. On an open ICS data set
# that cut lay at asinh 2.2, the manual gate at 3.9, and it reported 26 times
# the manual count of CD107a+ CD4 T cells.
#
# ICS reports the response of a stimulated well less the frequency in the
# unstimulated well of the same donor. In a multi-site study 98% of the CD4 and
# 84% of the CD8 backgrounds were 0.1% or lower (Maecker et al. 2005, BMC
# Immunol 6:13, https://doi.org/10.1186/1471-2172-6-13). The cut used here is
# the 99.9th percentile of the unstimulated parent, so at most 0.1% of it is
# called positive. On the open set above this gave 3.93.
#
# At least 1,000 events are needed. The 99.9th percentile then has an event
# above it. In subsamples of the same set the positive share of the most
# responsive well differed from the one with the full parent by a median of 44%
# with 250 events, 23% with 500, 16% with 1,000, 11% with 2,000 and 6% with
# 5,000.
#
# The `background_sample` column of the sample sheet names the unstimulated well
# of each stimulated well. For every marker of a functional block that is cut
# within a parent, the cut in those wells and in the unstimulated well itself is
# taken from the same parent of the unstimulated well. The cut from the sample's
# own density is kept beside it.

#' Unstimulated wells declared in a sample sheet
#'
#' @param smap sample sheet, with `sample_id` and `background_sample`.
#' @param samples sample ids in the run.
#' @return named character, sample id to the id of its background well
#'   (a background well maps to itself); empty when none is declared. A
#'   background that is not a sample of the run is dropped with a warning.
#' @keywords internal
background_map <- function(smap, samples) {
    if (is.null(smap) || !"background_sample" %in% names(smap)) {
        return(character(0))
    }
    sid <- as.character(smap$sample_id %||% smap$well %||% smap$file)
    bg <- trimws(as.character(smap$background_sample))
    keep <- !is.na(bg) & nzchar(bg) & sid %in% samples
    out <- stats::setNames(bg[keep], sid[keep])
    bad <- unique(out[!out %in% samples])
    if (length(bad)) {
        log_msg(
            "  WARNING background_sample names sample(s) not in this run: ",
            paste(bad, collapse = ", "),
            ". Their wells keep their own cuts"
        )
    }
    out <- out[out %in% samples]
    # the background well is cut by its own quantile too
    bgs <- setdiff(unique(out), names(out))
    c(out, stats::setNames(bgs, bgs))
}

#' The cuts an unstimulated well sets within each parent
#'
#' @param tmat the unstimulated well's transformed marker matrix.
#' @param masks its population masks, by name.
#' @param spec resolved specification (attribute `cut_scope`).
#' @param markers markers to cut this way (the functional-block markers).
#' @param q quantile of the unstimulated parent. Default 0.999.
#' @param min_events fewest parent events a cut is taken from. Default 1000:
#'   below that the 99.9th percentile is the top event or two.
#' @return list keyed by parent, each a named numeric of cuts.
#' @keywords internal
background_cuts <- function(
    tmat,
    masks,
    spec,
    markers,
    q = 0.999,
    min_events = 1000L
) {
    cs <- attr(spec, "cut_scope") %||% list()
    pairs <- unique(do.call(
        rbind,
        lapply(names(cs), function(P) {
            sc <- unlist(cs[[P]])
            sc <- sc[!is.na(sc) & names(sc) %in% markers]
            if (length(sc)) {
                data.frame(parent = unname(sc), marker = names(sc))
            } else {
                NULL
            }
        })
    ))
    out <- list()
    if (is.null(pairs)) {
        return(out)
    }
    for (i in seq_len(nrow(pairs))) {
        P <- pairs$parent[i]
        k <- pairs$marker[i]
        m <- masks[[P]]
        if (is.null(m) || sum(m) < min_events || !k %in% colnames(tmat)) {
            next
        }
        cut <- untie_cut(
            tmat[m, k],
            as.numeric(stats::quantile(tmat[m, k], q, na.rm = TRUE)),
            1 - q
        )
        out[[P]] <- c(out[[P]], stats::setNames(cut, k))
    }
    out
}

#' Background frequency and background-subtracted frequency
#'
#' @param freq frequency table: `sample_id`, `population`, `pct_of_cd45_pos`.
#' @param bmap [background_map()] result.
#' @param scoped cuts within parents: `sample_id`, `marker`, `within`,
#'   `source`.
#' @param spec resolved specification.
#' @return `freq` with `background_sample`, `pct_background` (the same
#'   population in the background well) and `pct_minus_background`, filled
#'   for populations cut on a background in that sample; NA elsewhere and in
#'   the background well itself.
#' @keywords internal
background_frequencies <- function(freq, bmap, scoped, spec) {
    freq$background_sample <- NA_character_
    freq$pct_background <- NA_real_
    freq$pct_minus_background <- NA_real_
    if (!length(bmap) || is.null(scoped) || !nrow(scoped)) {
        return(freq)
    }
    cs <- attr(spec, "cut_scope") %||% list()
    bgk <- scoped[scoped$source == "background_q999", , drop = FALSE]
    bkey <- paste(bgk$sample_id, bgk$marker, bgk$within, sep = "\r")
    pct <- stats::setNames(
        freq$pct_of_cd45_pos,
        paste(freq$sample_id, freq$population, sep = "\r")
    )
    for (i in seq_len(nrow(freq))) {
        s <- freq$sample_id[i]
        P <- freq$population[i]
        if (!s %in% names(bmap)) {
            next
        }
        sc <- unlist(cs[[P]])
        sc <- sc[!is.na(sc)]
        if (
            !length(sc) || !any(paste(s, names(sc), sc, sep = "\r") %in% bkey)
        ) {
            next
        }
        b <- bmap[[s]]
        freq$background_sample[i] <- b
        freq$pct_background[i] <- unname(pct[paste(b, P, sep = "\r")])
        if (!identical(s, b)) {
            freq$pct_minus_background[i] <- freq$pct_of_cd45_pos[i] -
                freq$pct_background[i]
        }
    }
    freq
}
