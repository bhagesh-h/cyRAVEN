# =============================================================================
# UNSTIMULATED BACKGROUND WELLS (intracellular cytokine staining)
# =============================================================================
#
# WHY. A cytokine or degranulation marker in a mostly unresponsive population
# has one mode and a thin tail. There is no density minimum, so the cut is a
# tail gate above the negative mode, a convention that on an open ICS data set
# sat at asinh 2.2 where the manual gate started at 3.9 and reported 26 times
# the manual count of CD107a+ CD4 T cells. ICS reports the response of a
# stimulated well after subtracting the frequency in the unstimulated well of
# the same donor; in a multi-site ICS study 98% of CD4 and 84% of CD8
# backgrounds were 0.1% or lower (Maecker et al. 2005, BMC Immunol 6:13,
# https://doi.org/10.1186/1471-2172-6-13). A cut that calls at most 0.1% of
# the unstimulated parent positive therefore stays at that background level.
# On the same open ICS set, with its least responsive well taken as the
# background, that percentile within CD4 T cells was 3.93 where the manual
# CD107a gate started at 3.9. A 99.9th percentile needs at least 1,000 events
# to have one event or more above it. Retested on the same set: the
# unstimulated parents (CD4 and CD8 T cells, 45,000-84,000 events) were
# subsampled for each of the four cytokines, and the positive share in the
# most responsive well read at the subsample's 99.9th percentile. Against the
# full parent it was off by a median 44% of itself with 250 events, 23% with
# 500, 16% with 1,000, 11% with 2,000 and 6% with 5,000 (300 subsamples each;
# responses 0.15-3%). The error halves with each fourfold increase, with no
# break; 1,000 is where the percentile first rests on events above it, and a
# smaller background well is refused rather than read at a median error
# above a fifth of the response.
#
# HOW. The sample sheet's `background_sample` column names, for each
# stimulated well, its unstimulated well. For every functional-block marker
# that a population cuts within a parent, the cut in those wells and in the
# unstimulated well itself is the 99.9th percentile of that marker in the same
# parent of the unstimulated well: at most 0.1% of the unstimulated parent is
# called positive. The cut the sample's own density gave is kept beside it.

#' Unstimulated wells declared in a sample sheet
#'
#' @param smap sample sheet, with `sample_id` and `background_sample`.
#' @param samples sample ids in the run.
#' @return named character, sample id to the id of its background well
#'   (a background well maps to itself); empty when none is declared. A
#'   background that is not a sample of the run is dropped with a warning.
#' @keywords internal
background_map <- function(smap, samples) {
  if (is.null(smap) || !"background_sample" %in% names(smap)) return(character(0))
  sid <- as.character(smap$sample_id %||% smap$well %||% smap$file)
  bg <- trimws(as.character(smap$background_sample))
  keep <- !is.na(bg) & nzchar(bg) & sid %in% samples
  out <- stats::setNames(bg[keep], sid[keep])
  bad <- unique(out[!out %in% samples])
  if (length(bad))
    log_msg("  WARNING background_sample names sample(s) not in this run: ",
            paste(bad, collapse = ", "), ". Their wells keep their own cuts")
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
background_cuts <- function(tmat, masks, spec, markers, q = 0.999, min_events = 1000L) {
  cs <- attr(spec, "cut_scope") %||% list()
  pairs <- unique(do.call(rbind, lapply(names(cs), function(P) {
    sc <- unlist(cs[[P]])
    sc <- sc[!is.na(sc) & names(sc) %in% markers]
    if (length(sc)) data.frame(parent = unname(sc), marker = names(sc)) else NULL
  })))
  out <- list()
  if (is.null(pairs)) return(out)
  for (i in seq_len(nrow(pairs))) {
    P <- pairs$parent[i]; k <- pairs$marker[i]
    m <- masks[[P]]
    if (is.null(m) || sum(m) < min_events || !k %in% colnames(tmat)) next
    cut <- untie_cut(tmat[m, k], as.numeric(stats::quantile(tmat[m, k], q, na.rm = TRUE)),
                     1 - q)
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
  if (!length(bmap) || is.null(scoped) || !nrow(scoped)) return(freq)
  cs <- attr(spec, "cut_scope") %||% list()
  bgk <- scoped[scoped$source == "background_q999", , drop = FALSE]
  bkey <- paste(bgk$sample_id, bgk$marker, bgk$within, sep = "\r")
  pct <- stats::setNames(freq$pct_of_cd45_pos, paste(freq$sample_id, freq$population, sep = "\r"))
  for (i in seq_len(nrow(freq))) {
    s <- freq$sample_id[i]; P <- freq$population[i]
    if (!s %in% names(bmap)) next
    sc <- unlist(cs[[P]])
    sc <- sc[!is.na(sc)]
    if (!length(sc) || !any(paste(s, names(sc), sc, sep = "\r") %in% bkey)) next
    b <- bmap[[s]]
    freq$background_sample[i] <- b
    freq$pct_background[i] <- unname(pct[paste(b, P, sep = "\r")])
    if (!identical(s, b))
      freq$pct_minus_background[i] <- freq$pct_of_cd45_pos[i] - freq$pct_background[i]
  }
  freq
}
