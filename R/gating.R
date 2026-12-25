# Gate hierarchy

#' Derive the leukocyte scatter gate from the FSC-A density
#'
#' The lower FSC bound is the lowest qualifying valley of log10 FSC-A, the upper
#' bound a high percentile. The SSC bounds are robust percentiles within the FSC
#' window.
#'
#' In many files most events are debris below the FSC valley without CD45. A
#' fixed box at low FSC and SSC would then select debris. The valley places the
#' gate above the debris for each instrument and sample.
#'
#' The percentiles remove about 1% of the events. Without the SSC percentiles
#' the extreme scatter tail can form a mode of its own: on 21 whole-blood files
#' with manual gates, the granulocytes of one sample fell from 68% to 0.4% of
#' CD45+ cells, because the SSC-A cut moved between that mode and the
#' granulocytes. Saturated events are removed when the file is read
#' ([margin_events()]).
#' @param ex Numeric expression matrix, events x channels.
#' @param sc The sc.
#' @param fsc_hi_q The fsc hi q. Default `0.999`.
#' @param ssc_q Lower and upper SSC-A percentile of the gate. Default `c(0.005,
#'   0.995)`.
#'
#'   Where FSC-A has no minimum, the events below its 60th percentile are tested
#'   first ([scatter_debris_test()]). If they carry CD45, or the lineage markers
#'   of the configuration, about as often as the events above, they are cells,
#'   and only the outer 0.1% is removed (`fsc_source` `skipped_no_debris`). This
#'   is the usual case for files whose debris was removed before, such as FlowJo
#'   exports of live single cells. If the test finds debris, or if nothing can
#'   be tested, the cut is the 60th percentile.
#' @param ex Numeric expression matrix, events x channels.
#' @param sc The sc.
#' @param fsc_hi_q The fsc hi q. Default `0.999`.
#' @param ssc_q The ssc q. Default `c(0.005, 0.995)`.
#' @param autofix where FSC-A shows no minimum and the debris test cannot be
#'   run, keep the events instead of cutting at the 60th percentile.
#'   `--auto-fix-gates` sets it.
#' @param cd45 CD45 of every event, or NULL. See [scatter_debris_test()].
#' @param cd45_on_scale whether `cd45` is on the analysis scale, so that its
#'   density minimum can be found. Default `FALSE`.
#' @param lineage matrix of lineage-marker values of every event (columns are
#'   markers), or NULL. Used for the debris test where `cd45` is NULL.
#' @return a list with the bounds (`fsc_lo`, `fsc_hi`, `ssc_lo`, `ssc_hi`), the
#'   logical `mask` of the events inside, how the lower bound was found
#'   (`fsc_source`), a bound that was found but not applied (`fsc_not_applied`,
#'   `fsc_not_applied_source`), the events at the detector limit (`saturated`,
#'   `n_saturated_kept`), the log10 scatter values and `debris_test`.
#' @keywords internal
derive_scatter_gate <- function(
    ex,
    sc,
    fsc_hi_q = 0.999,
    ssc_q = c(0.005, 0.995),
    autofix = FALSE,
    cd45 = NULL,
    lineage = NULL,
    saturated = NULL,
    cd45_on_scale = FALSE
) {
    if (!all(c("FSC-A", "SSC-A") %in% names(sc))) {
        stop(
            "FSC-A and SSC-A are required for the scatter gate but were not ",
            "found"
        )
    }
    lf <- log10(pmax(ex[, sc[["FSC-A"]]], 1))
    ls <- log10(pmax(ex[, sc[["SSC-A"]]], 1))
    # Events saturated in scatter (kept at reading, see read_fcs_resolved()) do
    # not set the window: the bounds are found on the others, and the saturated
    # ones above the FSC cut are kept, as a gate open at the top keeps them.
    sat <- if (!is.null(saturated) && length(saturated) == length(lf)) {
        saturated
    } else {
        rep(FALSE, length(lf))
    }
    lf_all <- lf
    ls_all <- ls
    lf[sat] <- NA_real_
    ls[sat] <- NA_real_
    # The LOWEST qualifying valley, not the deepest: this boundary separates
    # debris from cells, and in whole blood the deepest FSC valley can be a
    # near-empty gap between two groups of cells above the debris. Taking it
    # rejected the cells below the gap, granulocytes included; see
    # density_valley(prefer =).
    v <- density_valley(
        lf,
        bins = 240L,
        smooth = 5,
        min_gap_frac = 0.10,
        prefer = "lowest"
    )
    src <- "valley"
    not_applied <- NA_real_
    dt <- NULL
    not_applied_src <- NA_character_
    # A valley is a debris boundary only if debris lies below it. In files
    # exported after live/singlet gating the lowest FSC-A minimum lies between
    # lymphocytes and monocytes: in one public PBMC set it kept 8% of the
    # events, 82% of them CD14+. The events below are therefore tested as for
    # the fallback. On CD45 they are debris when less than 0.125 of them reach
    # the median of those above. On open data and a PBMC cohort this share
    # was 0.0004-0.019 for debris (31 files) and 0.14-0.50 for cells (102 files,
    # six open sets). Smaller CD45+ cells can fall below the limit (two mouse
    # spleens); the test on the stained share then keeps them. For the lineage
    # markers the limit is 0.8 times the stained share above.
    if (is.finite(v)) {
        dt <- scatter_debris_test(
            lf,
            v,
            cd45 = cd45,
            lineage = lineage,
            cd45_on_scale = cd45_on_scale
        )
        if (isFALSE(dt$debris)) {
            src <- "skipped_no_debris"
            not_applied <- v
            not_applied_src <- "valley"
            v <- as.numeric(quantile(lf, 1 - fsc_hi_q, na.rm = TRUE))
        }
    }
    if (!is.finite(v)) {
        v <- as.numeric(quantile(lf, 0.60, na.rm = TRUE))
        src <- "quantile_fallback"
        dt <- scatter_debris_test(
            lf,
            v,
            cd45 = cd45,
            lineage = lineage,
            cd45_on_scale = cd45_on_scale
        )
        if (isFALSE(dt$debris) || (isTRUE(autofix) && is.na(dt$debris))) {
            src <- if (isFALSE(dt$debris)) {
                "skipped_no_debris"
            } else {
                "skipped_autofix"
            }
            not_applied <- v
            not_applied_src <- "quantile_fallback"
            v <- as.numeric(quantile(lf, 1 - fsc_hi_q, na.rm = TRUE))
        } else {
            warning(
                "no FSC-A density valley found; using the 60th percentile (",
                round(v, 2),
                "), CHECK THE QC FIGURE"
            )
        }
    }
    fsc_hi <- as.numeric(quantile(lf, fsc_hi_q, na.rm = TRUE))
    inw <- !is.na(lf) & lf > v & lf < fsc_hi
    sb <- as.numeric(quantile(ls[inw], ssc_q, na.rm = TRUE))
    mask <- inw & !is.na(ls) & ls > sb[1] & ls < sb[2]
    # saturated in FSC: above the window; saturated in SSC only: inside it on
    # FSC, above it on SSC
    if (any(sat)) {
        mask <- mask | (sat & lf_all > v)
    }
    list(
        fsc_lo = v,
        fsc_hi = fsc_hi,
        ssc_lo = sb[1],
        ssc_hi = sb[2],
        mask = mask,
        saturated = if (any(sat)) sat,
        n_saturated_kept = sum(sat & mask),
        fsc_log10 = lf_all,
        ssc_log10 = ls_all,
        fsc_source = src,
        fsc_not_applied = not_applied,
        fsc_not_applied_source = not_applied_src,
        debris_test = dt
    )
}

#' Are the events below a scatter cut debris?
#'
#' Debris carries neither CD45 nor a lineage marker, so the events below the cut
#' are compared with those above.
#'
#' With CD45 in the panel: if both groups were the same cells, half of the
#' events below would exceed the median of those above, and fewer than
#' `min_share` means debris. Smaller cells also carry less CD45, so where CD45
#' is on the analysis scale the stained shares are compared too, and the events
#' below are debris only when both tests say so. In two open spleen files 87% of
#' the events below the cut were CD45+, against 95% above, although few reached
#' the median of the larger cells.
#'
#' Without CD45, each lineage marker is cut at its lowest density minimum, or
#' with a tail gate where there is none. An event counts as stained when it is
#' above the cut of at least one marker. The events below are debris when their
#' stained share is less than `min_ratio` times the share above. The average
#' over the markers is not used, because monocytes are bright in many channels
#' and lymphocytes would then look like debris.
#' @param lf log10 FSC-A of every event.
#' @param v the cut on that scale.
#' @param cd45 CD45 of every event, or NULL.
#' @param cd45_on_scale whether `cd45` is on the analysis scale. Only then is
#'   its stained share compared (`min_ratio`); the median test does not
#'   depend on the scale. Default `FALSE`.
#' @param lineage matrix of lineage-marker values of every event, or NULL,
#'   preferably on the analysis scale (the density minima are found on it).
#' @param min_share CD45 only: below this share the events below are debris.
#'   Default 0.125, in the gap between debris below a valley (0.0004-0.019,
#'   31 files) and cells below a cut (0.14-0.50, 102 files) on the open data
#'   and a PBMC cohort.
#' @param min_ratio lineage markers, and CD45 on the analysis scale: the events
#'   below are debris when their stained share is below this fraction of the
#'   share above. Default 0.8. Spreading makes some debris look stained, so its
#'   share is not zero: in open bone-marrow organoid files the ratio was 0.54
#'   to 0.65 for debris, and in eleven other open data sets 0.91 to 1.00 for
#'   cells. The markers must cover the cells: if more than about a fifth of the
#'   cells below the cut carry none of them, they are read as debris.
#' @param max_events events used to place each marker's cut. Default 20000.
#' @return list(debris = TRUE, FALSE or NA when nothing can be tested,
#'   share, signal, below, above): for CD45 `share` is the share of events
#'   below the cut that exceed the median of those above; for the lineage
#'   markers it is the stained share below over the stained share above, and
#'   `below`/`above` are the two stained shares. `signal` says what was
#'   compared.
#' @keywords internal
scatter_debris_test <- function(
    lf,
    v,
    cd45 = NULL,
    lineage = NULL,
    min_share = 0.125,
    min_ratio = 0.8,
    max_events = 20000L,
    cd45_on_scale = FALSE
) {
    none <- list(
        debris = NA,
        share = NA_real_,
        signal = NA_character_,
        below = NA_real_,
        above = NA_real_
    )
    below <- is.finite(lf) & lf <= v
    above <- is.finite(lf) & lf > v
    if (sum(below) < 50L || sum(above) < 50L) {
        return(none)
    }
    if (!is.null(cd45)) {
        s <- as.numeric(cd45)
        share <- mean(
            s[below] > stats::median(s[above], na.rm = TRUE),
            na.rm = TRUE
        )
        if (!is.finite(share)) {
            return(none)
        }
        res <- list(
            debris = share < min_share,
            share = share,
            signal = "CD45",
            below = NA_real_,
            above = NA_real_
        )
        if (!res$debris || !cd45_on_scale) {
            return(res)
        }
        st <- stained_shares(
            lf,
            v,
            matrix(s, ncol = 1L, dimnames = list(NULL, "CD45")),
            max_events
        )
        if (is.null(st) || st$below < min_ratio * st$above) {
            return(res)
        }
        return(list(
            debris = FALSE,
            share = st$below / st$above,
            signal = "CD45+",
            below = st$below,
            above = st$above
        ))
    }
    if (is.null(lineage) || NCOL(lineage) < 1L || NROW(lineage) != length(lf)) {
        return(none)
    }
    st <- stained_shares(lf, v, as.matrix(lineage), max_events)
    if (is.null(st)) {
        return(none)
    }
    list(
        debris = st$below < min_ratio * st$above,
        share = st$below / st$above,
        signal = paste(
            "events stained for any of",
            paste(st$used, collapse = ", ")
        ),
        below = st$below,
        above = st$above
    )
}

#' Shares of events stained for any of some markers, below and above a cut
#'
#' Each marker is cut on its own values at its lowest density minimum, or
#' without one at a tail gate above its negative mode; see
#' [scatter_debris_test()].
#' @param lf,v as for [scatter_debris_test()].
#' @param mat matrix of marker values on the analysis scale, one column per
#'   marker.
#' @param max_events events used to place each marker's cut.
#' @return list(below, above, used), or NULL when no marker could be cut or
#'   nothing above is stained.
#' @keywords internal
stained_shares <- function(lf, v, mat, max_events = 20000L) {
    below <- is.finite(lf) & lf <= v
    above <- is.finite(lf) & lf > v
    idx <- seq_len(nrow(mat))
    if (length(idx) > max_events) {
        idx <- round(seq(1, length(idx), length.out = max_events))
    }
    pos <- rep(FALSE, nrow(mat))
    used <- character(0)
    nm <- colnames(mat) %||% as.character(seq_len(ncol(mat)))
    for (j in seq_len(ncol(mat))) {
        x <- mat[, j]
        cut <- density_valley(x[idx], prefer = "lowest")
        if (!is.finite(cut)) {
            cut <- tryCatch(tail_gate_cut(x[idx]), error = function(e) NA_real_)
        }
        if (!is.finite(cut)) {
            next
        }
        pos <- pos | (is.finite(x) & x > cut)
        used <- c(used, nm[j])
    }
    if (!length(used)) {
        return(NULL)
    }
    pb <- mean(pos[below])
    pa <- mean(pos[above])
    if (!is.finite(pa) || pa <= 0) {
        return(NULL)
    }
    list(below = pb, above = pa, used = used)
}

#' A CD45-negative reference from the events the scatter gate rejected
#'
#' Events well below the scatter gate's FSC boundary are sub-cellular debris
#' and carry no CD45, so the upper tail of their CD45 values is where
#' CD45-negative ends in this tube, measured under the same staining and the
#' same settings.
#' @param cd45_x Transformed CD45 values for every event.
#' @param in_gate Logical, `TRUE` for events that must not be used as debris.
#'   The caller passes everything except the events well below the FSC boundary.
#' @param q Quantile taken. Default `0.995`.
#' @param min_events Fewer rejected events than this gives `NA`. Default `500L`.
#' @return The reference value, or `NA_real_`.
#' @keywords internal
cd45_negative_reference <- function(
    cd45_x,
    in_gate,
    q = 0.995,
    min_events = 500L
) {
    x <- cd45_x[!in_gate]
    x <- x[is.finite(x)]
    if (length(x) < min_events) {
        return(NA_real_)
    }
    as.numeric(stats::quantile(x, q, names = FALSE))
}

#' Whether a CD45 cut excludes a population that is CD45-positive
#'
#' @param x CD45 values of the gate's parent.
#' @param cut The proposed cut.
#' @param neg_ref The negative reference from [cd45_negative_reference()].
#' @param max_frac More than this fraction of the parent between `neg_ref` and
#'   `cut` means the cut is splitting positive cells. Default `0.10`.
#' @return `TRUE`, `FALSE`, or `NA` when either value is missing.
#' @keywords internal
cd45_cut_splits_positive <- function(x, cut, neg_ref, max_frac = 0.10) {
    if (!is.finite(cut) || !is.finite(neg_ref) || cut <= neg_ref) {
        return(FALSE)
    }
    mean(x > neg_ref & x < cut, na.rm = TRUE) > max_frac
}

#' Derive the singlet gate from the FSC height-to-area ridge
#'
#' For single cells pulse height and area rise together. Their ratio depends on
#' the instrument and the gain (0.56 on one cytometer), so the gate is centred
#' on the measured median and its width is a multiple of the MAD, which the tail
#' of doublets hardly affects.
#'
#' The gate has a lower bound only. Two cells that pass together give about
#' twice the area and much less than twice the height, so a doublet has a low
#' ratio (Wersto et al. 2001). The same study shows that estimates from the
#' pulse shape differ for cells that are not round, so some doublets remain.
#'
#' Side scatter is not used for a second step. The gate of SSC-H against SSC-A
#' is common in manual gating (Cossarizza et al. 2019). With the same rule it
#' removed 3.8% of the low-scatter cells and 0.7% of the granulocytes on 21
#' whole-blood files with manual gates, because the ratio is noisy where little
#' light is scattered.
#' @param ex Numeric expression matrix, events x channels.
#' @param sc The sc.
#' @param parent_mask The parent mask.
#' @param k Width of the band below the ridge, in MADs. Default `3`.
#' @return a list with the bounds `lo` and `hi`, the height-to-area `ratio` of
#'   each event and the logical `mask` of the singlets; also `median` and `mad`
#'   of the ratio and `skipped`, which is `TRUE` when the file does not allow
#'   the gate.
#' @keywords internal
derive_singlet_band <- function(ex, sc, parent_mask, k = 3) {
    # Both must be present and be different columns. For an acquisition with
    # height only, FSC-A points at the height channel, the ratio would be 1 for
    # every event, and the band would have no width.
    have_both <- all(c("FSC-H", "FSC-A") %in% names(sc)) &&
        !identical(unname(sc[["FSC-H"]]), unname(sc[["FSC-A"]]))
    if (!have_both) {
        log_msg(
            "  no distinct FSC-H and FSC-A, singlet gate skipped ",
            "(all parent events retained)"
        )
        return(list(
            lo = NA_real_,
            hi = Inf,
            ratio = NULL,
            mask = parent_mask,
            skipped = TRUE
        ))
    }
    r <- ex[, sc[["FSC-H"]]] / pmax(ex[, sc[["FSC-A"]]], 1)
    rp <- r[parent_mask]
    med <- median(rp, na.rm = TRUE)
    md <- mad(rp, na.rm = TRUE)
    if (!is.finite(md) || md == 0) {
        md <- sd(rp, na.rm = TRUE)
    }
    lo <- med - k * md
    list(
        lo = lo,
        hi = Inf,
        ratio = r,
        median = med,
        mad = md,
        mask = parent_mask & r > lo,
        skipped = FALSE
    )
}

#' Where the live cells sit on a viability dye
#'
#' The tallest mode of the dye's density, which is the live cells in any
#' sample with more live cells than dead ones. The lowest substantial mode was
#' tried instead, to cover a mostly dead sample, and failed on real whole
#' blood: there the dye often shows a second live mode near zero, as tall as a
#' third of the main one, and the cut fell between the two live modes. A sample
#' with more dead than live cells is the case this misses: its live/dead valley
#' lies below the dominant mode and is not taken, and the tail gate placed
#' above that mode instead is flagged for review.
#' @param x numeric vector.
#' @return the mode, or NA with fewer than 200 finite values.
#' @keywords internal
live_mode <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) < 200L) {
        return(NA_real_)
    }
    d <- stats::density(x, n = 1024, adjust = 2)
    d$x[which.max(d$y)]
}

#' Locate the viability dye among the available markers
#'
#' Common names (Zombie, L/D, Live/Dead, 7-AAD, DAPI, PI and others) are found
#' by pattern. The marker can also be named by the user.
#' @param markers Character vector of marker names to use.
#' @param explicit The explicit.
#' @return the name of the marker, or `NA` when none is found.
#' @keywords internal
detect_viability_marker <- function(markers, explicit = NULL) {
    if (!is.null(explicit) && nzchar(explicit)) {
        if (explicit %in% markers) {
            return(explicit)
        }
        warning(
            "named viability marker '",
            explicit,
            "' not in panel; auto-detecting"
        )
    }
    pat <- "zombie|live.?dead|^l/d$|^ld$|7.?aad|dapi|viability|propidium|^pi$|sytox|dracula|cis-?platin"
    hit <- markers[grepl(pat, markers, ignore.case = TRUE)]
    if (!length(hit)) {
        return(NA_character_)
    }
    hit[1]
}

#' Apply the full gate hierarchy to one file
#'
#' Chain: all events -> leukocytes (scatter) -> single cells -> live -> CD45+.
#' Each step degrades gracefully: a missing viability dye or missing CD45 skips
#' that step with a warning rather than aborting, because a panel that lacks one
#' is still analysable.
#'
#' @param rd The rd.
#' @param cofactor Arcsinh cofactor. See [derive_cofactor()].
#' @param cfg The cfg. Default `list()`.
#' @param control_ref The control ref.
#' @param singlet_k The singlet k. Default `3`.
#' @param viability_name The viability name.
#' @param cd45_name The cd45 name. Default `"CD45"`.
#' @param transform Intensity transform from [make_transform()]. Defaults to
#'   arcsinh with `cofactor`.
#' @param overrides Optional per-marker override entries for this sample, as
#'   returned by indexing the config's `sample_overrides` block by sample id.
#'   See [sample_override()]. By default there are none.
#' @param adaptive Sweep the kernel bandwidth and try the tail and Otsu rules
#'   before falling back to a quantile, for both hierarchy gates. See
#'   [best_threshold()]. `FALSE` by default, because it moves thresholds.
#' @param dead_side `"upper"` (dead cells bright, the default: amine-reactive
#'   and DNA dyes) or `"lower"` (a live-cell dye, bright on the living).
#' @param autofix Skip a hierarchy gate whose threshold came from
#'   `quantile_fallback`, carrying its parent through unchanged. Such a gate
#'   has its retention decided by the fallback constant rather than by the
#'   data, so it keeps a fixed share of the parent whatever the sample holds.
#'   `FALSE` by default, because skipping a gate changes every count in an
#'   affected file. See `gate_needs_autofix()`.
#' @param lineage_markers markers the configuration gates on, for the scatter
#'   gate's debris test where the panel has no CD45. See
#'   [scatter_debris_test()]. NULL by default.
#' @param viability_fmo untransformed viability-dye values of the singlets of
#'   an FMO declared for the dye (`fmo_for`), or NULL. Where the dye shows no
#'   minimum it sets the cut at its 99.5th percentile: dead cells that are few
#'   and dim make no mode of their own.
#' @return list of masks, derived geometry, thresholds, and a tidy counts table
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' g <- apply_gate_hierarchy(
#'     x$reads$S01,
#'     cofactor = x$transform$params$cofactor
#' )
#' g$counts
#' @export
apply_gate_hierarchy <- function(
    rd,
    cofactor,
    cfg = list(),
    control_ref = NULL,
    singlet_k = 3,
    viability_name = NULL,
    cd45_name = "CD45",
    transform = NULL,
    overrides = NULL,
    autofix = FALSE,
    adaptive = FALSE,
    dead_side = c("upper", "lower"),
    lineage_markers = NULL,
    viability_fmo = NULL
) {
    dead_side <- match.arg(dead_side)
    mass <- identical(rd$platform, "mass")
    if (mass) {
        withr::local_options(count_scale_option(cofactor))
    }
    ex <- rd$exprs
    mc <- rd$marker_cols
    # arcsinh with the given cofactor, unless a transform from make_transform()
    # is passed. The code below is the same for both.
    tr <- transform %||% make_transform("arcsinh", cofactor = cofactor)
    tf <- function(m) tr$fn(ex[, mc[[m]]], m) # transform one marker

    # the scatter gate's debris test finds each lineage marker's minimum on the
    # analysis scale
    .cs <- cell_and_singlet_gates(
        rd,
        k = singlet_k,
        autofix = autofix,
        lineage_markers = lineage_markers,
        tf = tf
    )
    sg <- .cs$scatter
    sb <- .cs$singlet

    # A --config thresholds: entry may be a list ({threshold, tail, ...}), while
    # resolve_threshold()'s cfg_value must be a bare number; cfg_threshold()
    # unwraps it. Passing the list through unwrapped once crashed
    # resolve_threshold's is.finite() check the moment anyone tried to override
    # viability or CD45 from --config.

    # --- live gate ------------------------------------------------------------
    vmk <- detect_viability_marker(names(mc), viability_name)
    live <- sb$mask
    v_thr <- NA_real_
    v_src <- "skipped"
    v_alt_live <- NA_real_
    adjustments <- list()
    if (isTRUE(sg$fsc_source %in% c("skipped_autofix", "skipped_no_debris"))) {
        .dt <- sg$debris_test
        .was_valley <- identical(sg$fsc_not_applied_source, "valley")
        .why <- if (identical(sg$fsc_source, "skipped_no_debris")) {
            if (is.finite(.dt$below %||% NA_real_)) {
                sprintf(
                    paste(
                        "the events below it are cells, not debris: %.0f%% of",
                        "them are %s, against %.0f%% of the events above",
                        "(cells: at least 0.8 times as many)"
                    ),
                    100 * .dt$below,
                    .dt$signal,
                    100 * .dt$above
                )
            } else {
                sprintf(
                    paste(
                        "the events below it are cells, not debris: %.0f%% of",
                        "them exceed the",
                        "median of the events above on %s (cells: %s%%)"
                    ),
                    100 * .dt$share,
                    .dt$signal,
                    if (.was_valley) "25 or more" else "12.5 or more"
                )
            }
        } else {
            "nothing to test whether the events below it are debris (--auto-fix-gates)"
        }
        adjustments[["scatter"]] <- gate_adjustment_row(
            rd$sample_id,
            "leukocytes",
            "FSC-A",
            if (.was_valley) "valley" else "quantile_fallback",
            sg$fsc_not_applied,
            "skipped",
            paste0(
                if (.was_valley) {
                    "the FSC-A minimum lies between two groups of cells, not below debris: "
                } else {
                    "no FSC-A minimum between debris and cells, so the cut would be the 60th percentile, and "
                },
                .why,
                ". No cut is applied; only the outer 0.1% is trimmed"
            ),
            nrow(ex),
            sum(
                sg$fsc_log10 > sg$fsc_not_applied & sg$fsc_log10 < sg$fsc_hi,
                na.rm = TRUE
            )
        )
        log_msg(
            "  ",
            rd$sample_id,
            if (identical(sg$fsc_not_applied_source, "valley")) {
                ": the FSC-A minimum has cells below it, not debris; scatter cut skipped ("
            } else {
                ": no debris minimum in FSC-A, scatter cut skipped ("
            },
            if (identical(sg$fsc_source, "skipped_no_debris")) {
                sprintf("events below are cells, %s", .dt$signal)
            } else {
                "--auto-fix-gates"
            },
            ")"
        )
    }
    # A scatter gate that keeps under 30% of the events is said so: on files
    # already gated to cells it meant a cut between two groups of cells. Over
    # the open data sets the gates that failed this way kept 7-13%, a real
    # debris boundary in bone-marrow organoids 45-55%, and every other gate 74%
    # or more.
    if (!is.null(sg$mask) && length(sg$mask) && mean(sg$mask) < 0.30) {
        log_msg(
            "  WARNING ",
            rd$sample_id %||% "",
            ": the leukocyte scatter gate keeps ",
            round(100 * mean(sg$mask), 1),
            "% of the events (FSC-A cut ",
            round(sg$fsc_lo, 2),
            ", ",
            sg$fsc_source %||% "",
            "). Check the QC figure: on files exported after ",
            "gating, a minimum between two groups of cells can pass for the ",
            "debris boundary"
        )
    }
    if (!is.na(vmk)) {
        vx_raw <- tf(vmk)
        # Side of the dead cells. Amine-reactive and DNA dyes stain dead cells
        # brightly, and the code below is written for this case. A dye of live
        # cells (calcein-AM, for example) is bright on the living. With
        # dead_side = "lower" the same rule is applied to the negated values.
        vsign <- if (identical(dead_side, "lower")) -1 else 1
        vx <- vsign * vx_raw
        # The boundary lies above the live cells. Dead cells take up more
        # amine-reactive dye (Perfetto et al. 2006,
        # https://doi.org/10.1016/j.jim.2006.04.007), so the cut lies between
        # the dominant, live mode and a brighter one. A valley at or below the
        # live mode is a fluctuation within the live cells: in a whole-blood
        # cohort with few dead cells the deepest one lay at 0.1 and kept 3% of
        # the singlets. With the live mode as the lower limit such a dye has no
        # valley and gets the tail gate above the live cells.
        vmode <- live_mode(vx[sb$mask])
        vfloor <- if (vsign > 0) {
            max(tr$fn(0, vmk), vmode, na.rm = TRUE)
        } else {
            vmode
        }
        # A second reading for review. A minimum below the dominant mode means
        # either that the dominant mode is the dead cells, or that there is a
        # second live mode near zero, as often in whole blood. The share below
        # it would be the live share in the first case. staining_qc.csv reports
        # it beside the share kept; the plot of the dye shows which case
        # applies.
        v_alt <- if (is.finite(vmode) && vsign > 0) {
            density_valley(vx[sb$mask], floor = tr$fn(0, vmk), ceiling = vmode)
        } else {
            NA_real_
        }
        v_alt_live <- if (is.finite(v_alt)) {
            100 * mean(vx[sb$mask] < v_alt)
        } else {
            NA_real_
        }
        .cfgv <- cfg_threshold(cfg[[vmk]])
        .vfmo <- if (
            !is.null(viability_fmo) && sum(is.finite(viability_fmo)) > 100L
        ) {
            vsign * tr$fn(viability_fmo, vmk)
        }
        rr <- resolve_threshold(
            vmk,
            vx[sb$mask],
            if (!is.null(.cfgv)) vsign * .cfgv else NULL,
            .vfmo %||% control_ref[[vmk]],
            fallback_q = 0.90,
            control_kind = if (!is.null(.vfmo)) "fmo_q995" else "control_q995",
            override = {
                .ov <- sample_override(list(x = overrides), "x", vmk)
                if (!is.null(.ov) && vsign < 0) {
                    .ov$threshold <- -as.numeric(.ov$threshold)
                }
                .ov
            },
            adaptive = adaptive,
            floor = vfloor,
            # The first minimum above the live cells, not the
            # deepest. A dye can show a live mode, a dim mode of
            # damaged cells and a bright mode of dead ones. Both
            # brighter modes have taken up dye through a damaged
            # membrane (Perfetto et al. 2006), and the deepest
            # valley is often the one between them. In one well
            # of an open ICS data set it called 55% of the
            # manually dead singlets live, and their
            # non-specific staining looked like
            # cytokine-positive cells. The dim mode overlaps the
            # live one, so its valley is shallow (relative depth
            # 0.18 there, against 0.30 asked for a marker). The
            # depth asked here is therefore lower; the noise
            # test of density_valley() still applies.
            prefer = "lowest",
            tail_gate = TRUE,
            min_rel_depth = VIABILITY_MIN_REL_DEPTH
        )
        v_thr <- rr$threshold
        v_src <- rr$source
        # A cut above every singlet removes nothing: there is no dead population
        # to find, and the log says so instead of implying a gate.
        if (is.finite(v_thr) && !any(vx[sb$mask] >= v_thr, na.rm = TRUE)) {
            log_msg(
                "  viability '",
                vmk,
                "': no dead population found (the cut, ",
                v_src,
                ", lies above every singlet)"
            )
        }
        # The candidate mask is built before the gate is judged, because one of
        # the two things being judged is how much it keeps. A "below" gate on a
        # fallback threshold keeps exactly fallback_q of its parent, 90%,
        # whatever the dye did; a badly placed valley can keep almost nothing.
        # See R/gate-autofix.R.
        .live_try <- sb$mask & vx < v_thr # dead cells are the BRIGHT tail
        .fx <- gate_needs_autofix(
            v_src,
            autofix,
            kept = sum(.live_try),
            parent = sum(sb$mask)
        )
        if (isTRUE(.fx$skip)) {
            adjustments[[length(adjustments) + 1L]] <- gate_adjustment_row(
                rd$sample_id %||% NA_character_,
                "live_cells",
                vmk,
                v_src,
                vsign * v_thr,
                "skipped",
                .fx$reason,
                sum(sb$mask),
                sum(sb$mask)
            )
            v_src <- "skipped_autofix"
            v_thr <- NA_real_
            log_msg(
                "  viability '",
                vmk,
                "' gate SKIPPED (--auto-fix-gates): ",
                .fx$reason,
                " Every singlet is carried through."
            )
        } else {
            live <- .live_try
            log_msg(
                "  viability '",
                vmk,
                "' threshold ",
                round(vsign * v_thr, 2),
                " (",
                v_src,
                if (vsign < 0) "; live cells are the bright side" else "",
                ")"
            )
            if (!is.na(.fx$reason)) {
                log_msg("  NOTE live_cells: ", .fx$reason)
            }
        }
        # reported, and kept, on the dye's own scale
        if (is.finite(v_thr)) v_thr <- vsign * v_thr
    } else {
        # On mass cytometry the stain is often on a channel the panel leaves
        # unlabelled ("103Rh"), so it is not found by name. Said, not guessed:
        # the same metals also serve as DNA stain or barcode.
        .vc <- if (mass) {
            viability_metal_candidates(rd$channel_names, rd$descs)
        } else {
            character(0)
        }
        log_msg(
            "  no viability dye detected, live gate skipped",
            if (length(.vc)) {
                paste0(
                    ". Unlabelled channel(s) ",
                    paste(.vc, collapse = ", "),
                    " are on the metals of viability stains (103Rh: the ",
                    "live/dead indicator of the Maxpar Direct Immune ",
                    "Profiling Assay; 194-198Pt: cisplatin). If one holds it, ",
                    "name it with --viability-marker ",
                    .vc[1]
                )
            }
        )
    }

    # --- CD45 gate ------------------------------------------------------------
    cd45 <- live
    c_thr <- NA_real_
    c_src <- "skipped"
    cd45_x <- NULL
    cd45_or <- NULL
    if (cd45_name %in% names(mc)) {
        cd45_x <- tf(cd45_name)
        rr <- resolve_threshold(
            cd45_name,
            cd45_x[live],
            cfg_threshold(cfg[[cd45_name]]),
            control_ref[[cd45_name]],
            override = sample_override(list(x = overrides), "x", cd45_name),
            adaptive = adaptive,
            floor = tr$fn(0, cd45_name),
            # remove only CD45-negative events: CD45-dim
            # granulocytes are leukocytes too
            prefer = "lowest"
        )
        c_thr <- rr$threshold
        c_src <- rr$source
        # A CD45 cut must not divide the CD45+ cells. In whole blood CD45 has a
        # dim mode (granulocytes) and a bright one (lymphocytes). Where the
        # scatter gate has removed nearly all the debris, the only valley is the
        # one between them, and using it removes the granulocytes: in one cohort
        # 4 of 21 samples then had 4-10% granulocytes where clustering found
        # 51-70%.
        #
        # The events rejected by the scatter gate are debris and CD45-negative,
        # so they are a negative reference from the same tube. If a cut from a
        # valley leaves more than 10% of the parent between the 99.5th
        # percentile of that reference and the cut, the cut is replaced by this
        # percentile and the source says so. Only events well below the FSC
        # boundary are used, because the cells just below it carry CD45.
        .neg_ref <- cd45_negative_reference(
            cd45_x,
            !(sg$fsc_log10 < sg$fsc_lo - 0.15)
        )
        # Ion counts have a true zero, so the background is known without debris
        # to measure it on. With no density minimum every cell is on one side of
        # it.
        if (mass) {
            .neg_ref <- count_scale()$background
        }
        # A cut above the dominant mode of the live cells. Where most live cells
        # are leukocytes, such a cut excludes most of them. In a thymus the tail
        # gate (4.21) kept 7% of the live cells, because thymocytes have less
        # CD45 than mature T cells. In a Peyer's patch and in blood the lowest
        # accepted valley lay between dim and bright CD45+ cells (4.58, 4.93).
        # Each had a minimum near 0.9 below a very small negative mode. Below
        # the dominant mode the search is therefore repeated with modes down
        # to 0.5% of the tallest (as in low_peak_valley()) and 0.1% of the
        # events below the minimum; the negative events there were 0.6-0.7% of
        # the live cells. In tissue with few leukocytes, such as brain, the
        # dominant mode is the negative one, nothing lies below it, and the cut
        # stays.
        .m45 <- live_mode(cd45_x[live])
        if (
            !mass &&
                is.finite(c_thr) &&
                is.finite(.m45) &&
                c_thr > .m45 &&
                !c_src %in% c("manual", "config")
        ) {
            .vl <- density_valley(
                cd45_x[live],
                floor = tr$fn(0, cd45_name),
                ceiling = .m45,
                prefer = "lowest",
                peak_frac = 0.005,
                min_lower_frac = 0.001
            )
            if (is.finite(.vl)) {
                log_msg(
                    "  CD45 cut ",
                    round(c_thr, 2),
                    " (",
                    c_src,
                    ") lies above the dominant mode of the live cells (",
                    round(.m45, 2),
                    "); the minimum below that mode, ",
                    round(.vl, 2),
                    ", is used (",
                    round(100 * mean(cd45_x[live] > .vl), 1),
                    "% of live cells kept, against ",
                    round(100 * mean(cd45_x[live] > c_thr), 1),
                    "%)"
                )
                c_thr <- .vl
                c_src <- "valley_below_mode"
            }
        }
        .split <- cd45_cut_splits_positive(cd45_x[live], c_thr, .neg_ref)
        # The debris reference is the CD45-negative limit only where it lies
        # below the cells: in a gut digest the events below the scatter boundary
        # include leukocyte fragments that carry CD45, and their 99.5th
        # percentile (3.74) split the B cells, which are CD45-dimmer than the T
        # cells.
        if (isTRUE(.split) && !mass && is.finite(.m45) && .neg_ref >= .m45) {
            log_msg(
                "  CD45 debris reference ",
                round(.neg_ref, 2),
                " lies at or above the dominant mode of the live cells (",
                round(.m45, 2),
                "), so it is not used; the cut stays ",
                round(c_thr, 2),
                " (",
                c_src,
                ")"
            )
            .split <- FALSE
        }
        if (
            mass &&
                !c_src %in% c("manual", "config") &&
                (isTRUE(.split) || no_minimum(c_src))
        ) {
            log_msg(
                "  CD45 cut set at the background limit, ",
                MASS_BACKGROUND,
                " ion counts (",
                if (no_minimum(c_src)) {
                    "no density minimum"
                } else {
                    "the minimum would exclude CD45-dim cells"
                },
                ")"
            )
            c_thr <- .neg_ref
            c_src <- "count_background"
            .split <- FALSE
        }
        if (isTRUE(.split) && !c_src %in% c("manual", "config")) {
            log_msg(
                "  CD45 valley at ",
                round(c_thr, 2),
                " would exclude CD45-dim cells; ",
                "using the debris events' 99.5th percentile, ",
                round(.neg_ref, 2),
                ", instead"
            )
            c_thr <- .neg_ref
            c_src <- "debris_reference"
        }
        # An "above" gate on the same fallback keeps exactly 1 - fallback_q,
        # 10%. In PBMC every cell is a leukocyte, so CD45 has no negative mode
        # to find and the 10% is entirely an artefact of the constant. Judged on
        # retention too, for the reason given beside the live gate above.
        .cd45_try <- live & cd45_x > c_thr
        # Granulocytes are CD45lo in mass cytometry. The gating of the Maxpar
        # Direct Immune Profiling Assay (technical note PN 400248 B1) has no
        # CD45 gate before the immune gates: a plot of CD45 against CD66b
        # divides the live singlets into CD45+CD66b- cells and CD45lo CD66b+
        # granulocytes. In fresh whole blood (Capelle et al. 2023) the CD45
        # signal of the neutrophils reached the background in some files: 93-99%
        # of the events below 8 counts were CD66b+, and the cut at the
        # background limit removed 18-21% of the live cells in three of 50
        # files. In mass data, live events below the CD45 cut with CD66b above
        # the background limit therefore stay in the parent. In fluorescence
        # granulocytes are CD45-dim and not negative, and the cut is placed
        # below them (see above).
        if (mass && !c_src %in% c("manual", "config")) {
            .g66 <- cd45_or_marker(names(mc))
            if (!is.na(.g66)) {
                .or_mask <- ex[, mc[[.g66]]] > MASS_BACKGROUND
                .add <- live & !.cd45_try & .or_mask
                cd45_or <- list(
                    marker = .g66,
                    threshold = tr$fn(MASS_BACKGROUND, .g66),
                    mask = .or_mask
                )
                if (any(.add)) {
                    log_msg(
                        "  ",
                        sum(.add),
                        " live events (",
                        round(100 * mean(.add[live]), 2),
                        "%) below the CD45 cut carry ",
                        .g66,
                        " above ",
                        MASS_BACKGROUND,
                        " ion counts and stay in the parent: granulocytes are ",
                        "CD45lo ",
                        .g66,
                        "+ (MDIPA gating)"
                    )
                    .cd45_try <- .cd45_try | .add
                }
            }
        }
        .fx <- gate_needs_autofix(
            c_src,
            autofix,
            kept = sum(.cd45_try),
            parent = sum(live)
        )
        if (isTRUE(.fx$skip)) {
            adjustments[[length(adjustments) + 1L]] <- gate_adjustment_row(
                rd$sample_id %||% NA_character_,
                "cd45_pos",
                cd45_name,
                c_src,
                c_thr,
                "skipped",
                .fx$reason,
                sum(live),
                sum(live)
            )
            c_src <- "skipped_autofix"
            c_thr <- NA_real_
            cd45_or <- NULL
            log_msg(
                "  CD45 gate SKIPPED (--auto-fix-gates): ",
                .fx$reason,
                " Every live cell is treated as the parent."
            )
        } else {
            cd45 <- .cd45_try
            log_msg("  CD45 threshold ", round(c_thr, 2), " (", c_src, ")")
            if (!is.na(.fx$reason)) {
                log_msg("  NOTE cd45_pos: ", .fx$reason)
            }
        }
    } else {
        warning(
            "CD45 absent from this panel, all live cells treated as the parent"
        )
    }

    masks <- list(
        all_events = rep(TRUE, nrow(ex)),
        leukocytes = sg$mask,
        single_cells = sb$mask,
        live_cells = live,
        cd45_pos = cd45
    )
    parent_of <- c(
        all_events = NA,
        leukocytes = "all_events",
        single_cells = "leukocytes",
        live_cells = "single_cells",
        cd45_pos = "live_cells"
    )
    counts <- data.frame(
        sample_id = rd$sample_id,
        gate = names(masks),
        count = vapply(masks, sum, integer(1)),
        pct_of_parent = vapply(
            names(masks),
            function(g) {
                p <- parent_of[[g]]
                if (is.na(p)) {
                    100
                } else {
                    100 * sum(masks[[g]]) / max(1L, sum(masks[[p]]))
                }
            },
            numeric(1)
        ),
        pct_of_all = 100 * vapply(masks, sum, integer(1)) / nrow(ex),
        row.names = NULL
    )

    list(
        masks = masks,
        counts = counts,
        scatter_gate = sg,
        singlet = sb,
        viability_marker = vmk,
        viability_threshold = v_thr,
        viability_source = v_src,
        live_pct_if_dominant_dead = v_alt_live,
        cd45_threshold = c_thr,
        cd45_source = c_src,
        cd45_x = cd45_x,
        # mass: the CD66b condition OR-ed with the CD45 cut (list(marker,
        # threshold on the analysis scale, mask over all events)), else NULL
        cd45_or = cd45_or,
        # kept for the gate-uncertainty budget, which re-derives the live cut
        viability_x = if (!is.na(vmk)) vx_raw else NULL,
        viability_floor = if (!is.na(vmk)) vfloor else NA_real_,
        viability_sign = if (!is.na(vmk)) vsign else 1,
        cd45_floor = if (cd45_name %in% names(mc)) {
            tr$fn(0, cd45_name)
        } else {
            -Inf
        },
        cofactor = cofactor,
        # Empty on a run without --auto-fix-gates, and on any sample whose gates
        # rested on a density minimum. Collected by the caller into
        # gate_adjustments.csv so every change is named rather than inferred
        # from a count that moved.
        gate_adjustments = if (length(adjustments)) {
            do.call(rbind, adjustments)
        } else {
            NULL
        }
    )
}

#' Which declared controls may serve as the unstained reference
#'
#' A declared control is a tube kept out of the cohort statistics. That does
#' not make it unstained, and only an unstained tube can be the reference whose
#' 99.5th percentile sets the cut for every unimodal marker in its panel. Two
#' kinds of declared control are stained and are refused here:
#'
#'   - an FMO or minus-multiple tube, named in `fmo_for`. It is the reference
#'     for the markers it leaves out and is applied to those alone. As the
#'     panel-wide reference it puts every OTHER marker's cut at the top of a
#'     stained distribution. On one PBMC cohort that set CD3, CD8, NKG2D, CD56
#'     and CD16 cuts from a minus-multiple tube in 22 to 25 of 30 samples. The
#'     tube had been kept out of the way only because its panel fingerprint
#'     differed; once optional markers merged it into the samples' panel it
#'     became their reference.
#'   - any tube whose own CD45 gate finds a separable positive population, the
#'     same test that calls a biological sample stained: a full-stain tube
#'     carried for comparison, for example.
#'
#' @param candidates sample ids whose verdict marks them as possible references.
#' @param gates named list of gate results, as from [apply_gate_hierarchy()].
#' @param fmo_tubes sample ids that are FMO or minus-multiple controls.
#' @param min_cd45_pct passed to [staining_verdict()].
#' @return list(keep = sample ids usable as the reference, refused = named
#'   character vector, sample id -> reason).
#' @keywords internal
reference_controls <- function(
    candidates,
    gates,
    fmo_tubes = character(0),
    min_cd45_pct = 5
) {
    why <- vapply(
        candidates,
        function(s) {
            if (s %in% fmo_tubes) {
                return(
                    "an FMO/minus-multiple control: the reference for its fmo_for markers only"
                )
            }
            v <- staining_verdict(
                gates[[s]],
                declared_control = NA,
                min_cd45_pct = min_cd45_pct
            )
            if (identical(v$qc_status, "pass")) {
                return(sprintf(
                    "stained: its CD45 gate finds a positive population (%.1f%% of the parent)",
                    v$pct_cd45_of_live
                ))
            }
            ""
        },
        character(1)
    )
    list(keep = candidates[!nzchar(why)], refused = why[nzchar(why)])
}

#' Staining QC verdict per file
#'
#' A file that is unstained, or whose staining failed, has almost no CD45+
#' events. It is flagged and left out of the embedding, and it is still
#' reported.
#' @param gate The gate.
#' @param declared_control The declared control. Default `NA`.
#' @param min_cd45_pct The min cd45 pct. Default `5`.
#' @return list(..., qc_status, is_control, is_reference):
#'
#'   * `qc_status`: `"pass"`, `"control"` (an unstained reference tube) or
#'     `"failed"` (a biological sample whose staining or CD45 gate did not
#'     work). Controls and failed samples are both excluded.
#'   * `is_control`: TRUE only for a control tube. Use `!include` for exclusion,
#'     which covers failed samples too.
#'   * `is_reference`: the tube can also serve as the unstained reference for
#'     the thresholds of markers with one mode. Only a sample declared as a
#'     control qualifies, because the distributions of a failed sample are no
#'     negative reference. Where the sheet declares no controls
#'     (`declared = NA`), a control may be inferred.
#' @param force_include when TRUE (--include-qc-failed), a DECLARED sample (not
#'   a control) that would otherwise fail is included anyway, using whatever
#'   threshold was already computed. It is still excluded when the sample map
#'   itself says this is a control tube, that case is an unstained reference,
#'   and embedding it puts a cloud of background-only events in the shared
#'   space regardless of this flag. Only meant for the "too few samples to
#'   afford losing any" situation; the verdict text still records the forcing
#'   so it stays auditable in staining_qc.csv.
#' @param min_live_pct the assay's minimum live share of single cells, in
#'   percent, or NA (default) to report the share without judging it. A sample
#'   below it fails QC: "in case of low viability ... samples should be excluded
#'   from analysis" (den Braanker et al. 2021), which leaves the minimum to the
#'   assay. Judged only where a viability gate was applied.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' staining_verdict(x$gates$S01, declared_control = FALSE)
#' @export
staining_verdict <- function(
    gate,
    declared_control = NA,
    min_cd45_pct = 5,
    force_include = FALSE,
    min_live_pct = NA_real_
) {
    v <- cd45_verdict(gate, declared_control, min_cd45_pct, force_include)
    live <- live_share(gate)
    v$pct_live_of_singlets <- live
    v$pct_live_if_dominant_dead <- if (is.finite(live)) {
        gate$live_pct_if_dominant_dead %||% NA_real_
    } else {
        NA_real_
    }
    if (
        !identical(v$qc_status, "pass") ||
            !is.finite(min_live_pct) ||
            !is.finite(live) ||
            live >= min_live_pct
    ) {
        return(v)
    }
    # Low viability says nothing about whether the tube is an unstained control,
    # so a sample below the minimum fails and is never promoted to reference.
    low <- sprintf(
        "low viability (%.1f%% of single cells live < %g%%)",
        live,
        min_live_pct
    )
    if (force_include && identical(declared_control, FALSE)) {
        v$verdict <- paste0(
            v$verdict,
            "; ",
            low,
            " - included anyway (--include-qc-failed)"
        )
        return(v)
    }
    v$verdict <- paste0(low, " - FAILED")
    v$qc_status <- "failed"
    v$include <- FALSE
    v$is_control <- FALSE
    v$is_reference <- FALSE
    v
}

#' The live share of single cells, where a viability gate was applied
#'
#' What the gate kept, so a sample whose dead cells form the dye's tallest mode
#' reads as mostly live (see [live_mode()]). The gate's
#' `live_pct_if_dominant_dead` is the second reading for that case.
#' @param gate a gate result from [apply_gate_hierarchy()].
#' @return percent, or NA where no viability gate was applied.
#' @keywords internal
live_share <- function(gate) {
    if (
        is.null(gate$viability_source) ||
            startsWith(as.character(gate$viability_source), "skipped")
    ) {
        return(NA_real_)
    }
    gate$counts$pct_of_parent[gate$counts$gate == "live_cells"][1]
}

# The relative depth a viability-dye minimum needs (0.30 for a marker; see
# density_valley()). Damaged cells form a dim mode that overlaps the live one,
# and the valley between them was 0.18 deep on an open ICS data set whose
# manual live gate ended in it, and 0.18 between the live and dead cells of
# an open mouse lung digest. The noise test of density_valley() still applies.
VIABILITY_MIN_REL_DEPTH <- 0.12

#' Samples whose live share stands apart from the rest of their panel
#'
#' A live gate can resolve a valid minimum and still be in the wrong
#' place: where a viability dye shows a dim mode of damaged cells between the
#' live and the dead ones, a cut above the dim mode calls the damaged cells
#' live, and nothing about that sample alone says so. Its live share then
#' differs from the other samples stained with the same panel, which is what
#' this checks. A real difference in viability gives the same flag, so it is
#' a flag for the dye's plot, not a correction.
#'
#' Samples are compared within a panel and a tissue. Digests of lung, brain
#' and gut hold more dead cells than blood or spleen: on an open mouse data
#' set the spleens were 90% live against 58-85% for lungs and 65-70% for
#' brains recorded with them, and compared across tissues all four spleens
#' were flagged.
#'
#' The default of 15 points was set on the error this check is for: the cut
#' above the damaged cells put one well of an open ICS set 23 points away
#' (91% live against 68%), where the correct wells were within 0.7. Within one
#' panel and tissue, the blood, PBMC and organoid sets of the open data lay
#' within 1.6 points of their median. Tissue digests vary more: of four mouse
#' lungs one lay 15.1 points from their median and is flagged, a real
#' difference in viability as far as the data show.
#' @param live live share of singlets per sample, percent (NA where no gate).
#' @param panel panel per sample; samples are compared within a panel.
#' @param tissue tissue per sample, or NULL; with it, samples are compared
#'   within a panel and a tissue.
#' @param max_diff points of difference from the group's median beyond which
#'   a sample is flagged. Default 15.
#' @return logical per sample; NA where there is no value or the group has
#'   fewer than three samples with one.
#' @keywords internal
live_share_outliers <- function(
    live,
    panel = rep("all", length(live)),
    tissue = NULL,
    max_diff = 15
) {
    out <- rep(NA, length(live))
    grp <- if (is.null(tissue)) {
        as.character(panel)
    } else {
        paste(
            panel,
            ifelse(is.na(tissue), "", as.character(tissue)),
            sep = "\r"
        )
    }
    for (p in unique(grp)) {
        ix <- which(grp == p & is.finite(live))
        if (length(ix) < 3L) {
            next
        }
        out[ix] <- abs(live[ix] - stats::median(live[ix])) > max_diff
    }
    out
}

#' The CD45 half of [staining_verdict()]
#' @inheritParams staining_verdict
#' @return as [staining_verdict()], without `pct_live_of_singlets`.
#' @keywords internal
cd45_verdict <- function(
    gate,
    declared_control = NA,
    min_cd45_pct = 5,
    force_include = FALSE
) {
    pct <- gate$counts$pct_of_parent[gate$counts$gate == "cd45_pos"]
    # A sample map that says FALSE is a positive assertion: this is a biological
    # sample. Failures below are then failures, not discovered controls.
    may_reference <- !identical(declared_control, FALSE)
    if (isTRUE(declared_control)) {
        return(list(
            pct_cd45_of_live = pct,
            verdict = "declared control - reference only",
            qc_status = "control",
            include = FALSE,
            is_control = TRUE,
            is_reference = TRUE
        ))
    }
    force <- force_include && !may_reference

    # A CD45 threshold from the quantile fallback is no evidence of a positive
    # population. The share above a quantile q is always 1 - q, so testing it
    # against a minimum would pass every unstained file. The absence of a CD45
    # mode is itself the finding.
    if (identical(gate$cd45_source, "quantile_fallback")) {
        if (force) {
            return(list(
                pct_cd45_of_live = pct,
                verdict = paste(
                    "no separable CD45+ mode (threshold from quantile",
                    "fallback) - included anyway (--include-qc-failed);",
                    "pct_of_cd45_pos for this sample carries NO evidence,",
                    "treat it with caution"
                ),
                qc_status = "pass",
                include = TRUE,
                is_control = FALSE,
                is_reference = FALSE
            ))
        }
        return(list(
            pct_cd45_of_live = pct,
            verdict = paste0(
                "no separable CD45+ mode (threshold from quantile fallback) - ",
                if (may_reference) {
                    "treated as unstained/control"
                } else {
                    "FAILED (declared a sample, not a control)"
                }
            ),
            qc_status = if (may_reference) "control" else "failed",
            include = FALSE,
            is_control = may_reference,
            is_reference = may_reference
        ))
    }
    if (identical(gate$cd45_source, "skipped")) {
        return(list(
            pct_cd45_of_live = pct,
            verdict = "CD45 absent from panel - staining QC not applicable",
            qc_status = "pass",
            include = TRUE,
            is_control = FALSE,
            is_reference = FALSE
        ))
    }

    if (!is.finite(pct) || pct < min_cd45_pct) {
        if (force) {
            return(list(
                pct_cd45_of_live = pct,
                verdict = sprintf(
                    paste(
                        "unstained/failed (%.2f%% CD45+ < %g%%) -",
                        "included anyway (--include-qc-failed)"
                    ),
                    pct,
                    min_cd45_pct
                ),
                qc_status = "pass",
                include = TRUE,
                is_control = FALSE,
                is_reference = FALSE
            ))
        }
        return(list(
            pct_cd45_of_live = pct,
            verdict = sprintf(
                "unstained/failed (%.2f%% CD45+ < %g%%) - %s",
                pct,
                min_cd45_pct,
                if (may_reference) {
                    "excluded"
                } else {
                    "FAILED (declared a sample, not a control)"
                }
            ),
            qc_status = if (may_reference) "control" else "failed",
            include = FALSE,
            is_control = may_reference,
            is_reference = may_reference
        ))
    }
    list(
        pct_cd45_of_live = pct,
        verdict = "stained sample - included",
        qc_status = "pass",
        include = TRUE,
        is_control = FALSE,
        is_reference = FALSE
    )
}

# =============================================================================

#' The live share of a sample's CD45+ singlets
#'
#' The fraction of CD45+ single cells that passed the viability gate:
#' `sum(cd45_pos) / sum(single_cells & cd45_x > cd45_threshold)` (OR the
#' granulocyte condition of mass data, [cd45_parent_pass()]). It turns a
#' share of live CD45+ cells into a share of all CD45+ cells, the denominator
#' a haemogram's WBC describes. 1 when no viability gate was applied, NA when
#' it cannot be formed.
#'
#' @param g one sample's gate object from [apply_gate_hierarchy()].
#' @return a number in (0, 1], or NA.
#' @keywords internal
live_share_of_cd45 <- function(g) {
    if (is.null(g) || is.null(g$masks$cd45_pos)) {
        return(NA_real_)
    }
    if (!is.finite(g$viability_threshold %||% NA_real_)) {
        return(1)
    }
    if (is.null(g$cd45_x) || !is.finite(g$cd45_threshold %||% NA_real_)) {
        den <- sum(g$masks$single_cells)
    } else {
        den <- sum(
            g$masks$single_cells &
                cd45_parent_pass(g$cd45_x, g$cd45_threshold, g$cd45_or),
            na.rm = TRUE
        )
    }
    if (!den) {
        return(NA_real_)
    }
    sum(g$masks$cd45_pos) / den
}


#' The side of the viability dye the dead cells are on
#'
#' `upper` (dead cells bright) unless declared otherwise. A viability marker
#' named on the command line that is not a known dead-cell dye, with no side
#' declared, is gated as `upper` with a warning, because a live-cell dye gated
#' that way keeps the dead cells and removes the living.
#'
#' @param declared `--viability-dead-side`, or NULL.
#' @param named `--viability-marker`, or NULL.
#' @return "upper" or "lower".
#' @keywords internal
viability_dead_side <- function(declared = NULL, named = NULL) {
    if (!is.null(declared) && nzchar(declared)) {
        d <- tolower(trimws(declared))
        if (!d %in% c("upper", "lower")) {
            stop(
                "--viability-dead-side must be 'upper' or 'lower', not '",
                declared,
                "'",
                call. = FALSE
            )
        }
        return(d)
    }
    # Amine-reactive fixable dyes go by many names: LIVE/DEAD Aqua or Blue,
    # Zombie, Ghost Dye, eFluor fixable viability dye (FVD), or just "Aqua
    # Amine".
    dead_dyes <- paste0(
        "zombie|live.?dead|\\bl.?d\\b|7.?aad|dapi|propidium|^pi$|sytox|dra(q|cula)|fixable|viability|\\bfvd|aqua|amine|ghost|cis-?platin|^(pt|rh)[0-9]{3}$"
    )
    if (
        !is.null(named) &&
            nzchar(named) &&
            !grepl(dead_dyes, named, ignore.case = TRUE)
    ) {
        log_msg(
            "  WARNING viability marker '",
            named,
            "' is not a known dead-cell dye; gated with dead cells on the ",
            "BRIGHT side. For a live-cell dye pass --viability-dead-side lower"
        )
    }
    "upper"
}

#' Whether each lineage marker stained in each sample
#'
#' The staining verdict looks at CD45 and viability only. If the CD3 stain of a
#' sample fails, its T-cell populations are reported at almost 0%. The data
#' cannot show whether the stain failed or the sample has almost no T cells, so
#' the flag removes nothing. The populations are reported and tested as
#' measured, and the user decides from the gating pages whether to exclude the
#' sample.
#'
#' For every marker that a population requires `above`, the function takes the
#' share of the sample's CD45+ cells above a reference cut. The reference is the
#' median of the cuts that lie at a density minimum in the samples of the panel,
#' without the controls. A sample is flagged when both conditions hold:
#'
#' * its own cut has no density minimum (taken from other samples, a tail gate
#'   or a fixed quantile), or its minimum lies more than `z_low` robust SDs
#'   below the other minima of the panel (the `scale_outlier` rule of
#'   `thresholds_used.csv`, MAD at least 0.25);
#' * its share above the reference is less than `1 / ratio` of the cohort
#'   median, and that median is at least `min_cohort_pct`.
#'
#' The share above the sample's own cut is reported as `pct_above_cut` and does
#' not decide, because a tail gate can lie above the positive cells of a stain
#' that worked. In whole blood this happened with CD16 on neutrophils in five
#' samples.
#'
#' @param pops per-sample scoring results (tmat, thresholds, details).
#' @param gates per-sample gate objects.
#' @param spec resolved specification.
#' @param controls declared control sample ids, left out of the reference cut
#'   and the cohort median.
#' @param panel optional named vector, sample id to panel; the reference cut is
#'   taken within a panel. Default: one panel.
#' @param ratio how many times below the cohort median counts as absent.
#'   Default 10.
#' @param min_cohort_pct smallest cohort median share for a marker to be
#'   judged. Default 1.
#' @param min_resolved fewest density-minimum cuts in a panel for a reference;
#'   with fewer the marker is not judged in that panel. Default 3.
#' @param z_low robust z below which a sample's own density-minimum cut is not
#'   taken as evidence of staining. Default 3.5.
#' @return data.frame(sample_id, marker, pct_above_cut, cut_source,
#'   cut_low_outlier, reference_cut, pct_above_reference, cohort_median_pct,
#'   suspect_failed_stain), or NULL.
#' @keywords internal
lineage_staining_check <- function(
    pops,
    gates,
    spec,
    controls = character(0),
    panel = NULL,
    ratio = 10,
    min_cohort_pct = 1,
    min_resolved = 3L,
    z_low = 3.5
) {
    above <- unique(unlist(lapply(spec, function(d) {
        dd <- d[setdiff(names(d), c("any_of", "parent"))]
        names(dd)[vapply(dd, function(v) identical(v, "above"), logical(1))]
    })))
    above <- above[!is_derived_key(above)] # a projection, not a stain
    no_min_sources <- c(
        "peer_median",
        "quantile_fallback",
        "tailgate",
        "tailgate_upper",
        "tailgate_lower"
    )
    rows <- list()
    for (s in names(pops)) {
        P <- pops[[s]]
        m <- gates[[s]]$masks$cd45_pos
        if (is.null(P$tmat) || is.null(m) || !sum(m)) {
            next
        }
        for (k in intersect(above, colnames(P$tmat))) {
            thr <- P$thresholds[[k]] %||% NA_real_
            if (!is.finite(thr)) {
                next
            }
            rows[[length(rows) + 1L]] <- data.frame(
                sample_id = s,
                marker = k,
                threshold = thr,
                pct_above_cut = 100 * mean(P$tmat[m, k] > thr),
                cut_source = as.character(
                    P$details[[k]]$source %||% NA_character_
                ),
                stringsAsFactors = FALSE
            )
        }
    }
    if (!length(rows)) {
        return(NULL)
    }
    d <- do.call(rbind, rows)
    d$panel <- if (is.null(panel)) "all" else as.character(panel[d$sample_id])
    d$panel[is.na(d$panel)] <- "all"
    resolved <- !d$cut_source %in% no_min_sources &
        !is.na(d$cut_source) &
        !d$sample_id %in% controls
    key <- paste(d$panel, d$marker, sep = "\r")
    ref <- vapply(
        split(seq_len(nrow(d)), key),
        function(i) {
            v <- d$threshold[i][resolved[i]]
            if (length(v) >= min_resolved) stats::median(v) else NA_real_
        },
        numeric(1)
    )
    d$reference_cut <- as.numeric(ref[key])
    # A density-minimum cut far below the panel's other ones (leave-one-out
    # median and MAD, as for scale_outlier) is a split inside the negatives.
    d$cut_low_outlier <- FALSE
    for (i in which(resolved)) {
        j <- which(key == key[i] & resolved)
        j <- j[j != i]
        if (length(j) < min_resolved - 1L) {
            next
        }
        o <- d$threshold[j]
        d$cut_low_outlier[i] <- (d$threshold[i] - stats::median(o)) /
            max(stats::mad(o), 0.25) <
            -z_low
    }
    d$pct_above_reference <- NA_real_
    for (i in which(is.finite(d$reference_cut))) {
        s <- d$sample_id[i]
        d$pct_above_reference[i] <- 100 *
            mean(
                pops[[s]]$tmat[gates[[s]]$masks$cd45_pos, d$marker[i]] >
                    d$reference_cut[i]
            )
    }
    peers <- !d$sample_id %in% controls & is.finite(d$pct_above_reference)
    med <- vapply(
        split(d$pct_above_reference[peers], key[peers]),
        stats::median,
        numeric(1)
    )
    d$cohort_median_pct <- round(as.numeric(med[key]), 3)
    d$suspect_failed_stain <- (d$cut_source %in%
        no_min_sources |
        d$cut_low_outlier) &
        is.finite(d$cohort_median_pct) &
        d$cohort_median_pct >= min_cohort_pct &
        is.finite(d$pct_above_reference) &
        d$pct_above_reference < d$cohort_median_pct / ratio &
        !d$sample_id %in% controls
    d$pct_above_cut <- round(d$pct_above_cut, 4)
    d$pct_above_reference <- round(d$pct_above_reference, 4)
    d$reference_cut <- round(d$reference_cut, 4)
    d[, c(
        "sample_id",
        "marker",
        "pct_above_cut",
        "cut_source",
        "cut_low_outlier",
        "reference_cut",
        "pct_above_reference",
        "cohort_median_pct",
        "suspect_failed_stain"
    )]
}

#' Markers a population needs above its cut that are positive in no sample
#'
#' A defining marker cut above its stained cells in every sample empties
#' every population that needs it, and per sample that only shows as a cut
#' flagged for review. On one public mass cytometry data set the CD3 tail gate
#' sat above every event in all eight files and the T cells came out at 0%.
#' A marker no cell of the run carries looks the same, so the message names
#' both readings.
#'
#' A sample counts as negative for the marker when fewer events than the
#' limit of detection (`--lod-events`, the count the population tables use)
#' lie above its cut. A share of CD45+ cells would not do: rare populations
#' that are really there sit at 0.6-0.7% of CD45+ cells at most in some open
#' data sets (GL7+ germinal-centre B cells in a mouse spleen, FceRIa+
#' basophils), and CD34+ progenitors in blood are rarer still, while the
#' failure this check is for left no event at all above the cut.
#' @param lst [lineage_staining_check()] result.
#' @param controls control sample ids, left out.
#' @param n_cd45 named integer vector, CD45+ events per sample, or NULL. A
#'   sample without a count counts as negative only with no event above.
#' @param lod_events events above the cut under which a sample counts as
#'   negative. Default 20, as `--lod-events`.
#' @param markers markers to judge, or NULL for all. The pipeline passes the
#'   markers some population needs above a cut on all cells: a marker cut
#'   only within a parent (a cytokine within CD4 T cells) is rare among all
#'   cells by nature, and its all-cell cut is used by no population. On an
#'   open ICS data set IL2 was flagged although its within-parent cuts agreed
#'   with the authors' gates.
#' @return data.frame(marker, n_samples, max_pct, sources), one row per such
#'   marker; zero rows when there is none.
#' @keywords internal
markers_positive_nowhere <- function(
    lst,
    controls = character(0),
    n_cd45 = NULL,
    lod_events = 20L,
    markers = NULL
) {
    empty <- data.frame(
        marker = character(0),
        n_samples = integer(0),
        max_pct = numeric(0),
        sources = character(0),
        stringsAsFactors = FALSE
    )
    if (is.null(lst) || !nrow(lst)) {
        return(empty)
    }
    d <- lst[
        !lst$sample_id %in% controls & is.finite(lst$pct_above_cut),
        ,
        drop = FALSE
    ]
    if (!is.null(markers)) {
        d <- d[d$marker %in% markers, , drop = FALSE]
    }
    if (!nrow(d)) {
        return(empty)
    }
    n <- if (is.null(n_cd45)) {
        rep(NA_real_, nrow(d))
    } else {
        unname(n_cd45[as.character(d$sample_id)])
    }
    ev <- d$pct_above_cut / 100 * as.numeric(n)
    d$negative <- ifelse(is.finite(ev), ev < lod_events, d$pct_above_cut <= 0)
    rows <- lapply(split(d, d$marker), function(x) {
        if (!all(x$negative)) {
            return(NULL)
        }
        tb <- table(x$cut_source)
        data.frame(
            marker = x$marker[1],
            n_samples = nrow(x),
            max_pct = round(max(x$pct_above_cut), 3),
            sources = paste0(
                names(tb),
                " in ",
                as.integer(tb),
                collapse = ", "
            ),
            stringsAsFactors = FALSE
        )
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (!length(rows)) empty else do.call(rbind, rows)
}

#' The cells no definition describes, and whether they look like granulocytes
#'
#' A PBMC preparation can contain low-density granulocytes. If the configuration
#' has no granulocyte definition, they are counted in the remainder ("Other
#' CD45+") or in a definition that does not exclude them, and they are part of
#' the CD45+ denominator of every percentage. The table gives, per sample, the
#' share of the remainder among CD45+ cells and its median log10 SSC-A beside
#' that of the labelled cells.
#' @param pops per-sample scoring results (labels).
#' @param gates per-sample gate objects (scatter values, CD45+ mask).
#' @return data.frame, or NULL.
#' @keywords internal
unlabelled_cells_table <- function(pops, gates) {
    rows <- lapply(names(pops), function(s) {
        lab <- pops[[s]]$scored$labels
        g <- gates[[s]]
        m <- g$masks$cd45_pos
        ssc <- g$scatter_gate$ssc_log10
        # mass cytometry has no side scatter; its second axis is the event
        # length
        if (identical(g$scatter_gate$platform, "mass")) {
            ssc <- rep(NA_real_, length(m))
        }
        if (
            is.null(lab) ||
                is.null(m) ||
                is.null(ssc) ||
                length(lab) != length(m)
        ) {
            return(NULL)
        }
        rest <- m & lab %in% catch_all_label()
        named <- m & !is.na(lab) & !rest
        data.frame(
            sample_id = s,
            pct_unlabelled = 100 * sum(rest) / max(1L, sum(m)),
            median_log10_ssc_unlabelled = if (sum(rest)) {
                stats::median(ssc[rest])
            } else {
                NA_real_
            },
            median_log10_ssc_labelled = if (sum(named)) {
                stats::median(ssc[named])
            } else {
                NA_real_
            },
            stringsAsFactors = FALSE
        )
    })
    d <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
    if (is.null(d)) {
        return(NULL)
    }
    d$ssc_ratio <- 10^(d$median_log10_ssc_unlabelled -
        d$median_log10_ssc_labelled)
    d[, c(
        "pct_unlabelled",
        "median_log10_ssc_unlabelled",
        "median_log10_ssc_labelled",
        "ssc_ratio"
    )] <-
        lapply(
            d[, c(
                "pct_unlabelled",
                "median_log10_ssc_unlabelled",
                "median_log10_ssc_labelled",
                "ssc_ratio"
            )],
            round,
            3
        )
    d
}

#' Marker pairs the configuration keeps apart
#'
#' Two markers A and B are kept apart when all of these hold:
#'
#' * one population needs A above and B below, and another B above and A below,
#'   both cut on all cells (T cells CD3+ CD19-, B cells CD19+ CD3-);
#' * the two populations descend from different top-level populations;
#' * no population needs both markers above;
#' * no definition needs one of the two above and leaves the other free.
#'
#' Subsets of one lineage are not kept apart: CD4+ CD8+ thymocytes are cells.
#' The same holds for markers that split subsets, such as CD19 and CD27, because
#' memory B cells are CD19+ CD27+. CD14 and HLA-DR are not kept apart either:
#' most classical monocytes are HLA-DR+ (91 to 99.5% of them in the open PBMC
#' sets), and monocytic MDSC are the CD14+ cells with low HLA-DR (Bronte et al.
#' 2016, doi:10.1038/ncomms12150).
#' @param spec resolved specification.
#' @return a two-column character matrix (a, b), one row per pair; zero rows
#'   when there is none.
#' @keywords internal
lineages_kept_apart <- function(spec) {
    cs <- attr(spec, "cut_scope") %||% list()
    side <- function(P, v) {
        d <- spec[[P]]
        d <- d[setdiff(names(d), c("any_of", "parent"))]
        k <- names(d)[vapply(d, function(z) identical(z, v), logical(1))]
        k <- k[!is_derived_key(k)]
        k[vapply(
            k,
            function(m) is.na(cs[[P]][[m]] %||% NA_character_),
            logical(1)
        )]
    }
    par <- attr(spec, "parents") %||% character(0)
    root <- function(P) {
        seen <- P
        while (!is.na(par[P] %||% NA_character_) && !par[[P]] %in% seen) {
            P <- par[[P]]
            seen <- c(seen, P)
        }
        P
    }
    pr <- list()
    for (P in names(spec)) {
        up <- side(P, "above")
        dn <- side(P, "below")
        r <- root(P)
        for (a in up) {
            for (b in dn) {
                pr[[length(pr) + 1L]] <- c(a, b, r)
            }
        }
    }
    empty <- matrix(character(0), 0, 2, dimnames = list(NULL, c("a", "b")))
    if (!length(pr)) {
        return(empty)
    }
    pr <- do.call(rbind, pr)
    keep <- vapply(
        seq_len(nrow(pr)),
        function(i) {
            pr[i, 1] < pr[i, 2] &&
                any(
                    pr[, 1] == pr[i, 2] &
                        pr[, 2] == pr[i, 1] &
                        pr[, 3] != pr[i, 3]
                )
        },
        logical(1)
    )
    if (!any(keep)) {
        return(empty)
    }
    both <- unique(pr[keep, 1:2, drop = FALSE])
    # A definition that needs one of the two above and does not exclude the
    # other holds events above both: classical monocytes CD14+ with HLA-DR free
    # hold CD14+ HLA-DR+ cells, although HLA-DR-low monocytes (CD14+ HLA-DR-)
    # and non-classical monocytes (HLA-DR+ CD14-) exclude each other. At any
    # scope: memory B cells with CD27 cut within B cells still say so.
    together <- vapply(
        seq_len(nrow(both)),
        function(i) {
            any(vapply(
                spec,
                function(d) {
                    x <- d[[both[i, 1]]]
                    y <- d[[both[i, 2]]]
                    (identical(x, "above") || identical(y, "above")) &&
                        !identical(x, "below") &&
                        !identical(y, "below")
                },
                logical(1)
            ))
        },
        logical(1)
    )
    both <- both[!together, , drop = FALSE]
    if (!nrow(both)) {
        return(empty)
    }
    colnames(both) <- c("a", "b")
    both
}

#' Events above the cuts of markers the configuration keeps apart
#'
#' Events positive for two lineages the populations exclude from each other
#' (CD3 and CD19, CD3 and CD66) are cell conjugates, doublets the singlet gate
#' missed, large autofluorescent cells that unmixing did not resolve, or a
#' cell type the configuration does not define (CD3+ NK1.1+ NKT cells). In an
#' open spectral data set of mouse lung, 1.7-2.5% of CD45+ events were above
#' the cuts of three or more of CD3, CD19, Siglec F, Ly-6G and NK1.1, 80-85%
#' of them saturated in side scatter, against 0.02-0.03% in spleen and brain.
#' Each population of such a pair excludes the other marker, so these events
#' fall outside both, and they can set a density minimum on all cells. Nothing
#' is removed: what they are is for the analyst to judge.
#' @param pops per-sample scoring results (tmat, thresholds).
#' @param gates per-sample gate objects.
#' @param spec resolved specification.
#' @param saturated optional named list, sample id to a logical vector over
#'   the rows of `tmat`, TRUE for events saturated in scatter.
#'
#' A cut placed without a density minimum (a tail gate, the background floor
#' of ion counts) can lie in the negatives' tail, and the events above two
#' such cuts are then negatives, not cells carrying both markers: on the open
#' mass cytometry sets 8-31% of events were above the CD3 and CD14 or CD66
#' cuts where those were tail gates or the floor of 10 counts. So the share is
#' also given over the pairs whose two cuts lie at a density minimum or come
#' from a control (`pct_two_plus_measured`), and only that share is judged.
#' @return data.frame(sample_id, n_cd45, pct_two_plus, pct_three_plus,
#'   top_pair, pct_top_pair, pct_two_plus_measured, cuts_not_measured,
#'   pct_scatter_saturated), or NULL when the configuration keeps no markers
#'   apart. `pct_two_plus`: percent of CD45+ events above the cuts of both
#'   markers of at least one such pair; `pct_three_plus`: above the cuts of
#'   three or more markers that are each kept apart from another marker the
#'   event is positive for; `pct_two_plus_measured`: as `pct_two_plus`, over
#'   the pairs whose cuts both lie at a density minimum or come from a
#'   control (NA when there is none); `cuts_not_measured`: the markers of the
#'   pairs whose cut does not; `pct_scatter_saturated`: percent of the
#'   `pct_two_plus` events saturated in scatter.
#' @keywords internal
lineage_conflicts <- function(pops, gates, spec, saturated = NULL) {
    pr <- lineages_kept_apart(spec)
    if (!nrow(pr)) {
        return(NULL)
    }
    rows <- list()
    for (s in names(pops)) {
        P <- pops[[s]]
        m <- gates[[s]]$masks$cd45_pos
        if (is.null(P$tmat) || is.null(m) || !sum(m)) {
            next
        }
        thr <- P$thresholds
        ok <- pr[, "a"] %in%
            colnames(P$tmat) &
            pr[, "b"] %in% colnames(P$tmat) &
            vapply(
                pr[, "a"],
                function(k) is.finite(thr[[k]] %||% NA_real_),
                logical(1)
            ) &
            vapply(
                pr[, "b"],
                function(k) is.finite(thr[[k]] %||% NA_real_),
                logical(1)
            )
        p <- pr[ok, , drop = FALSE]
        if (!nrow(p)) {
            next
        }
        mk <- unique(c(p[, "a"], p[, "b"]))
        pos <- vapply(
            mk,
            function(k) {
                v <- P$tmat[m, k]
                is.finite(v) & v > thr[[k]]
            },
            logical(sum(m))
        )
        pos <- matrix(pos, ncol = length(mk), dimnames = list(NULL, mk))
        hit <- vapply(
            seq_len(nrow(p)),
            function(i) pos[, p[i, "a"]] & pos[, p[i, "b"]],
            logical(nrow(pos))
        )
        hit <- matrix(hit, ncol = nrow(p))
        any2 <- rowSums(hit) > 0
        # markers that conflict with another positive marker of the same event
        inv <- matrix(FALSE, nrow(pos), length(mk), dimnames = list(NULL, mk))
        for (i in seq_len(nrow(p))) {
            inv[hit[, i], p[i, "a"]] <- TRUE
            inv[hit[, i], p[i, "b"]] <- TRUE
        }
        n_inv <- rowSums(inv)
        src <- vapply(
            mk,
            function(k) as.character(P$details[[k]]$source %||% NA_character_),
            character(1)
        )
        meas <- !is.na(src) &
            (grepl("^valley", src) | src == "otsu" | control_anchored(src))
        names(meas) <- mk
        pm <- meas[p[, "a"]] & meas[p[, "b"]]
        sh <- colMeans(hit)
        top <- which.max(sh)
        sat <- saturated[[s]]
        rows[[length(rows) + 1L]] <- data.frame(
            sample_id = s,
            n_cd45 = sum(m),
            pct_two_plus = round(100 * mean(any2), 3),
            pct_three_plus = round(100 * mean(n_inv >= 3), 3),
            top_pair = paste(p[top, "a"], p[top, "b"], sep = " & "),
            pct_top_pair = round(100 * sh[top], 3),
            pct_two_plus_measured = if (any(pm)) {
                round(100 * mean(rowSums(hit[, pm, drop = FALSE]) > 0), 3)
            } else {
                NA_real_
            },
            cuts_not_measured = paste(mk[!meas], collapse = ", "),
            pct_scatter_saturated = if (
                !is.null(sat) && length(sat) == length(m) && any(any2)
            ) {
                round(100 * mean(sat[m][any2]), 1)
            } else {
                NA_real_
            },
            stringsAsFactors = FALSE
        )
    }
    if (!length(rows)) {
        return(NULL)
    }
    do.call(rbind, rows)
}
