# Fluorescence-minus-one reference controls
#
# An unstained tube shows where autofluorescence ends. In a stained sample the
# negative population of a channel is higher and wider, because the other
# fluorochromes spill into it, so a cut from an unstained tube is too low. A
# fluorescence-minus-one (FMO) control is the full panel without one reagent.
# Its distribution in that channel is the negative population with the spreading
# of the real samples.
#
# The cut is a fixed high quantile of the control. The distance between it and
# the cut from the sample's own density is reported in units of the uncertainty
# of the threshold. A valley within one unit of the FMO is supported by it. A
# valley three units above it calls positive cells background.
#
# Two optional columns of the sample map declare a control:
# * fmo_for: comma-separated markers for which this file is the FMO.
# * control_group: the samples to which the control applies. Without it the
#   control applies to every sample of its panel, with it only to samples with
#   the same value. Reagent lots and settings change between batches, so an FMO
#   of one batch may not fit another.

#' Parse the `fmo_for` column into a marker-to-file map
#'
#' @param smap the sample map, or NULL
#' @return a data.frame with one row per (file, marker) the file controls for,
#'   carrying `sample_id`, `marker`, `control_group`, and `control_kind`
#'   (`minus_one` where the file leaves out a single reagent, `minus_multiple`
#'   where it leaves out several) with `n_markers_in_file`; NULL when no FMO
#'   is declared
#' @examples
#' sheet <- data.frame(
#'     sample_id = c("S01", "S02", "FMO_CD38", "FMO_PD1"),
#'     fmo_for = c(NA, NA, "CD38", "PD-1")
#' )
#' parse_fmo_map(sheet)
#' @export
parse_fmo_map <- function(smap) {
    if (is.null(smap) || !"fmo_for" %in% names(smap)) {
        return(NULL)
    }
    v <- trimws(as.character(smap$fmo_for))
    keep <- which(!is.na(v) & nzchar(v))
    if (!length(keep)) {
        return(NULL)
    }
    sid <- smap$sample_id %||% smap$well %||% smap$file
    grp <- if ("control_group" %in% names(smap)) {
        trimws(as.character(smap$control_group))
    } else {
        rep(NA_character_, nrow(smap))
    }
    rows <- lapply(keep, function(i) {
        mk <- trimws(strsplit(v[i], ",")[[1]])
        mk <- mk[nzchar(mk)]
        if (!length(mk)) {
            return(NULL)
        }
        data.frame(
            sample_id = as.character(sid[i]),
            marker = mk,
            control_group = grp[i],
            stringsAsFactors = FALSE
        )
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (!length(rows)) {
        return(NULL)
    }
    out <- do.call(rbind, rows)
    rownames(out) <- NULL

    # Minus one or minus many. In an FMO one reagent is left out, so the channel
    # has the spreading of the real samples (Roederer 2001, Cytometry 45:194).
    # In a tube with twelve reagents left out, the other eleven do not spill
    # into the channel either. Its negative population is narrower and the cut
    # is too low. The kind is recorded per file and is part of the `source` of
    # the threshold.
    per_file <- table(out$sample_id)
    out$control_kind <- ifelse(
        per_file[out$sample_id] > 1L,
        "minus_multiple",
        "minus_one"
    )
    out$n_markers_in_file <- as.integer(per_file[out$sample_id])
    out
}

#' Check a control and derive a cut from it
#'
#' Two problems of a cut taken from a control are handled.
#'
#' Bright events in the control. If about one percent of the events are
#' aggregates, dead cells or a remaining stained population, the 99.5th
#' percentile lies among them and not at the edge of the negative population. In
#' one channel of a fluorescence-minus-multiple control the 95th percentile was
#' 1.04 and the 99.5th 5.60, above the 99th percentile of the full stain. Where
#' the tail is a separate population (a density minimum above the control's
#' mode), the robust estimate of [tail_threshold()] is used. A broad tail of
#' spreading belongs to the negative population, and the quantile is kept.
#'
#' A control that is not dimmer than the sample. A minus control must be dimmer
#' in the channel it leaves out. If it is brighter, the tube, the sheet or the
#' unmixing is wrong, and its cut would remove a real population. The two
#' negative modes are compared in units of the sample's own spread. A control
#' that fails is reported and not used, and the cut is taken from the sample's
#' own data.
#'
#' @param control_x transformed control values in this channel.
#' @param sample_x transformed sample values in the same channel, used only to
#'   check that the control is the dimmer of the two.
#' @param q the quantile taken where the control is clean. Default `0.995`.
#' @param k passed to [tail_threshold()].
#' @param max_mode_shift how far above the sample's negative mode the control's
#'   may sit, in units of the sample's own robust spread, before the control is
#'   refused. Default `1`.
#' @return a list carrying `threshold` (`NA_real_` where the control is
#'   refused), `verdict`, and the two candidate cuts.
#' @examples
#' set.seed(1)
#' stained <- c(rnorm(3000, 0, 0.4), rnorm(1000, 3, 0.5))
#' fmo <- rnorm(4000, 0, 0.4)
#' str(control_cut(fmo, stained))
#' @export
control_cut <- function(
    control_x,
    sample_x = NULL,
    q = 0.995,
    k = 3.5,
    max_mode_shift = 1
) {
    out <- function(th, v, qc = NA_real_, rc = NA_real_) {
        list(threshold = th, verdict = v, quantile_cut = qc, robust_cut = rc)
    }
    cx <- control_x[is.finite(control_x)]
    if (length(cx) < 100L) {
        return(out(NA_real_, "too few control events"))
    }

    qc <- as.numeric(stats::quantile(cx, q, na.rm = TRUE))
    rc <- tail_threshold(cx, k = k)

    # Is the control the dimmer tube? Both modes come from the same kernel and
    # the margin is the spread of the sample, so the test does not depend on the
    # scale.
    if (!is.null(sample_x)) {
        sx <- sample_x[is.finite(sample_x)]
        if (length(sx) >= 200L) {
            mode_of <- function(z) {
                d <- stats::density(z, n = 1024, adjust = 2)
                d$x[which.max(d$y)]
            }
            mc <- mode_of(cx)
            ms <- mode_of(sx)
            lower <- sx[sx <= ms]
            ss <- stats::mad(c(lower, 2 * ms - lower), constant = 1.4826)
            if (!is.finite(ss) || ss <= 0) {
                ss <- stats::sd(sx)
            }
            if (is.finite(ss) && ss > 0 && mc > ms + max_mode_shift * ss) {
                return(out(
                    NA_real_,
                    "control brighter than the sample",
                    qc,
                    rc
                ))
            }
        }
    }

    # The robust cut is used only where the tail is a separate population. The
    # right tail of an FMO is mostly spreading from the other dyes, which the
    # FMO is there to measure (Roederer 2001,
    # https://doi.org/10.1002/1097-0320(20011101)45:3<194::aid-cyto1163>3.0.co;2-c).
    # Always using the lower, robust cut would cut into it: in one open spectral
    # data set the robust cut of a CD34 FMO was 0.91 and its 99.5th
    # percentile 2.43, 23% of the FMO's events lay above 0.91, and the samples
    # would have had 13-15% CD34+ cells instead of 5-7%.
    #
    # The tail is separate when the density of the control has a minimum between
    # its mode and its 99.5th percentile, with a bright mode of at least 0.5% of
    # the height of the main one.
    sep <- NA_character_
    if (is.finite(rc) && rc < qc) {
        d <- stats::density(cx, n = 1024, adjust = 2)
        mc <- d$x[which.max(d$y)]
        v <- density_valley(cx, prefer = "lowest", peak_frac = 0.005)
        if (is.finite(v) && v > mc && v < qc) {
            sep <- "a density minimum above the control's mode"
        }
    }
    th <- if (!is.na(sep)) rc else qc
    if (!is.finite(th)) {
        return(out(NA_real_, "no cut could be placed", qc, rc))
    }
    out(
        th,
        if (!is.na(sep)) paste0("tail trimmed (", sep, ")") else "ok",
        qc,
        rc
    )
}

#' Which FMO file, if any, controls a given marker for a given sample
#'
#' A control with no `control_group` applies everywhere. A control with one
#' applies only to samples sharing it, and a sample whose group has no control
#' for that marker falls back to a group-less control if one exists.
#'
#' @param fmo_map from [parse_fmo_map()]
#' @param sample_id the sample being gated
#' @param marker the marker being thresholded
#' @param group_of named character vector mapping sample_id to control group
#' @return the controlling sample_id, or NA
#' @examples
#' set.seed(1)
#' sheet <- data.frame(
#'     sample_id = c("S01", "S02", "FMO_CD38", "FMO_PD1"),
#'     fmo_for = c(NA, NA, "CD38", "PD-1")
#' )
#' fmo_for_sample(parse_fmo_map(sheet), "S01", "CD38")
#' @export
fmo_for_sample <- function(fmo_map, sample_id, marker, group_of = NULL) {
    if (is.null(fmo_map) || !nrow(fmo_map)) {
        return(NA_character_)
    }
    cand <- fmo_map[fmo_map$marker == marker, , drop = FALSE]
    if (!nrow(cand)) {
        return(NA_character_)
    }
    # A control never controls itself: its own channel is the one left out.
    cand <- cand[cand$sample_id != sample_id, , drop = FALSE]
    if (!nrow(cand)) {
        return(NA_character_)
    }
    g <- if (!is.null(group_of)) {
        unname(group_of[as.character(sample_id)])
    } else {
        NA_character_
    }
    if (!is.na(g)) {
        hit <- cand[
            !is.na(cand$control_group) & cand$control_group == g,
            ,
            drop = FALSE
        ]
        if (nrow(hit)) return(hit$sample_id[1])
    }
    hit <- cand[
        is.na(cand$control_group) | !nzchar(cand$control_group),
        ,
        drop = FALSE
    ]
    if (nrow(hit)) {
        return(hit$sample_id[1])
    }
    NA_character_
}

#' Distance between a derived cut and its FMO-anchored equivalent
#'
#' Positive means that the cut from the sample's own density lies above the cut
#' from the control, negative that it lies below.
#'
#' `distance_in_u` is the distance in units of the standard uncertainty of the
#' threshold (`threshold_uncertainty.csv`). Up to about one, the two agree
#' within their precision. Above about three they differ by more than the
#' uncertainty explains: a derived cut far above the FMO loses positive cells,
#' and one far below counts spillover as positive.
#'
#' @param thr_all the thresholds table, carrying `sample_id`, `marker`,
#'   `threshold` and `source`
#' @param fmo_thresholds data.frame of `sample_id`, `marker`, `fmo_threshold`,
#'   `fmo_sample`, and optionally `fmo_verdict` from [control_cut()]. A row
#'   whose `fmo_threshold` is `NA` is a control that was refused, and is
#'   reported as such rather than compared.
#' @param unc optional `thresholds` element of [run_gate_uncertainty()], used to
#'   scale the distance. A cut the control supplied has no uncertainty of its
#'   own, because the events it came from are in a separate tube, so those rows
#'   carry `distance` but not `distance_in_u`. The scaled verdict is available
#'   for the rows where the sample's own cut was the one applied.
#' @param agree_at distance in uncertainties within which the two agree
#' @param disagree_at distance beyond which they are reported as disagreeing
#' @return a data.frame, or NULL
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' # cuts from an FMO control for CD38, and the uncertainty of each sample's cut
#' fmo <- data.frame(
#'     sample_id = x$samples$sample_id,
#'     marker = "CD38",
#'     fmo_threshold = 1.4,
#'     fmo_sample = "FMO_CD38",
#'     fmo_verdict = "ok"
#' )
#' unc <- data.frame(
#'     sample_id = x$samples$sample_id,
#'     marker = "CD38",
#'     u_combined = 0.12
#' )
#' a <- fmo_agreement(x$thresholds, fmo, unc)
#' a[, c("sample_id", "derived_threshold", "distance_in_u", "verdict")]
#' @export
fmo_agreement <- function(
    thr_all,
    fmo_thresholds,
    unc = NULL,
    agree_at = 1,
    disagree_at = 3
) {
    if (is.null(thr_all) || !nrow(thr_all)) {
        return(NULL)
    }
    if (is.null(fmo_thresholds) || !nrow(fmo_thresholds)) {
        return(NULL)
    }
    m <- merge(
        thr_all[, intersect(
            c(
                "sample_id",
                "panel",
                "marker",
                "threshold",
                "source",
                "derived_threshold",
                "derived_source"
            ),
            names(thr_all)
        )],
        fmo_thresholds,
        by = c("sample_id", "marker")
    )
    if (!nrow(m)) {
        return(NULL)
    }

    # Where the control replaced the derived cut, `threshold` is the cut of the
    # control and the difference would be zero. The cut from the sample's own
    # density is carried along and is used where present.
    d_thr <- if ("derived_threshold" %in% names(m)) {
        ifelse(is.finite(m$derived_threshold), m$derived_threshold, m$threshold)
    } else {
        m$threshold
    }
    d_src <- if ("derived_source" %in% names(m)) {
        ifelse(!is.na(m$derived_source), m$derived_source, m$source)
    } else {
        m$source
    }

    u <- rep(NA_real_, nrow(m))
    if (!is.null(unc) && nrow(unc) && "u_combined" %in% names(unc)) {
        k <- match(
            paste(m$sample_id, m$marker, sep = "\r"),
            paste(unc$sample_id, unc$marker, sep = "\r")
        )
        u <- unc$u_combined[k]
    }
    d <- d_thr - m$fmo_threshold
    din <- ifelse(is.finite(u) & u > 0, d / u, NA_real_)

    out <- data.frame(
        sample_id = m$sample_id,
        panel = m$panel %||% NA_character_,
        marker = m$marker,
        derived_threshold = round(d_thr, 4),
        derived_source = d_src,
        applied_threshold = round(m$threshold, 4),
        applied_source = m$source,
        fmo_threshold = round(m$fmo_threshold, 4),
        fmo_sample = m$fmo_sample,
        fmo_verdict = m$fmo_verdict %||% NA_character_,
        distance = round(d, 4),
        threshold_u = round(u, 4),
        distance_in_u = round(din, 2),
        stringsAsFactors = FALSE
    )
    out$verdict <- ifelse(
        !is.finite(out$fmo_threshold),
        "control refused, not used",
        ifelse(
            !is.finite(out$distance_in_u),
            "no uncertainty available",
            ifelse(
                abs(out$distance_in_u) <= agree_at,
                "corroborated by the FMO",
                ifelse(
                    abs(out$distance_in_u) >= disagree_at,
                    ifelse(
                        out$distance_in_u > 0,
                        "derived cut well above the FMO: signal may be discarded",
                        "derived cut well below the FMO: spillover may be called positive"
                    ),
                    "differs from the FMO, within explanation"
                )
            )
        )
    )
    out[
        order(
            -abs(replace(out$distance_in_u, !is.finite(out$distance_in_u), -1))
        ),
        ,
        drop = FALSE
    ]
}
