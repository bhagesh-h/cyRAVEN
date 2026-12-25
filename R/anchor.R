# Batch correction learned from anchor samples
#
# An anchor is a sample of one donor, frozen in many aliquots, of which one is
# stained and measured in every batch. Differences between its batches are
# technical.
#
# correct_batch() learns from the study samples, assumes that the batches hold
# the same biology, and refuses where they do not. Maps learned on anchors do
# not use a study sample, so a design in which batch and group coincide can also
# be corrected (Schuyler et al. 2019; Van Gassen et al. 2020, CytoNorm).
#
# Per batch and marker, the quantiles of the anchors are mapped onto the mean of
# their quantiles over the batches, and every sample of the batch follows the
# same map. Beyond the outer quantiles of the anchors the map is a shift; ending
# the interpolation there would give all brighter cells the same value.
#
# An anchor gives no information about intensities it does not contain. A marker
# that no anchor cell expresses is mapped by its background only. A second set
# of anchors that is not used for the fit shows whether the maps apply to other
# samples (anchor_qc.csv).

#' Which samples are anchors, and which of them the maps are learned from
#'
#' @param smap the sample sheet, with `sample_id` and `anchor`; `anchor_set` and
#'   `patient_id` are optional.
#' @return data.frame `sample_id`, `set`, `donor`, `role` (`fit` or `held out`),
#'   or NULL without anchors. With several sets the maps are learned from "A",
#'   or from the first by name where none is called so.
#' @keywords internal
anchor_samples <- function(smap) {
    if (is.null(smap) || !all(c("sample_id", "anchor") %in% names(smap))) {
        return(NULL)
    }
    yes <- tolower(trimws(as.character(smap$anchor))) %in%
        c("true", "t", "yes", "y", "1")
    if (!any(yes)) {
        return(NULL)
    }
    a <- smap[yes, , drop = FALSE]
    txt <- function(v, default) {
        v <- if (is.null(v)) {
            rep(NA_character_, nrow(a))
        } else {
            trimws(as.character(v))
        }
        ifelse(is.na(v) | !nzchar(v), default, v)
    }
    set <- txt(a$anchor_set, "A")
    fit <- if ("A" %in% set) "A" else sort(unique(set))[1L]
    data.frame(
        sample_id = as.character(a$sample_id),
        set = set,
        donor = txt(a$patient_id, set),
        role = ifelse(set == fit, "fit", "held out"),
        stringsAsFactors = FALSE
    )
}

#' Take the anchors out of the study groups
#'
#' The explore module tests its clusters without reading the declared run's
#' verdicts, so the group is what keeps an anchor out of those tests.
#'
#' @param group_of named group per sample, or NULL.
#' @param smap the sample sheet.
#' @return `group_of` with NA for every anchor.
#' @keywords internal
ungroup_anchors <- function(group_of, smap) {
    a <- anchor_samples(smap)
    if (!is.null(a) && !is.null(group_of)) {
        group_of[names(group_of) %in% a$sample_id] <- NA
    }
    group_of
}

#' Quantile grid of the anchor maps
#' @return probabilities. The outer half percent of the cells is left out: the
#'   minimum and maximum of a sample are single events.
#' @keywords internal
anchor_probs <- function() c(0.005, seq(0.01, 0.99, 0.01), 0.995)

#' Learn one monotone map per batch and marker from the anchors
#'
#' @param values list of anchor matrices, cells x markers, transformed, one per
#'   anchor sample.
#' @param batch batch of each.
#' @param markers markers to map.
#' @param min_cells an anchor with fewer cells is not used.
#' @return list(maps, batches): `maps[[batch]][[marker]]` holds `from` and `to`.
#'   Each anchor counts equally within its batch, and each batch in the goal.
#' @keywords internal
fit_anchor_maps <- function(values, batch, markers, min_cells = 200L) {
    p <- anchor_probs()
    use <- vapply(values, function(v) NROW(v) >= min_cells, logical(1)) &
        !is.na(batch)
    values <- values[use]
    batch <- as.character(batch)[use]
    bs <- sort(unique(batch))
    maps <- stats::setNames(lapply(bs, function(b) list()), bs)
    for (m in markers) {
        q <- vapply(
            bs,
            function(b) {
                v <- lapply(values[batch == b], function(x) {
                    if (m %in% colnames(x)) {
                        stats::quantile(
                            x[is.finite(x[, m]), m],
                            p,
                            names = FALSE
                        )
                    }
                })
                v <- v[!vapply(v, is.null, logical(1))]
                if (length(v)) {
                    rowMeans(do.call(cbind, v))
                } else {
                    rep(NA_real_, length(p))
                }
            },
            numeric(length(p))
        )
        if (anyNA(q)) {
            next
        }
        goal <- rowMeans(q)
        for (b in bs) {
            k <- !duplicated(q[, b])
            maps[[b]][[m]] <- list(from = q[k, b], to = goal[k])
        }
    }
    list(maps = maps, batches = bs)
}

#' Apply the anchor maps
#' @param x matrix, cells x markers.
#' @param batch batch of each cell.
#' @param fit result of [fit_anchor_maps()].
#' @return `x` with the mapped markers replaced; cells of a batch without a map
#'   are returned as they are.
#' @keywords internal
apply_anchor_maps <- function(x, batch, fit) {
    batch <- as.character(batch)
    for (b in intersect(unique(batch), names(fit$maps))) {
        i <- which(batch == b)
        for (m in intersect(names(fit$maps[[b]]), colnames(x))) {
            f <- fit$maps[[b]][[m]]
            v <- x[i, m]
            n <- length(f$from)
            y <- if (n < 2L) {
                v + (f$to[1] - f$from[1])
            } else {
                stats::approx(
                    f$from,
                    f$to,
                    xout = v,
                    rule = 2,
                    ties = "ordered"
                )$y
            }
            lo <- which(v < f$from[1])
            hi <- which(v > f$from[n])
            y[lo] <- v[lo] + f$to[1] - f$from[1]
            y[hi] <- v[hi] + f$to[n] - f$from[n]
            x[i, m] <- y
        }
    }
    x
}

#' How far the anchors' batches lie apart, before and after the maps
#'
#' @param values list of anchor matrices, transformed and uncorrected.
#' @param anchors the rows of [anchor_samples()] they belong to, same order.
#' @param batch batch of each.
#' @param fit result of [fit_anchor_maps()].
#' @return data.frame, one row per donor and marker: `role`, `batches`,
#'   `emd_before` and `emd_after` (mean Earth Mover's distance over the pairs of
#'   batches), `emd_before_over_mad` (by the donor's median MAD, so markers
#'   compare) and `change_pct`. Only the held-out rows test the maps: those of
#'   the fit are near zero by construction.
#' @keywords internal
anchor_marker_qc <- function(values, anchors, batch, fit) {
    p <- (seq_len(200) - 0.5) / 200
    mk <- if (length(fit$maps)) names(fit$maps[[1L]]) else character(0)
    key <- paste(anchors$role, anchors$set, anchors$donor, sep = "\r")
    rows <- list()
    for (k in unique(key)) {
        i <- which(key == k & as.character(batch) %in% names(fit$maps))
        i <- i[!duplicated(batch[i])]
        if (length(i) < 2L) {
            next
        }
        after <- lapply(i, function(j) {
            apply_anchor_maps(
                values[[j]],
                rep(batch[j], nrow(values[[j]])),
                fit
            )
        })
        pr <- utils::combn(length(i), 2L)
        for (m in mk) {
            q <- function(l) {
                vapply(
                    l,
                    function(x) {
                        stats::quantile(x[, m], p, names = FALSE, na.rm = TRUE)
                    },
                    numeric(length(p))
                )
            }
            d <- function(a) {
                mean(abs(
                    a[, pr[1L, ], drop = FALSE] - a[, pr[2L, ], drop = FALSE]
                ))
            }
            b0 <- d(q(values[i]))
            b1 <- d(q(after))
            s <- stats::median(vapply(
                values[i],
                function(x) stats::mad(x[, m], na.rm = TRUE),
                numeric(1)
            ))
            rows[[length(rows) + 1L]] <- data.frame(
                role = anchors$role[i[1L]],
                set = anchors$set[i[1L]],
                donor = anchors$donor[i[1L]],
                marker = m,
                batches = length(i),
                emd_before = round(b0, 4),
                emd_after = round(b1, 4),
                emd_before_over_mad = if (is.finite(s) && s > 0) {
                    round(b0 / s, 3)
                } else {
                    NA_real_
                },
                change_pct = if (b0 > 0) {
                    round(100 * (b1 / b0 - 1), 1)
                } else {
                    NA_real_
                },
                stringsAsFactors = FALSE
            )
        }
    }
    if (length(rows)) do.call(rbind, rows) else NULL
}

#' How well the run repeats the anchors' frequencies
#'
#' The same cells stained, measured and gated in every batch: the spread of a
#' population's share is the technical error of the whole procedure, the cut
#' included.
#' @param freq population_frequencies table.
#' @param anchors result of [anchor_samples()].
#' @param batch_of named batch per sample.
#' @return data.frame, one row per donor and population measured in at least two
#'   batches: `batches`, `mean_pct`, `sd_pct`, `cv_pct`, `min_pct`, `max_pct`;
#'   or NULL.
#' @keywords internal
anchor_frequency_qc <- function(freq, anchors, batch_of) {
    f <- freq[
        freq$sample_id %in% anchors$sample_id & is.finite(freq$pct_of_cd45_pos),
        ,
        drop = FALSE
    ]
    if (!nrow(f)) {
        return(NULL)
    }
    f$donor <- anchors$donor[match(f$sample_id, anchors$sample_id)]
    f$set <- anchors$set[match(f$sample_id, anchors$sample_id)]
    f$batch <- batch_of[f$sample_id]
    out <- lapply(
        split(f, list(f$set, f$donor, f$population), drop = TRUE),
        function(d) {
            d <- d[!is.na(d$batch) & !duplicated(d$batch), , drop = FALSE]
            if (nrow(d) < 2L) {
                return(NULL)
            }
            v <- d$pct_of_cd45_pos
            mn <- mean(v)
            s <- stats::sd(v)
            data.frame(
                set = d$set[1],
                donor = d$donor[1],
                population = d$population[1],
                batches = nrow(d),
                mean_pct = round(mn, 4),
                sd_pct = round(s, 4),
                cv_pct = if (mn > 0) round(100 * s / mn, 2) else NA_real_,
                min_pct = round(min(v), 4),
                max_pct = round(max(v), 4),
                stringsAsFactors = FALSE
            )
        }
    )
    out <- do.call(rbind, out)
    if (!is.null(out)) {
        rownames(out) <- NULL
    }
    out
}

#' Correct the batches with the anchors
#'
#' The study group is not consulted: the maps are learned without it. Its
#' association with the batch is still measured, so the record shows what the
#' correction had to carry.
#'
#' @param tmat matrix of the cells to correct, cells x markers, transformed.
#' @param batch,group batch and study group per cell, study samples and anchors.
#' @param values named list of anchor matrices (every gated cell, transformed).
#' @param anchors [anchor_samples()].
#' @param batch_of named batch per sample.
#' @return what [correct_batch()] returns, with `qc` from [anchor_marker_qc()].
#'   Nothing is corrected when a batch has no usable anchor: its samples would
#'   stay on another scale than the rest.
#' @keywords internal
correct_batch_anchor <- function(
    tmat,
    batch,
    group = NULL,
    values,
    anchors,
    batch_of
) {
    v <- if (!is.null(group)) cramers_v(batch, group) else NA_real_
    no <- function(reason) {
        log_msg("  batch correction [anchor] NOT APPLIED: ", reason)
        list(
            tmat = tmat,
            cramers_v = v,
            corrected = FALSE,
            markers = character(0),
            method = "anchor",
            reason = paste("not applied:", reason)
        )
    }
    bs <- sort(unique(as.character(batch[!is.na(batch)])))
    if (length(bs) < 2L) {
        return(no("only one batch level"))
    }
    anchors <- anchors[anchors$sample_id %in% names(values), , drop = FALSE]
    if (is.null(anchors) || !any(anchors$role == "fit")) {
        return(no(
            "no anchor sample; mark them with anchor = TRUE in the sample sheet"
        ))
    }
    vals <- values[anchors$sample_id]
    ab <- unname(batch_of[anchors$sample_id])
    f <- anchors$role == "fit"
    fit <- fit_anchor_maps(vals[f], ab[f], colnames(tmat))
    miss <- setdiff(bs, fit$batches)
    if (length(miss)) {
        return(no(paste0(
            "no anchor with at least 200 gated cells in batch ",
            paste(utils::head(miss, 8), collapse = ", ")
        )))
    }
    out <- apply_anchor_maps(as.matrix(tmat), batch, fit)
    mk <- names(fit$maps[[1L]])
    how <- paste0(
        "one map per marker, learned from ",
        sum(f),
        " anchor(s) of set ",
        anchors$set[f][1L],
        " and aligned to the mean of the batches"
    )
    reason <- sprintf(
        "corrected across %d batches (V = %s, not used: no study sample in the fit)",
        length(fit$batches),
        if (is.na(v)) "not assessed" else sprintf("%.3f", v)
    )
    log_msg(
        "  batch correction [anchor]: ",
        reason,
        ", ",
        length(mk),
        " marker(s); ",
        how
    )
    qc <- anchor_marker_qc(vals, anchors, ab, fit)
    h <- qc[qc$role == "held out", , drop = FALSE]
    if (NROW(h)) {
        log_msg(
            "    held-out anchors: mean distance between batches ",
            round(mean(h$emd_before), 3),
            " before, ",
            round(mean(h$emd_after), 3),
            " after; smaller for ",
            sum(h$emd_after < h$emd_before),
            " of ",
            nrow(h),
            " donor and marker pairs"
        )
        w <- unique(h$marker[which(h$change_pct > 10)])
        if (length(w)) {
            log_msg(
                "    WARNING further apart after the correction: ",
                paste(utils::head(w, 10), collapse = ", "),
                ". The anchors of the fit do not stand for these cells ",
                "(anchor_qc.csv)"
            )
        }
    } else {
        log_msg(
            "    NOTE no held-out anchor set, so nothing tests these maps. A ",
            "second set (anchor_set B) would"
        )
    }
    list(
        tmat = out,
        cramers_v = v,
        corrected = TRUE,
        markers = mk,
        reason = reason,
        method = "anchor",
        how = how,
        qc = qc
    )
}
