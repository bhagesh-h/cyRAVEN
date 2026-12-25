# Batch correction, optional and with a check of the design
#
# Where the batch is confounded with the biological group, removing the batch
# also removes the group difference. correct_batch() therefore computes Cramer's
# V between batch and group and refuses above `max_cramers_v` unless it is
# overridden, which the manifest records. Where the two can be separated, an
# uncorrected batch effect is a source of false positives.
#
# The marker distributions are aligned, and not the PCA coordinates as in
# Harmony, so the corrected values stay on the scale of the uncorrected ones.
#
# The correction is applied to the marker matrix of the embedding. It affects
# the UMAP, the clustering, the agreement of gates and clusters, and
# cells_umap.csv. It does not affect the MFI per sample, the population
# frequencies or the tests, which use the matrix and the thresholds of each
# sample. A threshold per sample already follows a shift between batches.
#
# Per batch and marker, the quantiles of the batch are mapped onto a reference
# by monotone interpolation, as in CytoNorm. A monotone map keeps the order of
# the cells within a batch.

#' Cramer's V between two categorical variables
#'
#' Used here to quantify how far batch and biological group overlap. 0 is
#' independent, 1 is one perfectly determined by the other.
#'
#' @param a,b character or factor vectors of equal length
#' @return numeric in 0..1, or NA when either has a single level
#' @keywords internal
cramers_v <- function(a, b) {
    ok <- !is.na(a) & !is.na(b)
    a <- factor(a[ok])
    b <- factor(b[ok])
    if (nlevels(a) < 2L || nlevels(b) < 2L) {
        return(NA_real_)
    }
    tb <- table(a, b)
    n <- sum(tb)
    chi <- suppressWarnings(stats::chisq.test(tb, correct = FALSE)$statistic)
    as.numeric(sqrt((chi / n) / max(1L, min(nlevels(a), nlevels(b)) - 1L)))
}


#' Align one marker's distribution across batches
#'
#' For each batch, builds the monotone map that carries its quantiles onto the
#' reference quantiles, and applies it. Unlike a shift or a z-score this
#' corrects the shape of the distribution as well as its position, and it keeps
#' the order of the cells within a batch.
#'
#' The reference is the mean of the batches' quantiles, as in CytoNorm (Van
#' Gassen et al. 2020), so that a batch with many cells does not set the scale.
#' `goal = "cells"` uses the quantiles of all cells pooled instead.
#'
#' @param x numeric vector for one marker, across all cells
#' @param batch batch label per cell
#' @param probs quantile grid used to build the map
#' @param goal "batch_mean" (default) or "cells"; see above.
#' @param goal_batches batches the goal is built from, or NULL for every
#'   batch; see [align_within_groups()] for why it is restricted.
#' @return numeric vector, corrected
#' @keywords internal
align_quantiles <- function(
    x,
    batch,
    probs = seq(0, 1, length.out = 101),
    goal = c("batch_mean", "cells"),
    goal_batches = NULL
) {
    goal <- match.arg(goal)
    ok <- is.finite(x) & !is.na(batch)
    if (sum(ok) < 10L) {
        return(x)
    }
    in_goal <- ok & (is.null(goal_batches) | batch %in% goal_batches)
    qb <- lapply(unique(batch[in_goal]), function(b) {
        i <- in_goal & batch == b
        if (sum(i) < 10L) NULL else stats::quantile(x[i], probs, names = FALSE)
    })
    qb <- qb[!vapply(qb, is.null, logical(1))]
    ref <- if (identical(goal, "cells") || !length(qb)) {
        stats::quantile(
            x[if (any(in_goal)) in_goal else ok],
            probs,
            na.rm = TRUE,
            names = FALSE
        )
    } else {
        rowMeans(do.call(cbind, qb))
    }
    out <- x
    for (b in unique(batch[ok])) {
        i <- ok & batch == b
        if (sum(i) < 10L) {
            next
        }
        q <- stats::quantile(x[i], probs, na.rm = TRUE, names = FALSE)
        # Ties in the batch quantiles (a marker that is constant over part of
        # its range) make approx() ambiguous; jitter-free deduplication keeps
        # the map a function without perturbing the data.
        keep <- !duplicated(q)
        if (sum(keep) < 2L) {
            next
        }
        out[i] <- stats::approx(
            q[keep],
            ref[keep],
            xout = x[i],
            rule = 2,
            ties = "ordered"
        )$y
    }
    out
}


#' Align each batch towards a goal that respects the design
#'
#' One pooled reference assumes that every batch holds the same mixture of
#' samples. Where one batch holds mostly patients and another mostly controls,
#' it would reduce the difference between the groups along with the batch effect
#' (Schuyler et al. 2019). CytoNorm 2.0 adapts the reference to the design for
#' this reason (Quintelier et al. 2025).
#'
#' Each study group is therefore aligned separately, towards the mean of its
#' quantiles over the batches in which every group was measured (see
#' [common_batches()] and [align_quantiles()]). Cells without a group are
#' aligned towards the same batches. If the groups used different batches, their
#' references would carry different batch effects and the correction itself
#' would create a difference between groups. Where no batch holds every group
#' nothing is moved. With anchor samples in the sheet, [correct_batch_anchor()]
#' learns the maps from them.
#'
#' @param x numeric vector for one marker.
#' @param batch batch label per cell.
#' @param group study group per cell, or NULL for one goal over all cells.
#' @param goal passed to [align_quantiles()].
#' @return numeric vector, corrected.
#' @keywords internal
align_within_groups <- function(x, batch, group = NULL, goal = "batch_mean") {
    if (is.null(group) || length(unique(group[!is.na(group)])) < 2L) {
        return(align_quantiles(x, batch, goal = goal))
    }
    shared <- common_batches(batch[is.finite(x)], group[is.finite(x)])
    if (!length(shared)) {
        return(x)
    }
    out <- x
    for (g in unique(group[!is.na(group)])) {
        i <- which(!is.na(group) & group == g)
        out[i] <- align_quantiles(
            x[i],
            batch[i],
            goal = goal,
            goal_batches = shared
        )
    }
    na <- which(is.na(group))
    if (length(na)) {
        out[na] <- align_quantiles(
            x[na],
            batch[na],
            goal = goal,
            goal_batches = shared
        )
    }
    out
}

#' Batches holding cells of every study group
#'
#' @param batch batch label per cell.
#' @param group study group per cell.
#' @param min_cells cells of a group a batch must hold to count, the size
#'   [align_quantiles()] needs to build a batch's quantiles.
#' @return character vector of batch labels, possibly empty.
#' @keywords internal
common_batches <- function(batch, group, min_cells = 10L) {
    ok <- !is.na(batch) & !is.na(group)
    per <- lapply(
        split(as.character(batch[ok]), as.character(group[ok])),
        function(b) {
            tb <- table(b)
            names(tb)[tb >= min_cells]
        }
    )
    if (!length(per)) {
        return(character(0))
    }
    Reduce(intersect, per)
}

#' The Cramer's V above which batch correction is refused
#'
#' Cohen's convention puts a "large" association at w = 0.5, and Cramer's V is
#' w scaled by sqrt(min(levels) - 1), so the same large association is a
#' smaller V in a bigger table: 0.50 for two batches or two groups, 0.35 for
#' three, 0.29 for four (Cohen 1988). A fixed V of 0.6 admitted a large
#' association in every table.
#'
#' @param batch,group the two labelings.
#' @return the threshold.
#' @keywords internal
cramers_v_limit <- function(batch, group) {
    ok <- !is.na(batch) & !is.na(group)
    k <- min(length(unique(batch[ok])), length(unique(group[ok])))
    0.5 / sqrt(max(1L, k - 1L))
}

#' Align quantiles within each cell type instead of over the whole file
#'
#' A map fitted to the whole file moves every cell in the same way. A batch
#' effect usually differs between bright and dim populations, and the pooled
#' distribution also depends on which cell types the sample holds. One map per
#' cell type avoids both problems. This is the idea of CytoNorm (Van Gassen et
#' al. 2020; Quintelier et al. 2025).
#'
#' CytoNorm itself is not called: it is installed from GitHub only, and it reads
#' and writes FCS files, while the correction here works on the matrix in
#' memory. The cell types come from [run_unsupervised_clusters()].
#'
#' Cells without a cluster (incomplete cases) are aligned with the map of the
#' whole file, and their number is logged.
#'
#' @param tmat numeric matrix, cells x markers, already transformed
#' @param batch batch label per cell
#' @param markers markers to align
#' @param k number of cell-type clusters to fit
#' @param seed RNG seed, passed through so a run reproduces
#' @return list(tmat, clusters, method)
#' @keywords internal
align_quantiles_by_cluster <- function(
    tmat,
    batch,
    markers,
    k = 10L,
    seed = 42L,
    group = NULL,
    goal = "batch_mean"
) {
    # The clustering is fitted on a copy that was aligned over the whole file.
    # On the raw matrix a large batch shift dominates the variance, the clusters
    # are then the batches, and nothing is left to align within them: on a
    # synthetic shift of 1.5 units between three batches the remaining gap
    # was 1.296, against 0.003 after alignment of the whole file. The maps per
    # cluster are fitted on the original values, so no correction is applied
    # twice.
    pre <- tmat
    for (m in markers) {
        pre[, m] <- align_quantiles(pre[, m], batch)
    }
    cl <- run_unsupervised_clusters(
        as.data.frame(pre),
        colnames(pre),
        n_clusters = k,
        seed = seed
    )
    if (is.null(cl) || all(is.na(cl$cluster))) {
        log_msg(
            "  cluster-aware alignment: clustering produced no labels, ",
            "falling back to whole-file alignment"
        )
        for (m in markers) {
            tmat[, m] <- align_quantiles(tmat[, m], batch)
        }
        return(list(
            tmat = tmat,
            clusters = 0L,
            method = "whole-file (clustering unavailable)"
        ))
    }
    lab <- cl$cluster
    ks <- sort(unique(lab[!is.na(lab)]))
    for (cc in ks) {
        i <- which(!is.na(lab) & lab == cc)
        # A cluster that is tiny, or that sits inside a single batch, has
        # nothing to align against. align_quantiles() already returns its input
        # unchanged in that case, so the cluster is skipped here.
        if (
            length(i) < 20L || length(unique(batch[i][!is.na(batch[i])])) < 2L
        ) {
            next
        }
        for (m in markers) {
            tmat[i, m] <- align_within_groups(
                tmat[i, m],
                batch[i],
                group[i],
                goal
            )
        }
    }
    n_na <- sum(is.na(lab))
    if (n_na > 0L) {
        i <- which(is.na(lab))
        for (m in markers) {
            tmat[i, m] <- align_within_groups(
                tmat[i, m],
                batch[i],
                group[i],
                goal
            )
        }
        log_msg(
            "    ",
            n_na,
            " cell(s) had no cluster label and were aligned whole-file"
        )
    }
    list(
        tmat = tmat,
        clusters = length(ks),
        method = paste0(
            "per-cluster over ",
            length(ks),
            " cluster(s); ",
            cl$method
        )
    )
}


#' Correct batch effects in the transformed marker matrix
#'
#' Aligns each marker's distribution across batches, after checking that batch
#' and biological group can be separated.
#'
#' `method = "quantile"` fits one map per marker over the whole file.
#' `"cluster"` fits one map per marker and cell type; see
#' [align_quantiles_by_cluster()]. `"cytonorm"` is accepted as an older name for
#' `"cluster"`, with a note, since it is not the CytoNorm package.
#'
#' With `group` supplied and `goal = "group"`, the default, each study group is
#' aligned towards the batches that every group was measured in; see
#' [align_within_groups()]. `goal = "pooled"` aligns every batch towards all
#' samples together, which assumes that the batches hold the same biology.
#'
#' The correction is refused, with either method, when Cramer's V between batch
#' and group exceeds `max_cramers_v`, because it would then remove the effect of
#' interest. `force = TRUE` applies it anyway and records this for the run
#' manifest.
#'
#' Only intensities are corrected. The gates are set in each sample and are not
#' changed.
#'
#' @param tmat numeric matrix, cells x markers, already transformed
#' @param batch batch label per cell
#' @param group biological group per cell, for the confounding check
#' @param markers markers to correct; defaults to all columns
#' @param max_cramers_v refusal threshold, or NULL (default) for Cohen's
#'   "large" association; see [cramers_v_limit()].
#' @param force proceed despite confounding
#' @param goal "group" or "pooled"; see above.
#' @param method `"quantile"` for one map per marker over the whole file, or
#'   `"cluster"` (synonym `"cytonorm"`) for one map per marker per cell type
#' @param cluster_k number of cell-type clusters when `method = "cluster"`
#' @param seed RNG seed for the clustering, so a run reproduces
#' @return list(tmat, cramers_v, corrected, markers, reason, method)
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' markers <- c("CD3", "CD4", "CD8", "CD19", "CD14")
#' r <- correct_batch(
#'     as.matrix(x$cells[, markers]),
#'     batch = x$cells$day,
#'     group = x$cells$cohort
#' )
#' r$corrected
#' r$cramers_v
#' # median of the CD3-positive cells per day, before and after
#' cd3 <- x$cells$CD3 > 2
#' tapply(x$cells$CD3[cd3], x$cells$day[cd3], median)
#' tapply(r$tmat[cd3, "CD3"], x$cells$day[cd3], median)
#' @export
correct_batch <- function(
    tmat,
    batch,
    group = NULL,
    markers = NULL,
    max_cramers_v = NULL,
    force = FALSE,
    method = c("quantile", "cluster", "cytonorm"),
    cluster_k = 10L,
    seed = 42L,
    goal = c("group", "pooled")
) {
    method <- match.arg(method)
    goal <- match.arg(goal)
    if (identical(method, "cytonorm")) {
        log_msg(
            "  NOTE --batch-method cytonorm runs cyRAVEN's per-cell-type ",
            "quantile alignment ('cluster'), not the CytoNorm package: no ",
            "anchor samples are used"
        )
        method <- "cluster"
    }
    tmat <- as.matrix(tmat)
    if (is.null(markers)) {
        markers <- colnames(tmat)
    }
    markers <- intersect(markers, colnames(tmat))
    nb <- length(unique(batch[!is.na(batch)]))
    if (nb < 2L) {
        return(list(
            tmat = tmat,
            cramers_v = NA_real_,
            corrected = FALSE,
            markers = character(0),
            method = method,
            reason = "only one batch level -- nothing to correct"
        ))
    }

    # The check of batch against group comes before the choice of the method, so
    # it applies to both methods.
    v <- if (!is.null(group)) cramers_v(batch, group) else NA_real_
    if (is.null(max_cramers_v)) {
        max_cramers_v <- if (!is.null(group)) {
            cramers_v_limit(batch, group)
        } else {
            0.5
        }
    }
    if (!is.na(v) && v > max_cramers_v && !isTRUE(force)) {
        log_msg(
            "  batch correction REFUSED: Cramer's V(batch, group) = ",
            round(v, 3),
            " > ",
            round(max_cramers_v, 3)
        )
        log_msg(
            "    At this overlap, removing the batch and removing the ",
            "biological effect are the same operation. Re-run with ",
            "--force-batch-correction to proceed anyway."
        )
        log_msg(
            "    This applies to every method: --batch-method changes HOW a ",
            "correction is fitted, never WHETHER one is defensible."
        )
        return(list(
            tmat = tmat,
            cramers_v = v,
            corrected = FALSE,
            markers = character(0),
            method = method,
            max_cramers_v = max_cramers_v,
            reason = sprintf(
                "refused: batch confounded with group (V = %.3f)",
                v
            )
        ))
    }

    gg <- if (identical(goal, "group")) group else NULL
    qgoal <- if (identical(goal, "group")) "batch_mean" else "cells"
    if (
        !is.null(gg) &&
            length(unique(gg[!is.na(gg)])) > 1L &&
            !length(common_batches(batch, gg))
    ) {
        log_msg(
            "  batch correction NOT APPLIED: no batch holds cells of every ",
            "group, so the groups have no shared batch to be aligned towards ",
            "and any goal would carry a different batch effect for each"
        )
        return(list(
            tmat = tmat,
            cramers_v = v,
            corrected = FALSE,
            markers = character(0),
            method = method,
            max_cramers_v = max_cramers_v,
            reason = "not applied: no batch holds cells of every group"
        ))
    }
    how <- "whole-file, one map per marker"
    if (identical(method, "cluster")) {
        cres <- align_quantiles_by_cluster(
            tmat,
            batch,
            markers,
            k = cluster_k,
            seed = seed,
            group = gg,
            goal = qgoal
        )
        tmat <- cres$tmat
        how <- cres$method
    } else {
        for (m in markers) {
            tmat[, m] <- align_within_groups(tmat[, m], batch, gg, qgoal)
        }
    }
    how <- paste0(
        how,
        if (!is.null(gg) && length(unique(gg[!is.na(gg)])) > 1L) {
            paste0(
                "; each group aligned to the mean of its quantiles over the ",
                length(common_batches(batch, gg)),
                " batch(es) holding every group"
            )
        } else if (identical(qgoal, "cells")) {
            "; aligned to every cell pooled"
        } else {
            "; aligned to the mean of the batches' quantiles"
        }
    )
    reason <- if (!is.na(v) && v > max_cramers_v) {
        sprintf("FORCED despite confounding (V = %.3f)", v)
    } else {
        sprintf(
            "corrected across %d batches (V = %s)",
            nb,
            if (is.na(v)) "not assessed" else sprintf("%.3f", v)
        )
    }
    log_msg(
        "  batch correction [",
        method,
        "]: ",
        reason,
        ", ",
        length(markers),
        " marker(s); ",
        how
    )
    list(
        tmat = tmat,
        cramers_v = v,
        corrected = TRUE,
        markers = markers,
        reason = reason,
        method = method,
        how = how,
        max_cramers_v = max_cramers_v
    )
}
