# =============================================================================
# cyRAVEN -- batch correction, opt-in and guarded
# =============================================================================
#
# THE POSITION THIS PACKAGE TAKES, AND WHY IT NOW SHIPS A CORRECTOR ANYWAY.
# batch_mixing_report() measures batch structure and deliberately stops there,
# because where acquisition batch is confounded with the biological group --
# one cohort run on one set of days, which is how clinical cohorts are normally
# collected -- "removing the batch" and "removing the finding" are the same
# operation and no algorithm can tell them apart.
#
# That argument is against correcting BLINDLY, not against correcting. When
# batch and cohort are separable, an uncorrected batch effect is its own source
# of false positives. So correction is available here, and the guard that made
# the original position worth holding is enforced in code rather than left to
# the reader: correct_batch() computes Cramer's V between batch and group and
# REFUSES above `max_cramers_v` unless explicitly overridden. A user who wants
# to proceed anyway has to say so, and the manifest records that they did.
#
# WHY QUANTILE ALIGNMENT AND NOT HARMONY. Harmony moves cells in PCA space so
# that batch labels mix, which changes coordinates but not the intensities any
# threshold is applied to. Aligning the marker distributions themselves keeps
# the corrected values on the same scale as the uncorrected ones, so a gate, a
# median or a cluster centroid computed afterwards still means what it did.
#
# WHAT IT REACHES, PRECISELY. The correction is applied to the marker matrix
# assembled for the embedding, so it reaches the UMAP, the unsupervised
# clustering, the gate-vs-cluster agreement, and anything else read from
# cells_umap.csv. It does NOT reach the per-sample MFI table, the population
# frequencies, or the differential-abundance and differential-state tests: those
# are computed from each sample's own transformed matrix and its own thresholds,
# both derived before this point and both already batch-local by construction.
#
# That split is deliberate rather than an omission. A per-sample threshold is
# already immune to a between-batch shift, so correcting the intensities it was
# derived from would move the data out from under a gate that had adapted to it.
# What a batch effect genuinely distorts is the SHARED space -- one embedding
# built from every sample at once -- and that is what is corrected here.
#
# The method is the simple, stated case of what CytoNorm does: per batch and per
# marker, map that batch's quantiles onto the pooled reference distribution by
# monotone interpolation. Being monotone matters -- it cannot reorder cells
# within a batch, so it cannot invent a population or change which side of a
# gate a cell falls on relative to its own batch-mates. It corrects location and
# spread, and nothing else.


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
  a <- factor(a[ok]); b <- factor(b[ok])
  if (nlevels(a) < 2L || nlevels(b) < 2L) return(NA_real_)
  tb <- table(a, b)
  n <- sum(tb)
  chi <- suppressWarnings(stats::chisq.test(tb, correct = FALSE)$statistic)
  as.numeric(sqrt((chi / n) / max(1L, min(nlevels(a), nlevels(b)) - 1L)))
}


#' Align one marker's distribution across batches
#'
#' WHAT: for each batch, build the monotone map that carries that batch's
#' quantiles onto the pooled reference quantiles, and apply it.
#'
#' WHY MONOTONE INTERPOLATION AND NOT A SHIFT OR A Z-SCORE: a shift corrects the
#' location of a distribution and leaves its shape, so a batch whose negative
#' population is wider stays wider and its gate still lands somewhere else. A
#' z-score assumes the spread is meaningful on both sides of zero, which is
#' false for a bimodal marker where the two modes have different variances.
#' Matching quantiles corrects the shape too, and because the map is monotone it
#' preserves the ORDER of cells within a batch -- the property that stops a
#' correction from inventing structure.
#'
#' THE GOAL IS THE MEAN OF THE BATCHES' QUANTILES, as CytoNorm's is (Van Gassen
#' et al. 2020), not the quantiles of every cell pooled. A pooled goal weights
#' each batch by its cell count, so the batch holding most cells sets the
#' scale everything is mapped onto, and when the batches differ in which
#' samples they hold the goal carries that imbalance into every batch.
#' `goal = "cells"` keeps the pooled form.
#'
#' @param x numeric vector for one marker, across all cells
#' @param batch batch label per cell
#' @param probs quantile grid used to build the map
#' @param goal "batch_mean" (default) or "cells"; see above.
#' @param goal_batches batches the goal is built from, or NULL for every
#'   batch; see [align_within_groups()] for why it is restricted.
#' @return numeric vector, corrected
#' @keywords internal
align_quantiles <- function(x, batch, probs = seq(0, 1, length.out = 101),
                            goal = c("batch_mean", "cells"), goal_batches = NULL) {
  goal <- match.arg(goal)
  ok <- is.finite(x) & !is.na(batch)
  if (sum(ok) < 10L) return(x)
  in_goal <- ok & (is.null(goal_batches) | batch %in% goal_batches)
  qb <- lapply(unique(batch[in_goal]), function(b) {
    i <- in_goal & batch == b
    if (sum(i) < 10L) NULL else stats::quantile(x[i], probs, names = FALSE)
  })
  qb <- qb[!vapply(qb, is.null, logical(1))]
  ref <- if (identical(goal, "cells") || !length(qb))
    stats::quantile(x[if (any(in_goal)) in_goal else ok], probs, na.rm = TRUE,
                    names = FALSE)
  else rowMeans(do.call(cbind, qb))
  out <- x
  for (b in unique(batch[ok])) {
    i <- ok & batch == b
    if (sum(i) < 10L) next
    q <- stats::quantile(x[i], probs, na.rm = TRUE, names = FALSE)
    # Ties in the batch quantiles (a marker that is constant over part of its
    # range) make approx() ambiguous; jitter-free deduplication keeps the map a
    # function without perturbing the data.
    keep <- !duplicated(q)
    if (sum(keep) < 2L) next
    out[i] <- stats::approx(q[keep], ref[keep], xout = x[i],
                            rule = 2, ties = "ordered")$y
  }
  out
}


#' Align each batch towards a goal that respects the design
#'
#' WHY NOT ONE POOLED GOAL. Mapping each batch's distribution onto the pooled
#' distribution of every sample assumes the batches hold the same mixture of
#' biology. Where one batch holds mostly patients and another mostly controls,
#' the pooled goal is a blend of the two groups, each batch is pulled towards
#' it, and a real difference between the groups is reduced along with the batch
#' effect. That homogeneity is exactly what anchor samples exist to avoid
#' assuming (Schuyler et al. 2019). Without anchors, CytoNorm 2.0 tailors its
#' goal distribution to the experimental design (Quintelier et al. 2025). With
#' anchors in the sheet, [correct_batch_anchor()] learns the maps from them.
#'
#' WHAT IS DONE. Each study group is aligned separately: a batch's cells of
#' group g are mapped onto group g's goal, the mean of its quantiles over the
#' batches EVERY group was measured in (see [common_batches()] and
#' [align_quantiles()]). A batch effect common to the groups is removed in each
#' of them, and the groups keep whatever separates them. Cells with no group
#' are aligned towards the same batches.
#'
#' WHY THE GOAL USES ONLY THE SHARED BATCHES. Each group's goal carries the
#' mean batch effect of the batches it is built from. Built from each group's
#' own batches, two groups measured in different batches end on different
#' scales: with batch 2 reading one unit high, a group measured in batch 1
#' alone stayed where it was while a group spread over both moved half a unit
#' up, so a correction meant to remove a batch effect put a 0.5 difference
#' between groups of identical cells. Built from the same batches for every
#' group, every goal carries the same batch effect. Where no batch holds every
#' group there is no shared scale to align to, and nothing is moved.
#'
#' @param x numeric vector for one marker.
#' @param batch batch label per cell.
#' @param group study group per cell, or NULL for one goal over all cells.
#' @param goal passed to [align_quantiles()].
#' @return numeric vector, corrected.
#' @keywords internal
align_within_groups <- function(x, batch, group = NULL, goal = "batch_mean") {
  if (is.null(group) || length(unique(group[!is.na(group)])) < 2L)
    return(align_quantiles(x, batch, goal = goal))
  shared <- common_batches(batch[is.finite(x)], group[is.finite(x)])
  if (!length(shared)) return(x)
  out <- x
  for (g in unique(group[!is.na(group)])) {
    i <- which(!is.na(group) & group == g)
    out[i] <- align_quantiles(x[i], batch[i], goal = goal, goal_batches = shared)
  }
  na <- which(is.na(group))
  if (length(na)) out[na] <- align_quantiles(x[na], batch[na], goal = goal,
                                             goal_batches = shared)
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
  per <- lapply(split(as.character(batch[ok]), as.character(group[ok])),
                function(b) { tb <- table(b); names(tb)[tb >= min_cells] })
  if (!length(per)) return(character(0))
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

#' Align quantiles within each cell type rather than over the whole file
#'
#' WHY THIS EXISTS. Whole-file alignment moves every cell of a sample by the
#' same map. That is only right when the batch effect is also the same for every
#' cell, and it usually is not: a shift in a detector moves a bright population
#' and a dim one by different amounts, so one map fitted to the pooled
#' distribution over-corrects one and under-corrects the other. Worse, a file's
#' pooled density peaks move with the biology as well as with the batch, so a
#' per-file map can remove the difference it was meant to preserve.
#'
#' Fitting one map per cell type is the published answer to that, and is what
#' CytoNorm does (Van Gassen et al. 2020; CytoNorm 2.0, Quintelier et al.,
#' Cytometry A, 2025). It is implemented here rather than by calling that
#' package for two reasons, both recorded so nobody has to rediscover them:
#' CytoNorm installs only from GitHub, which breaks the dated-snapshot
#' guarantee the Docker image rests on, and its API is file-based
#' (`QuantileNorm.train()` takes FCS paths and `QuantileNorm.normalize()` writes
#' new FCS to disk), while correction here happens on an in-memory matrix that
#' has already been read, transformed and gated.
#'
#' The clustering comes from [run_unsupervised_clusters()], which is already
#' seeded, already stream-safe, and already falls back to a built-in SOM when
#' FlowSOM is absent. So this path adds no dependency the package did not
#' already have.
#'
#' CELLS WITHOUT A CLUSTER. Incomplete cases get no label. They are aligned
#' whole-file rather than left alone, because a matrix where some rows are
#' corrected and others are not is worse than either choice applied
#' consistently. The count is logged.
#'
#' @param tmat numeric matrix, cells x markers, already transformed
#' @param batch batch label per cell
#' @param markers markers to align
#' @param k number of cell-type clusters to fit
#' @param seed RNG seed, passed through so a run reproduces
#' @return list(tmat, clusters, method)
#' @keywords internal
align_quantiles_by_cluster <- function(tmat, batch, markers, k = 10L,
                                       seed = 42L, group = NULL,
                                       goal = "batch_mean") {
  # CLUSTER ON ROUGHLY ALIGNED DATA, NOT ON THE RAW MATRIX.
  #
  # Measured, and the reason this two-stage form exists: cluster the raw matrix
  # and a large batch shift becomes the dominant source of variance, so the
  # clusters ARE the batches. Every cluster then holds one batch, has nothing to
  # align against, and the correction silently does almost nothing. On a
  # synthetic three-batch shift of 1.5 units, per-cluster alignment fitted this
  # way left a mean between-batch gap of 1.296 against whole-file alignment's
  # 0.003.
  #
  # So the clustering is fitted on a whole-file-aligned COPY, which removes the
  # gross shift and lets the SOM find cell types instead of batches. The
  # per-cluster maps are then fitted on the ORIGINAL values, because the point of
  # the method is the per-type map, not a correction applied twice.
  #
  # This is the same reasoning CytoNorm applies when it fits its clustering on
  # comparable material rather than on the raw batches.
  pre <- tmat
  for (m in markers) pre[, m] <- align_quantiles(pre[, m], batch)
  cl <- run_unsupervised_clusters(as.data.frame(pre), colnames(pre),
                                  n_clusters = k, seed = seed)
  if (is.null(cl) || all(is.na(cl$cluster))) {
    log_msg("  cluster-aware alignment: clustering produced no labels, ",
            "falling back to whole-file alignment")
    for (m in markers) tmat[, m] <- align_quantiles(tmat[, m], batch)
    return(list(tmat = tmat, clusters = 0L,
                method = "whole-file (clustering unavailable)"))
  }
  lab <- cl$cluster
  ks <- sort(unique(lab[!is.na(lab)]))
  for (cc in ks) {
    i <- which(!is.na(lab) & lab == cc)
    # A cluster that is tiny, or that sits inside a single batch, has nothing to
    # align against. align_quantiles() already returns its input unchanged in
    # that case; skipping here avoids the work and keeps the log honest.
    if (length(i) < 20L || length(unique(batch[i][!is.na(batch[i])])) < 2L) next
    for (m in markers) tmat[i, m] <- align_within_groups(tmat[i, m], batch[i], group[i], goal)
  }
  n_na <- sum(is.na(lab))
  if (n_na > 0L) {
    i <- which(is.na(lab))
    for (m in markers) tmat[i, m] <- align_within_groups(tmat[i, m], batch[i], group[i], goal)
    log_msg("    ", n_na, " cell(s) had no cluster label and were aligned ",
            "whole-file")
  }
  list(tmat = tmat, clusters = length(ks),
       method = paste0("per-cluster over ", length(ks), " cluster(s); ",
                       cl$method))
}


#' Correct batch effects in the transformed marker matrix
#'
#' WHAT IT DOES: aligns each marker's distribution across batches, after
#' checking that batch and biological group are separable enough for that to be
#' meaningful.
#'
#' TWO METHODS. `"quantile"` fits one map per marker over the whole file.
#' `"cluster"` fits one map per marker per cell type, the idea CytoNorm is built
#' on and what a whole-file map cannot do; see [align_quantiles_by_cluster()].
#' `"cytonorm"` is still accepted for `"cluster"`, with a note: it is not the
#' CytoNorm package, which learns its maps from anchor samples, and the name
#' claimed otherwise.
#'
#' THE GOAL. With `group` supplied and `goal = "group"`, the default, each study
#' group is aligned towards the mean of its quantiles over the batches every
#' group was measured in, and nothing is corrected where no batch holds every
#' group; see [align_within_groups()]. `goal = "pooled"` aligns every batch towards all
#' samples together, which assumes the batches hold the same biology.
#'
#' THE METHOD IS CHOSEN AFTER THE REFUSAL, NEVER BEFORE IT. A better alignment
#' algorithm does not make a confounded design correctable. Where Cramer's V
#' says batch and group are close to the same variable, both methods are refused
#' identically, and `force = TRUE` remains the only way past.
#'
#' WHAT IT REFUSES TO DO: correct when Cramer's V between batch and group
#' exceeds `max_cramers_v`. At that point the two are close to the same
#' variable, and any correction removes the effect being looked for. Passing
#' `force = TRUE` proceeds and records the decision in the returned object so it
#' reaches the run manifest.
#'
#' This is descriptive of intensity only. It does not touch the gate hierarchy,
#' which is derived per sample and is already batch-local by construction.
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
#' r <- correct_batch(as.matrix(x$cells[, markers]), batch = x$cells$day,
#'                    group = x$cells$cohort)
#' r$corrected
#' r$cramers_v
#' # median of the CD3-positive cells per day, before and after
#' cd3 <- x$cells$CD3 > 2
#' tapply(x$cells$CD3[cd3], x$cells$day[cd3], median)
#' tapply(r$tmat[cd3, "CD3"], x$cells$day[cd3], median)
#' @export
correct_batch <- function(tmat, batch, group = NULL, markers = NULL,
                          max_cramers_v = NULL, force = FALSE,
                          method = c("quantile", "cluster", "cytonorm"),
                          cluster_k = 10L, seed = 42L,
                          goal = c("group", "pooled")) {
  method <- match.arg(method)
  goal <- match.arg(goal)
  if (identical(method, "cytonorm")) {
    log_msg("  NOTE --batch-method cytonorm runs cyRAVEN's per-cell-type ",
            "quantile alignment ('cluster'), not the CytoNorm package: no ",
            "anchor samples are used")
    method <- "cluster"
  }
  tmat <- as.matrix(tmat)
  if (is.null(markers)) markers <- colnames(tmat)
  markers <- intersect(markers, colnames(tmat))
  nb <- length(unique(batch[!is.na(batch)]))
  if (nb < 2L)
    return(list(tmat = tmat, cramers_v = NA_real_, corrected = FALSE,
                markers = character(0), method = method,
                reason = "only one batch level -- nothing to correct"))

  # THE REFUSAL COMES FIRST. Nothing about the choice of method is consulted
  # above this point, so both methods are refused on identical evidence.
  v <- if (!is.null(group)) cramers_v(batch, group) else NA_real_
  if (is.null(max_cramers_v))
    max_cramers_v <- if (!is.null(group)) cramers_v_limit(batch, group) else 0.5
  if (!is.na(v) && v > max_cramers_v && !isTRUE(force)) {
    log_msg("  batch correction REFUSED: Cramer's V(batch, group) = ",
            round(v, 3), " > ", round(max_cramers_v, 3))
    log_msg("    At this overlap, removing the batch and removing the ",
            "biological effect are the same operation. Re-run with ",
            "--force-batch-correction to proceed anyway.")
    log_msg("    This applies to every method: --batch-method changes HOW a ",
            "correction is fitted, never WHETHER one is defensible.")
    return(list(tmat = tmat, cramers_v = v, corrected = FALSE,
                markers = character(0), method = method, max_cramers_v = max_cramers_v,
                reason = sprintf("refused: batch confounded with group (V = %.3f)", v)))
  }

  gg <- if (identical(goal, "group")) group else NULL
  qgoal <- if (identical(goal, "group")) "batch_mean" else "cells"
  if (!is.null(gg) && length(unique(gg[!is.na(gg)])) > 1L &&
      !length(common_batches(batch, gg))) {
    log_msg("  batch correction NOT APPLIED: no batch holds cells of every ",
            "group, so the groups have no shared batch to be aligned towards ",
            "and any goal would carry a different batch effect for each")
    return(list(tmat = tmat, cramers_v = v, corrected = FALSE,
                markers = character(0), method = method, max_cramers_v = max_cramers_v,
                reason = "not applied: no batch holds cells of every group"))
  }
  how <- "whole-file, one map per marker"
  if (identical(method, "cluster")) {
    cres <- align_quantiles_by_cluster(tmat, batch, markers, k = cluster_k,
                                       seed = seed, group = gg, goal = qgoal)
    tmat <- cres$tmat
    how <- cres$method
  } else {
    for (m in markers) tmat[, m] <- align_within_groups(tmat[, m], batch, gg, qgoal)
  }
  how <- paste0(how, if (!is.null(gg) && length(unique(gg[!is.na(gg)])) > 1L)
                       paste0("; each group aligned to the mean of its quantiles over the ",
                              length(common_batches(batch, gg)), " batch(es) holding every group")
                     else if (identical(qgoal, "cells")) "; aligned to every cell pooled"
                     else "; aligned to the mean of the batches' quantiles")
  reason <- if (!is.na(v) && v > max_cramers_v)
    sprintf("FORCED despite confounding (V = %.3f)", v)
  else sprintf("corrected across %d batches (V = %s)", nb,
               if (is.na(v)) "not assessed" else sprintf("%.3f", v))
  log_msg("  batch correction [", method, "]: ", reason, ", ",
          length(markers), " marker(s); ", how)
  list(tmat = tmat, cramers_v = v, corrected = TRUE, markers = markers,
       reason = reason, method = method, how = how, max_cramers_v = max_cramers_v)
}
