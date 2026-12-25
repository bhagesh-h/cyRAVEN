# Explore mode: unsupervised analysis beside the declared one
#
# The declared analysis scores the populations of a specification within the
# parent gate. It cannot find a population that is not declared. Explore mode
# takes the single cells of each file (the scatter and singlet gates, which need
# no specification) and every eligible channel, embeds and clusters them without
# a specification, and reports the result, as cyCONDOR and FlowSOM do.
#
# Where the declared analysis has run, explore can use the cofactor derived from
# the panel, the threshold of every marker in every sample, the staining QC and
# the check of batch against group. A cluster is then described by the share of
# its cells above the threshold of their own sample, for example "CD19+ HLA-DR+
# CD3- CD14-". Abundances are tested per donor with Benjamini-Hochberg
# correction and an effect size.
#
# Without a config, explore uses a pooled cofactor and 2-means on the medians of
# the clusters for the QC gate. Every such fallback is recorded in
# `explore_provenance.csv`.
#
# Everything is written to <outdir>/explore/. No other output changes.
# tests/testthat/test-explore.R runs the pipeline with and without the flag and
# compares the files.
#
# Every eligible channel is used, with scatter and viability, so that the QC
# gate can find debris (CD45 low), dead cells (viability high) and granulocytes
# (side scatter high). Some clusters are therefore divided by scatter and not by
# lineage. `--explore-markers` replaces the list and `--explore-exclude` removes
# channels from it.

#' Eligible explore features for a panel
#'
#' Every fluorescence marker the panel resolves, plus scatter, minus anything
#' excluded. Unlike [select_umap_features()] there is no lineage preference: the
#' point of explore mode is to assume nothing about which channels matter.
#'
#' @param panel_markers Character vector of marker names in the panel.
#' @param scatter_names Character vector of scatter channel names.
#' @param prefer Optional explicit list; when given it replaces the default
#'   entirely and only its intersection with what is available is used.
#' @param exclude Channels to drop.
#' @return Character vector of feature names.
#' @keywords internal
explore_features <- function(
    panel_markers,
    scatter_names = character(0),
    prefer = NULL,
    exclude = NULL
) {
    feats <- if (!is.null(prefer) && length(prefer)) {
        intersect(prefer, c(panel_markers, scatter_names))
    } else {
        c(panel_markers, scatter_names)
    }
    feats <- setdiff(feats, exclude %||% character(0))
    unique(feats[!is.na(feats) & nzchar(feats)])
}

#' Transformed matrix over every eligible channel for one sample
#'
#' Mirrors how the declared path builds `tmat`, with one difference: it is not
#' restricted to the channels a specification happens to reference. Fluorescence
#' goes through the panel transform; scatter is log10, because it is strictly
#' positive and spans decades and the arcsinh cofactor derived for fluorescence
#' is meaningless on it.
#'
#' @param rd One element of `reads`.
#' @param feats Feature names wanted.
#' @param tr Transform object from [make_transform()].
#' @return Numeric matrix, cells x features.
#' @keywords internal
explore_matrix <- function(rd, feats, tr, rows = NULL) {
    fl <- intersect(feats, names(rd$marker_cols))
    sc <- intersect(feats, names(rd$scatter_cols))
    # The rows are selected before the transform, so --explore-cells-per-sample
    # also limits the memory. Transforming all events first would need about 770
    # MB for 4 million events and 24 channels. The result is the same, because
    # every transform of make_transform() works on single values with fixed
    # parameters. The cells are drawn with the same seed.
    idx <- rows %||% seq_len(nrow(rd$exprs))
    n <- length(idx)
    out <- NULL
    if (length(fl)) {
        out <- vapply(
            fl,
            function(m) tr$fn(rd$exprs[idx, rd$marker_cols[[m]]], m),
            numeric(n)
        )
        if (!is.matrix(out)) {
            out <- matrix(out, nrow = n, dimnames = list(NULL, fl))
        }
    }
    if (length(sc)) {
        sm <- vapply(
            sc,
            function(k) log10(pmax(rd$exprs[idx, rd$scatter_cols[[k]]], 1)),
            numeric(n)
        )
        if (!is.matrix(sm)) {
            sm <- matrix(sm, nrow = n, dimnames = list(NULL, sc))
        }
        out <- if (is.null(out)) sm else cbind(out, sm)
    }
    out
}

#' Split per-cluster medians into a low and a high mode
#'
#' 2-means on one column of per-cluster medians. Used only when no per-sample
#' threshold is available, i.e. standalone explore. Returns the indices of the
#' HIGH group and the boundary between them, or NULL when the split is not
#' meaningful (fewer than 3 clusters, or no separation).
#'
#' @param v Numeric vector, one median per cluster.
#' @param seed Integer seed.
#' @return list(high = integer, cut = numeric) or NULL.
#' @keywords internal
two_mode_split <- function(v, seed = 42L) {
    v <- as.numeric(v)
    ok <- is.finite(v)
    if (sum(ok) < 3L) {
        return(NULL)
    }
    if (diff(range(v[ok])) <= .Machine$double.eps) {
        return(NULL)
    }
    withr::with_seed(seed, {
        km <- try(
            stats::kmeans(matrix(v[ok], ncol = 1), centers = 2L, nstart = 10L),
            silent = TRUE
        )
    })
    if (inherits(km, "try-error")) {
        return(NULL)
    }
    hi_cluster <- which.max(km$centers[, 1])
    hi_idx <- which(ok)[km$cluster == hi_cluster]
    cut <- mean(c(
        max(v[setdiff(which(ok), hi_idx)], na.rm = TRUE),
        min(v[hi_idx], na.rm = TRUE)
    ))
    list(high = hi_idx, cut = cut)
}

#' Fraction of each cluster's cells positive for each marker
#'
#' Each cell is judged against the threshold of its own sample, so samples with
#' bright and dim staining are not compared with one common cut. Where a sample
#' has no threshold for a marker, the pooled median per cluster is used.
#'
#' @param X Transformed matrix, cells x features.
#' @param cluster Integer cluster per cell.
#' @param sample_id Character sample id per cell.
#' @param thr_by_sample Named list: sample id -> named numeric vector of
#'   thresholds on the transformed scale. May be empty.
#' @return Numeric matrix, clusters x features, values in `[0, 1]`, with
#'   attribute "source" naming how each feature was called.
#' @keywords internal
explore_positivity <- function(X, cluster, sample_id, thr_by_sample = list()) {
    feats <- colnames(X)
    ks <- sort(unique(cluster))
    # Called twice with differently typed cluster ids: raw integers for the
    # coarse QC pass, and already-prefixed "k1"/"k2" strings for the final
    # clustering. Prefixing unconditionally produced "kk1" rownames, and every
    # later pos[ks, ] lookup then failed with "subscript out of bounds".
    rn <- if (is.numeric(cluster)) paste0("k", ks) else as.character(ks)
    pos <- matrix(
        NA_real_,
        nrow = length(ks),
        ncol = length(feats),
        dimnames = list(rn, feats)
    )
    src <- setNames(rep("pooled_median", length(feats)), feats)

    for (f in feats) {
        thr_vec <- rep(NA_real_, length(cluster))
        if (length(thr_by_sample)) {
            tv <- vapply(
                thr_by_sample,
                function(t) {
                    # `[[` on a named numeric vector stops for a name that is
                    # absent, and scatter channels have no threshold, so the
                    # name is checked first.
                    if (!f %in% names(t)) {
                        return(NA_real_)
                    }
                    v <- t[[f]]
                    if (is.null(v) || !is.finite(v)) NA_real_ else as.numeric(v)
                },
                numeric(1)
            )
            have <- names(tv)[is.finite(tv)]
            if (length(have)) {
                hit <- sample_id %in% have
                thr_vec[hit] <- tv[sample_id[hit]]
                src[[f]] <- if (all(hit)) {
                    "per_sample_threshold"
                } else {
                    "per_sample_threshold_partial"
                }
            }
        }
        # Anything with no per-sample threshold falls back to the pooled median
        # of that feature, which is what an unsupervised tool has available.
        if (anyNA(thr_vec)) {
            med <- stats::median(X[, f], na.rm = TRUE)
            thr_vec[is.na(thr_vec)] <- med
        }
        above <- X[, f] > thr_vec
        for (i in seq_along(ks)) {
            sel <- cluster == ks[i]
            pos[i, f] <- if (any(sel)) {
                mean(above[sel], na.rm = TRUE)
            } else {
                NA_real_
            }
        }
    }
    attr(pos, "source") <- src
    pos
}

#' Phenotype string for each cluster
#'
#' `CD19+ HLA-DR+ CD3- CD14-`, from the positivity fractions. A marker is `+`
#' above `hi` and `-` below `lo`. In between it is left out, because the cluster
#' is mixed for it.
#'
#' @param pos Matrix from [explore_positivity()].
#' @param hi,lo Fractions bounding a positive and a negative call.
#' @param max_markers Most markers to name, highest |evidence| first.
#' @return Character vector, one phenotype per cluster.
#' @keywords internal
explore_phenotype <- function(pos, hi = 0.65, lo = 0.20, max_markers = 6L) {
    apply(pos, 1, function(r) {
        calls <- character(0)
        ev <- numeric(0)
        for (f in names(r)) {
            v <- r[[f]]
            if (!is.finite(v)) {
                next
            }
            if (v >= hi) {
                calls <- c(calls, paste0(f, "+"))
                ev <- c(ev, v)
            } else if (v <= lo) {
                calls <- c(calls, paste0(f, "-"))
                ev <- c(ev, 1 - v)
            }
        }
        if (!length(calls)) {
            return("unresolved")
        }
        o <- order(ev, decreasing = TRUE)
        paste(
            calls[o][seq_len(min(max_markers, length(calls)))],
            collapse = " "
        )
    })
}

#' Cluster-level QC gate
#'
#' Clusters coarsely and then judges whole clusters by their marker profile, as
#' cyCONDOR does, so that no cutoff per event is needed:
#'
#' * `debris`: the leukocyte marker is low;
#' * `dead`: the viability marker is high;
#' * `saturated`: in the top percentile of most channels at once, which means
#'   aggregates or doublets.
#'
#' Where thresholds per sample exist, the calls for the leukocyte and the
#' viability marker use them.
#'
#' @param pos Positivity matrix from [explore_positivity()].
#' @param med Per-cluster medians, clusters x features.
#' @param sizes Cells per cluster.
#' @param leukocyte,viability Channel names, or NULL.
#' @param have_thresholds Whether `pos` was built from per-sample thresholds.
#' @param low_from_pos Whether the leukocyte (debris) call reads `pos`; TRUE
#'   with per-sample thresholds, or in blind mode with each file's CD45 debris
#'   reference (the rest of `pos` then falls back to medians and is not read).
#' @param drop_dead Whether to drop the dead call.
#' @param sat_quantile,sat_min_fraction Saturation rule.
#' @param seed Integer seed.
#' @return data.frame with one row per cluster and a `call` column.
#' @keywords internal
explore_qc_gate <- function(
    pos,
    med,
    sizes,
    leukocyte = NULL,
    viability = NULL,
    have_thresholds = FALSE,
    drop_dead = TRUE,
    sat_quantile = 0.99,
    sat_min_fraction = 0.7,
    seed = 42L,
    low_from_pos = have_thresholds
) {
    ks <- rownames(pos)
    call <- rep("keep", length(ks))
    basis <- rep(NA_character_, length(ks))

    mark_low <- function(chan, label) {
        if (is.null(chan) || !chan %in% colnames(pos)) {
            return(invisible(NULL))
        }
        if (low_from_pos) {
            lowi <- which(pos[, chan] < 0.5)
            why <- if (have_thresholds) {
                "below the sample's own threshold in most of its cells"
            } else {
                "below its file's debris reference in most of its cells"
            }
        } else {
            sp <- two_mode_split(med[, chan], seed = seed)
            if (is.null(sp)) {
                return(invisible(NULL))
            }
            lowi <- setdiff(seq_along(ks), sp$high)
            why <- "in the low mode of a 2-means split on per-cluster medians"
        }
        sel <- lowi[call[lowi] == "keep"]
        call[sel] <<- label
        basis[sel] <<- why
        invisible(NULL)
    }
    mark_high <- function(chan, label) {
        if (is.null(chan) || !chan %in% colnames(pos)) {
            return(invisible(NULL))
        }
        if (have_thresholds) {
            hii <- which(pos[, chan] >= 0.5)
            why <- "above the sample's own threshold in most of its cells"
        } else {
            sp <- two_mode_split(med[, chan], seed = seed)
            if (is.null(sp)) {
                return(invisible(NULL))
            }
            hii <- sp$high
            why <- "in the high mode of a 2-means split on per-cluster medians"
        }
        sel <- hii[call[hii] == "keep"]
        call[sel] <<- label
        basis[sel] <<- why
        invisible(NULL)
    }

    # Saturation first: an aggregate is bright everywhere, including the
    # leukocyte marker, so calling it debris or dead would mislabel it.
    if (ncol(med) >= 3L) {
        tops <- vapply(
            colnames(med),
            function(f) {
                med[, f] >=
                    stats::quantile(med[, f], sat_quantile, na.rm = TRUE)
            },
            logical(nrow(med))
        )
        if (!is.matrix(tops)) {
            tops <- matrix(tops, nrow = nrow(med))
        }
        frac_top <- rowMeans(tops, na.rm = TRUE)
        sat <- which(frac_top >= sat_min_fraction)
        call[sat] <- "saturated"
        basis[sat] <- sprintf(
            "top %.0f%% in >= %.0f%% of channels at once",
            100 * (1 - sat_quantile),
            100 * sat_min_fraction
        )
    }

    mark_low(leukocyte, "debris")
    if (isTRUE(drop_dead)) {
        mark_high(viability, "dead")
    }

    data.frame(
        cluster = ks,
        cells = as.integer(sizes),
        pct = round(100 * sizes / sum(sizes), 3),
        call = call,
        basis = basis,
        stringsAsFactors = FALSE
    )
}
