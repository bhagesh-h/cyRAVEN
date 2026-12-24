# Where a model trained on the other donors disagrees with a label
#
# gate_transferability() tests whether a two-marker gate holds on a donor it was
# not fitted to. This function does the same for the labels, with all markers:
# it counts the cells that look like another population according to the labels
# of the other donors. A misplaced cut in one sample gives a group of such
# cells. Training a classifier on manual gates and testing it on other samples
# is the design of Woods et al. (AutoFlow, 2026) and Abdelaal et al. (2019,
# Cytometry A 95:769). The model does not label any cell of the results.
#
# The data are divided by donor. Cells of one donor share its staining, day and
# cuts, so a model that saw some of them would repeat a misplaced cut.
#
# Sensitivity and positive predictive value are reported per label. For a
# population of 0.03% a model that never finds it would have an accuracy of
# 99.97%.

#' Where a model trained on the other donors disagrees with a cell's label
#'
#' For each donor in turn, a k-nearest-neighbour classifier is trained on the
#' labelled cells of all other donors and gives this donor's cells a label. The
#' two are then compared, per label.
#'
#' Training cells are drawn per label, with at least `min_train` where a label
#' has that many, so that a rare one is represented. Each neighbour's vote is
#' weighted by how many cells it stands for, which brings the shares back to
#' those of the full data. A label's probability is its share of the weighted
#' votes. The markers are centred and scaled by the training cells' mean and
#' standard deviation.
#'
#' A disagreement is a question, not an error: a shifted stain in one donor, a
#' biological difference, or a label defined by something outside `features`
#' (scatter, for example) gives one as well.
#'
#' @param cells cell table carrying `external_label` and the marker columns
#' @param features marker columns the model uses
#' @param donor one entry per row of `cells`: the person, not the sample, when a
#'   person has several samples
#' @param k neighbours that vote
#' @param prob a cell counts as disagreeing when another label's probability is
#'   above this
#' @param max_cells ceiling on training cells per donor left out, and on the
#'   cells of that donor that are scored (drawn at random)
#' @param min_train smallest number of training cells for a label to be assessed
#' @param min_donors refuse below this many donors
#' @param min_cells smallest number of a donor's cells for that donor to count
#'   in the medians and worst values
#' @param cores donors run at once, by forking
#' @param seed seed for the draws
#' @return list(summary, per_donor), or NULL. Shares are fractions from 0 to 1.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' features <- c("CD3", "CD4", "CD8", "CD19", "CD14")
#' # give 50 B cells of donor D01 a wrong label
#' i <- which(
#'     x$cells$patient_id == "D01" & x$cells$population_label == "B cells"
#' )[1:50]
#' x$cells$external_label <- x$cells$population_label
#' x$cells$external_label[i] <- "Monocytes"
#' d <- label_disagreement(x$cells, features, donor = x$cells$patient_id)
#' d$summary
#' @export
label_disagreement <- function(
    cells,
    features,
    donor,
    k = 15L,
    prob = 0.8,
    max_cells = 20000L,
    min_train = 100L,
    min_donors = 3L,
    min_cells = 20L,
    cores = 1L,
    seed = 42L
) {
    keep <- !is.na(cells$external_label) & !is.na(donor)
    lab <- as.character(cells$external_label[keep])
    donor <- as.character(donor)[keep]
    X <- as.matrix(cells[keep, intersect(features, names(cells)), drop = FALSE])
    full <- colSums(!is.finite(X)) == 0
    if (any(!full)) {
        log_msg(
            "  label disagreement: left out ",
            paste(colnames(X)[!full], collapse = ", "),
            " (not measured in every sample)"
        )
    }
    X <- X[, full, drop = FALSE]
    ds <- sort(unique(donor))
    ls <- sort(unique(lab))
    if (length(ds) < min_donors || length(ls) < 2L || ncol(X) < 2L) {
        log_msg(
            "  label disagreement: needs at least ",
            min_donors,
            " donors, 2 labels and 2 markers; found ",
            length(ds),
            ", ",
            length(ls),
            " and ",
            ncol(X),
            " -- skipped"
        )
        return(NULL)
    }

    one_donor <- function(i) {
        local_draws(seed + i)
        d <- ds[i]
        rest <- split(which(donor != d), lab[donor != d])
        n_rest <- lengths(rest)
        n_take <- pmin(
            n_rest,
            pmax(min_train, round(max_cells * n_rest / sum(n_rest)))
        )
        tr <- unlist(
            Map(function(ix, n) ix[sample.int(length(ix), n)], rest, n_take),
            use.names = FALSE
        )
        weight <- rep(n_rest / n_take, n_take)
        te <- which(donor == d)
        if (length(te) > max_cells) {
            te <- sort(te[sample.int(length(te), max_cells)])
        }

        mu <- colMeans(X[tr, , drop = FALSE])
        s <- apply(X[tr, , drop = FALSE], 2, stats::sd)
        use <- s > 0
        if (!any(use)) {
            return(NULL)
        }
        z <- function(ix) {
            sweep(sweep(X[ix, use, drop = FALSE], 2, mu[use]), 2, s[use], "/")
        }
        nn <- FNN::get.knnx(z(tr), z(te), k = min(k, length(tr)))$nn.index
        votes <- matrix(0, length(te), length(ls), dimnames = list(NULL, ls))
        own <- match(lab[tr], ls)
        for (j in seq_len(ncol(nn))) {
            at <- cbind(seq_along(te), own[nn[, j]])
            votes[at] <- votes[at] + weight[nn[, j]]
        }
        votes <- votes / rowSums(votes)
        top <- max.col(votes, ties.method = "first")
        sure <- votes[cbind(seq_along(te), top)] > prob
        truth <- match(lab[te], ls)

        do.call(
            rbind,
            lapply(seq_along(ls), function(l) {
                is_l <- truth == l
                dis <- is_l & sure & top != l
                other <- if (any(dis)) {
                    sort(table(ls[top[dis]]), decreasing = TRUE)
                } else {
                    NULL
                }
                data.frame(
                    donor = d,
                    label = ls[l],
                    n_training_cells = if (ls[l] %in% names(n_take)) {
                        n_take[[ls[l]]]
                    } else {
                        0L
                    },
                    n_cells = sum(is_l),
                    n_disagree = sum(dis),
                    other_label = if (is.null(other)) {
                        NA_character_
                    } else {
                        names(other)[1L]
                    },
                    n_other_label = if (is.null(other)) {
                        0L
                    } else {
                        as.integer(other[[1L]])
                    },
                    n_same = sum(is_l & top == l),
                    n_predicted = sum(top == l),
                    stringsAsFactors = FALSE
                )
            })
        )
    }
    cores <- if (identical(.Platform$OS.type, "windows")) {
        1L
    } else {
        max(1L, as.integer(cores))
    }
    rows <- if (cores > 1L) {
        parallel::mclapply(
            seq_along(ds),
            one_donor,
            mc.cores = memory_safe_cores(
                min(cores, length(ds)),
                "label disagreement"
            ),
            mc.preschedule = FALSE
        )
    } else {
        lapply(seq_along(ds), one_donor)
    }
    bad <- vapply(rows, inherits, logical(1), "try-error")
    if (any(bad)) {
        stop(
            "label disagreement failed for ",
            sum(bad),
            " donor(s): ",
            trimws(as.character(rows[[which(bad)[1L]]])),
            call. = FALSE
        )
    }
    per <- do.call(rbind, rows)
    if (is.null(per)) {
        return(NULL)
    }

    # A label the training cells hardly contain cannot be found, whatever the
    # quality of its gate: that is no result, not a sensitivity of zero.
    per$assessed <- per$n_training_cells >= min_train
    share <- function(a, b, ok) ifelse(ok & b > 0, round(a / b, 4), NA_real_)
    per$share_disagree <- share(per$n_disagree, per$n_cells, per$assessed)
    per$sensitivity <- share(per$n_same, per$n_cells, per$assessed)
    per$ppv <- share(per$n_same, per$n_predicted, per$assessed)

    summ <- do.call(
        rbind,
        lapply(ls, function(l) {
            p <- per[per$label == l & per$assessed, , drop = FALSE]
            big <- p[p$n_cells >= min_cells, , drop = FALSE]
            worst <- if (nrow(big)) {
                which.max(big$share_disagree)
            } else {
                integer(0)
            }
            oth <- p[!is.na(p$other_label), , drop = FALSE]
            oth <- if (nrow(oth)) {
                sort(
                    tapply(oth$n_other_label, oth$other_label, sum),
                    decreasing = TRUE
                )
            } else {
                NULL
            }
            total <- function(a, b) {
                if (sum(p[[b]]) > 0) {
                    round(sum(p[[a]]) / sum(p[[b]]), 4)
                } else {
                    NA_real_
                }
            }
            data.frame(
                label = l,
                n_donors = nrow(big),
                n_cells = sum(p$n_cells),
                share_disagree = total("n_disagree", "n_cells"),
                share_disagree_median = if (nrow(big)) {
                    stats::median(big$share_disagree)
                } else {
                    NA_real_
                },
                share_disagree_worst = if (length(worst)) {
                    big$share_disagree[worst]
                } else {
                    NA_real_
                },
                worst_donor = if (
                    length(worst) && big$share_disagree[worst] > 0
                ) {
                    big$donor[worst]
                } else {
                    NA_character_
                },
                other_label = if (is.null(oth)) {
                    NA_character_
                } else {
                    names(oth)[1L]
                },
                sensitivity = total("n_same", "n_cells"),
                sensitivity_worst = if (nrow(big)) {
                    min(big$sensitivity)
                } else {
                    NA_real_
                },
                ppv = total("n_same", "n_predicted"),
                note = if (!nrow(p)) {
                    paste0(
                        "not assessed: fewer than ",
                        min_train,
                        " training cells in the other donors"
                    )
                } else if (!nrow(big)) {
                    paste0(
                        "no donor has ",
                        min_cells,
                        " scored cells of this label"
                    )
                } else {
                    ""
                },
                stringsAsFactors = FALSE
            )
        })
    )
    summ <- summ[
        order(-ifelse(is.na(summ$share_disagree), -1, summ$share_disagree)),
        ,
        drop = FALSE
    ]
    per <- per[
        per$n_cells > 0 | per$n_predicted > 0,
        c(
            "donor",
            "label",
            "n_training_cells",
            "n_cells",
            "n_disagree",
            "share_disagree",
            "other_label",
            "sensitivity",
            "ppv"
        )
    ]
    rownames(summ) <- rownames(per) <- NULL
    list(summary = summ, per_donor = per)
}
