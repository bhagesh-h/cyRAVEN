# What compensation each file had, and whether its matrix is plausible
#
# An uncompensated file runs without an error and shows double-positive cells
# that do not exist. maybe_compensate() records whether a matrix was applied.
# Two more cases are checked here: a matrix without any value off its diagonal,
# and files of one acquisition day with different matrices.
#
# The condition number and the distance to the matrices of the other files have
# no published limits and are reported without a flag. Whether the coefficients
# are right cannot be seen from the matrix; see residual_spillover_pairs().

#' The compensation status of one file, as a short category
#'
#' @param compensation the string [maybe_compensate()] records
#' @return one of "applied", "no effect", "declared unmixed", "not applied" or
#'   "unknown"
#' @keywords internal
compensation_category <- function(compensation) {
    st <- as.character(compensation %||% NA_character_)
    out <- rep("unknown", length(st))
    out[grepl("^compensated", st)] <- "applied"
    out[grepl("^no effect", st)] <- "no effect"
    out[grepl("^unmixed", st)] <- "declared unmixed"
    out[grepl("^not applied", st)] <- "not applied"
    out
}

#' Off-diagonal summary of a spillover matrix
#'
#' Row i, column j is the fraction of detector i's fluorochrome seen in
#' detector j (FCS 3.1, `$SPILLOVER`).
#'
#' @param m square matrix with detector column names
#' @return list of the largest coefficient and its pair, how many coefficients
#'   are negative or above 1, and the 2-norm condition number
#' @keywords internal
spillover_matrix_summary <- function(m) {
    o <- m
    diag(o) <- NA_real_
    i <- which.max(o)
    at <- if (length(i)) arrayInd(i, dim(o)) else matrix(NA_integer_, 1L, 2L)
    list(
        max_off_diagonal = if (length(i)) o[i] else NA_real_,
        max_pair = if (length(i)) {
            paste(colnames(m)[at[1L]], "->", colnames(m)[at[2L]])
        } else {
            NA_character_
        },
        n_negative = sum(o < 0, na.rm = TRUE),
        n_above_1 = sum(o > 1, na.rm = TRUE),
        condition_number = tryCatch(
            kappa(m, exact = TRUE),
            error = function(e) NA_real_
        )
    )
}

#' Group files by the spillover matrix they hold
#'
#' Programs write the keyword with different numbers of digits, so two copies of
#' one matrix are not bit-identical. Matrices with the same detectors whose
#' coefficients all agree within `tol` count as one; at 1e-4 the difference is
#' 1 unit in a receiver for 10,000 units of the source.
#'
#' @param mats list of matrices, NULL where a file has none
#' @param tol largest difference between coefficients of one matrix
#' @return integer id per file, NA where there is no matrix
#' @keywords internal
spillover_matrix_ids <- function(mats, tol = 1e-4) {
    id <- rep(NA_integer_, length(mats))
    seen <- list()
    for (i in which(vapply(mats, is.matrix, logical(1)))) {
        m <- mats[[i]]
        hit <- which(vapply(
            seen,
            function(s) {
                identical(colnames(s), colnames(m)) &&
                    max(abs(unname(s) - unname(m))) < tol
            },
            logical(1)
        ))
        if (!length(hit)) {
            seen[[length(seen) + 1L]] <- m
            hit <- length(seen)
        }
        id[i] <- hit[1L]
    }
    id
}

#' Compensation status and spillover matrix of every file
#'
#' One row per file. Files holding the same matrix share a `matrix_id`
#' ([spillover_matrix_ids()]); `matrix_n_dates` and `matrix_span_days` are the
#' acquisition dates that matrix was used on. A matrix is right for the
#' instrument settings and reagents its controls were recorded with, so one
#' matrix over a long span is a reason to look at
#' [residual_spillover_pairs()], not an error in itself.
#' `max_diff_from_median` is the largest absolute difference between a file's
#' coefficients and the median, coefficient by coefficient, over the files with
#' the same detectors.
#'
#' `flags` names what a reader should look at:
#' * `no off-diagonal values`: the matrix compensates nothing;
#' * `negative coefficient`: a fluorochrome cannot emit negative light, though
#'   a fitted matrix can hold small negative values;
#' * `coefficient above 1`: a fluorochrome brighter in another detector than in
#'   its own;
#' * `several matrices on one acquisition date`: files of one day and one panel
#'   were not compensated alike.
#'
#' @param reads per-sample reads, each carrying `compensation`, the matrix
#'   `spillover` ([maybe_compensate()]) and `keywords`
#' @return data.frame, or NULL without reads
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' # the simulated files hold no spillover matrix; give each one a matrix
#' detectors <- c("FITC-A", "PE-A")
#' for (s in names(x$reads)) {
#'     x$reads[[s]]$spillover <- matrix(
#'         c(1, 0.01, 0.15, 1),
#'         2,
#'         dimnames = list(NULL, detectors)
#'     )
#' }
#' x$reads$S04$spillover[1, 2] <- 0.35
#' status <- compensation_status(x$reads)
#' status[, c(
#'     "sample_id",
#'     "max_off_diagonal",
#'     "max_pair",
#'     "matrix_id",
#'     "max_diff_from_median"
#' )]
#' @export
compensation_status <- function(reads) {
    if (!length(reads)) {
        return(NULL)
    }
    ids <- names(reads) %||%
        vapply(reads, function(r) as.character(r$sample_id), "")
    mats <- lapply(reads, function(r) r$spillover)
    has <- vapply(mats, is.matrix, logical(1))
    dets <- vapply(
        mats,
        function(m) {
            if (is.matrix(m)) {
                paste(colnames(m), collapse = "\r")
            } else {
                NA_character_
            }
        },
        ""
    )
    mid <- spillover_matrix_ids(mats)
    dates <- parse_fcs_date(acquisition_dates(reads))
    day <- as.character(dates)
    flagged <- function(...) paste(c(...), collapse = "; ")
    rows <- lapply(seq_along(reads), function(i) {
        r <- reads[[i]]
        m <- mats[[i]]
        cat_i <- compensation_category(r$compensation)
        s <- if (has[i]) {
            spillover_matrix_summary(m)
        } else {
            list(
                max_off_diagonal = NA_real_,
                max_pair = NA_character_,
                n_negative = NA_integer_,
                n_above_1 = NA_integer_,
                condition_number = NA_real_
            )
        }
        diff <- NA_real_
        diff_pair <- NA_character_
        if (has[i]) {
            same <- which(has & dets == dets[i])
            if (length(same) >= 3L) {
                a <- array(
                    unlist(lapply(mats[same], unname)),
                    c(dim(m), length(same))
                )
                d <- abs(unname(m) - apply(a, 1:2, stats::median))
                k <- which.max(d)
                diff <- d[k]
                if (diff > 0) {
                    at <- arrayInd(k, dim(d))
                    diff_pair <- paste(
                        colnames(m)[at[1L]],
                        "->",
                        colnames(m)[at[2L]]
                    )
                }
            }
        }
        used <- if (has[i]) {
            unique(stats::na.omit(dates[mid %in% mid[i]]))
        } else {
            NULL
        }
        peers <- has & !is.na(day) & day %in% day[i] & dets %in% dets[i]
        data.frame(
            sample_id = ids[i],
            file = basename(as.character(r$file %||% NA_character_)),
            method = separation_method(
                cat_i,
                r$keywords[["$CYT"]] %||% NA_character_
            ),
            status = cat_i,
            detail = as.character(r$compensation %||% NA_character_),
            n_detectors = if (has[i]) ncol(m) else NA_integer_,
            max_off_diagonal = signif(s$max_off_diagonal, 4),
            max_pair = s$max_pair,
            n_negative = s$n_negative,
            n_above_1 = s$n_above_1,
            condition_number = signif(s$condition_number, 4),
            matrix_id = mid[i],
            matrix_n_dates = if (length(used)) length(used) else NA_integer_,
            matrix_span_days = if (length(used)) {
                as.integer(diff(range(as.numeric(used))))
            } else {
                NA_integer_
            },
            max_diff_from_median = signif(diff, 4),
            max_diff_pair = diff_pair,
            flags = flagged(
                if (cat_i == "no effect") "no off-diagonal values",
                if (has[i] && s$n_negative > 0L) "negative coefficient",
                if (has[i] && s$n_above_1 > 0L) "coefficient above 1",
                if (has[i] && length(unique(mid[peers])) > 1L) {
                    "several matrices on one acquisition date"
                }
            ),
            stringsAsFactors = FALSE
        )
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}
