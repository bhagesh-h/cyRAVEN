# =============================================================================
# Does a declared population hold cells of another lineage?
# =============================================================================
#
# A definition can include cells of another lineage, for example non-classical
# monocytes defined without HLA-DR, which include NK cells and granulocytes. The
# phenotype heatmap shows this but has to be read by eye.
#
# This table tests it for the lineage markers of competing definitions. For a
# population P, a marker is tested when another declared population requires it
# `above`, could match the same cells (it does not require above what P requires
# below, or the reverse), and is neither nested with P nor a subset cutting
# across it (see assign_single_labels()): CD56 for non-classical monocytes when
# NK cells are CD3- CD56+, CD19 for classical monocytes when B cells are CD19+.
# The markers of P's own subsets are left out (Monocytes split by CD16 into
# classical and intermediate is expected, not a fault), and so are markers P
# itself constrains.
#
# For each such pair it reports the share of P's cells above the marker's cut,
# and whether the marker has a density minimum inside P: two kinds of cells in
# one population. The table is descriptive: it sets no flag and changes no
# count. Whether a definition is right is the user's decision.
# =============================================================================

#' Lineage markers of competing definitions, read inside each population
#'
#' See the header of `R/population-purity.R`. For each sample, declared
#' population P and lineage marker k of a definition competing with P: the
#' share of P's cells above k's cut, and whether [density_valley()] finds a
#' minimum in k among P's cells.
#'
#' @param pops per-sample scoring results (`scored$masks`, `tmat`,
#'   `thresholds`).
#' @param spec the resolved specification (attributes `cuts_across` honoured).
#' @param controls declared control sample ids; rows are kept and marked.
#' @param min_events fewest cells of P for the density-minimum test; below it
#'   `valley_inside` is NA. Default 200.
#' @return data.frame(sample_id, is_control, population, marker, claimed_by,
#'   n_cells, pct_above_cut, valley_inside, valley_at), or NULL.
#' @keywords internal
population_purity <- function(
    pops,
    spec,
    controls = character(0),
    min_events = 200L
) {
    plan <- purity_markers(spec)
    if (!length(plan)) {
        return(NULL)
    }
    rows <- list()
    for (s in names(pops)) {
        P <- pops[[s]]
        masks <- P$scored$masks
        tm <- P$tmat
        if (is.null(tm) || !length(masks)) {
            next
        }
        for (p in intersect(names(plan), names(masks))) {
            m <- masks[[p]]
            n <- sum(m)
            for (k in names(plan[[p]])) {
                thr <- if (k %in% names(P$thresholds)) {
                    P$thresholds[[k]]
                } else {
                    NA_real_
                }
                if (!k %in% colnames(tm) || !is.finite(thr)) {
                    next
                }
                x <- tm[m, k]
                v <- if (n >= min_events) {
                    suppressWarnings(density_valley(x))
                } else {
                    NA_real_
                }
                rows[[length(rows) + 1L]] <- data.frame(
                    sample_id = s,
                    is_control = s %in% controls,
                    population = p,
                    marker = k,
                    claimed_by = paste(plan[[p]][[k]], collapse = "; "),
                    n_cells = n,
                    pct_above_cut = if (n) {
                        round(100 * mean(x > thr), 3)
                    } else {
                        NA_real_
                    },
                    valley_inside = if (n >= min_events) is.finite(v) else NA,
                    valley_at = if (n >= min_events && is.finite(v)) {
                        round(v, 4)
                    } else {
                        NA_real_
                    },
                    stringsAsFactors = FALSE
                )
            }
        }
    }
    if (!length(rows)) {
        return(NULL)
    }
    do.call(rbind, rows)
}

#' Which lineage markers to read inside which population
#'
#' @param spec the resolved specification.
#' @return named list: population -> named list marker -> the competing
#'   definitions that require that marker `above`.
#' @keywords internal
purity_markers <- function(spec) {
    conds <- lapply(spec, definition_conditions)
    subset_of <- function(a, b) all(conds[[a]] %in% conds[[b]])
    across <- attr(spec, "cuts_across") %||% list()
    related <- function(a, b) {
        if (subset_of(a, b) || subset_of(b, a)) {
            return(TRUE)
        }
        if (b %in% across[[a]] || a %in% across[[b]]) {
            return(TRUE)
        }
        for (c in setdiff(names(spec), c(a, b))) {
            if (length(conds[[c]]) && subset_of(c, a) && subset_of(c, b)) {
                return(TRUE)
            }
        }
        FALSE
    }
    above_of <- function(d) {
        dd <- d[setdiff(names(d), "any_of")]
        a <- names(dd)[vapply(
            dd,
            function(v) identical(v, "above"),
            logical(1)
        )]
        an <- d[["any_of"]]
        if (!is.null(an)) {
            for (nm in names(an)) {
                v <- an[[nm]]
                a <- c(
                    a,
                    if (is.list(v)) {
                        names(v)[vapply(v, identical, logical(1), "above")]
                    } else if (identical(v, "above")) {
                        nm
                    }
                )
            }
        }
        a <- unique(a)
        a[!is_derived_key(a)] # a projection is not a stain
    }
    own_of <- function(d) {
        expand_pair_markers(
            unique(c(
                setdiff(names(d), "any_of"),
                any_of_markers(d[["any_of"]])
            )),
            spec
        )
    }
    # one requires a marker above where the other requires it below: no cell can
    # match both, so the other cannot claim P's cells
    contradicts <- function(a, b) {
        da <- spec[[a]][setdiff(names(spec[[a]]), "any_of")]
        db <- spec[[b]][setdiff(names(spec[[b]]), "any_of")]
        for (k in intersect(names(da), names(db))) {
            x <- as.character(da[[k]])
            y <- as.character(db[[k]])
            if (
                (x == "below" && y != "below") || (y == "below" && x != "below")
            ) {
                return(TRUE)
            }
        }
        FALSE
    }
    scatter <- c("FSC-A", "FSC-H", "SSC-A", "SSC-H")
    out <- list()
    for (p in names(spec)) {
        own <- own_of(spec[[p]])
        # markers P's own subsets constrain: their split of P is expected
        kids <- names(spec)[vapply(
            names(spec),
            function(q) q != p && subset_of(p, q),
            logical(1)
        )]
        kid_mk <- unique(unlist(lapply(spec[kids], own_of)))
        got <- list()
        for (q in setdiff(names(spec), p)) {
            if (related(p, q) || contradicts(p, q)) {
                next
            }
            for (k in setdiff(above_of(spec[[q]]), c(own, kid_mk, scatter))) {
                got[[k]] <- c(got[[k]], q)
            }
        }
        if (length(got)) out[[p]] <- got[order(names(got))]
    }
    out
}
