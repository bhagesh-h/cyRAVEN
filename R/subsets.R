# Immune subsets below the lineages
#
# A specification with T cells, B cells, NK cells and monocytes describes
# lineages. Many clinical questions concern subsets, such as activated or
# exhausted T cells or monocytes with low HLA-DR. This file defines such
# subsets, to name clusters more precisely.
#
# Only the subsets that the markers of the panel can resolve are proposed. If a
# marker is missing, the definition is left out.
#
# Limits of common panels:
# * Naive, central memory, effector memory and TEMRA cells need CD45RA together
#   with CCR7 (or CD62L).
# * Classical, intermediate and non-classical monocytes need CD14 and CD16.
# * Senescence is usually CD28- CD57+. With CD57 alone the label is "CD57+".
#
# Sources: monocyte HLA-DR as a measure of immunoparalysis (Front Immunol
# 2023;14:1130214); CD38+HLA-DR+ T cells as activated and exhausted cells
# (PMC12074963); CD38-high monocytes in early acute infection (PMC12199442).
# CD56 bright and dim are the two usual NK compartments. The other subsets are
# named for their marker: PD-1, TIM-3, LAG-3 and CTLA-4 (exhaustion), CD69
# (early activation), CXCR3, CCR5 and CCR9 (homing).

#' Immune subset definitions resolvable from a given marker panel
#'
#' Proposes the subsets the supplied markers can actually define, in the same
#' format as [default_population_spec()]: a named list of populations, each a
#' list of marker -> direction requirements.
#'
#' @param markers Character vector of marker names present in the panel.
#' @param parent Marker gating the parent population, added to every definition
#'   so subsets sit inside the same parent as the lineages. `NULL` to omit.
#' @return Named list of population definitions; empty when the panel resolves
#'   none.
#' @examples
#' immune_subset_spec(c("CD3", "CD4", "CD8", "CD38", "HLA-DR"))
#' @export
immune_subset_spec <- function(markers, parent = "CD45") {
    markers <- as.character(markers)
    has <- function(...) all(c(...) %in% markers)
    out <- list()
    add <- function(name, def) {
        # Every requirement must be satisfiable by the panel, or the subset is
        # not proposed at all. Silently dropping one requirement would leave a
        # broader population wearing the narrower one's name.
        if (!all(names(def) %in% markers)) {
            return(invisible(NULL))
        }
        if (!is.null(parent) && parent %in% markers) {
            def <- c(stats::setNames(list("above"), parent), def)
        }
        out[[name]] <<- def
        invisible(NULL)
    }

    # The base lineages
    #
    # The lineages are candidates too, so that a cluster of CD4 T cells without
    # a further positive marker gets a name. The most specific definition wins,
    # so a lineage never ranks above a subset that also matches. A cluster that
    # matches neither gets NA.
    if (has("CD3", "CD4", "CD8")) {
        add("CD4 T cells", list(CD3 = "above", CD4 = "above", CD8 = "below"))
        add("CD8 T cells", list(CD3 = "above", CD8 = "above", CD4 = "below"))
    }
    if (has("CD3")) {
        add("T cells", list(CD3 = "above"))
    }
    if (has("CD3", "CD19")) {
        add("B cells", list(CD3 = "below", CD19 = "above"))
    }
    if (has("CD3", "CD56")) {
        add("NK cells", list(CD3 = "below", CD56 = "above"))
    }
    # CD3+ CD56+ is called NKT-like: most such cells in blood are conventional T
    # cells with CD56 and not invariant NKT cells (Peralbo et al. 2007).
    if (has("CD3", "CD56")) {
        add("NKT-like cells", list(CD3 = "above", CD56 = "above"))
    }
    if (has("CD3", "CD14")) {
        add("Monocytes", list(CD3 = "below", CD14 = "above"))
    }
    if (has("CD3", "CD4", "CD25", "CD127")) {
        add(
            "Regulatory T cells",
            list(CD3 = "above", CD4 = "above", CD25 = "above", CD127 = "below")
        )
    }
    for (.vv in c("TCR-Vd1", "TCR-Vd2")) {
        if (has("CD3", .vv)) {
            add(
                paste0(sub("^TCR-", "", .vv), " T cells"),
                c(list(CD3 = "above"), stats::setNames(list("above"), .vv))
            )
        }
    }

    # ---- CD4 T cell subsets --------------------------------------------------
    if (has("CD3", "CD4", "CD8")) {
        base4 <- list(CD3 = "above", CD4 = "above", CD8 = "below")
        add(
            "CD4 T cells CD38+ HLA-DR+ (activated)",
            c(base4, list(CD38 = "above", `HLA-DR` = "above"))
        )
        add(
            "CD4 T cells CD69+ (early activated)",
            c(base4, list(CD69 = "above"))
        )
        add("CD4 T cells PD-1+", c(base4, list(`PD-1` = "above")))
        add("CD4 T cells TIM-3+", c(base4, list(`TIM-3` = "above")))
        add("CD4 T cells LAG-3+", c(base4, list(`LAG-3` = "above")))
        add("CD4 T cells CTLA-4+", c(base4, list(`CTLA-4` = "above")))
        add("CD4 T cells CXCR3+ (Th1-like)", c(base4, list(CXCR3 = "above")))
        add("CD4 T cells CCR5+", c(base4, list(CCR5 = "above")))
        add("CD4 T cells CCR9+ (gut-homing)", c(base4, list(CCR9 = "above")))
        add("CD4 T cells CD57+", c(base4, list(CD57 = "above")))
    }

    # ---- CD8 T cell subsets --------------------------------------------------
    if (has("CD3", "CD8", "CD4")) {
        base8 <- list(CD3 = "above", CD8 = "above", CD4 = "below")
        add(
            "CD8 T cells CD38+ HLA-DR+ (activated)",
            c(base8, list(CD38 = "above", `HLA-DR` = "above"))
        )
        add(
            "CD8 T cells CD69+ (early activated)",
            c(base8, list(CD69 = "above"))
        )
        add("CD8 T cells PD-1+", c(base8, list(`PD-1` = "above")))
        add("CD8 T cells TIM-3+", c(base8, list(`TIM-3` = "above")))
        add("CD8 T cells LAG-3+", c(base8, list(`LAG-3` = "above")))
        # CD57 without CD28 is named for the marker and not "senescent".
        add(
            "CD8 T cells CD57+ (late-differentiated)",
            c(base8, list(CD57 = "above"))
        )
        add("CD8 T cells CXCR3+", c(base8, list(CXCR3 = "above")))
        add("CD8 T cells CCR5+", c(base8, list(CCR5 = "above")))
        add("CD8 T cells CCR9+ (gut-homing)", c(base8, list(CCR9 = "above")))
    }

    # ---- regulatory T cell subsets -------------------------------------------
    if (has("CD3", "CD4", "CD25", "CD127")) {
        treg <- list(
            CD3 = "above",
            CD4 = "above",
            CD25 = "above",
            CD127 = "below"
        )
        add(
            "Regulatory T cells HLA-DR+ (activated)",
            c(treg, list(`HLA-DR` = "above"))
        )
        add("Regulatory T cells CTLA-4+", c(treg, list(`CTLA-4` = "above")))
    }

    # ---- gamma-delta subsets -------------------------------------------------
    for (.v in c("TCR-Vd1", "TCR-Vd2")) {
        if (!has("CD3", .v)) {
            next
        }
        nm <- sub("^TCR-", "", .v)
        g <- c(list(CD3 = "above"), stats::setNames(list("above"), .v))
        add(
            paste0(nm, " T cells CD69+ (activated)"),
            c(g, list(CD69 = "above"))
        )
        add(paste0(nm, " T cells PD-1+"), c(g, list(`PD-1` = "above")))
        add(paste0(nm, " T cells CD57+"), c(g, list(CD57 = "above")))
        add(paste0(nm, " T cells NKG2D+"), c(g, list(NKG2D = "above")))
    }

    # ---- NK subsets ----------------------------------------------------------
    if (has("CD3", "CD56")) {
        nk <- list(CD3 = "below", CD56 = "above")
        # Bright and dim. The dim subset is the band between the positivity
        # threshold and the valley between the two modes, the bright subset lies
        # above that valley. Both are unavailable when there is no second
        # valley; see derive_intermediate_bounds(). "above" would select every
        # CD56-positive cell, with the dim ones.
        add("NK cells CD56 bright", list(CD3 = "below", CD56 = "bright"))
        add("NK cells CD56 dim", list(CD3 = "below", CD56 = "intermediate"))
        add("NK cells CD57+ (mature)", c(nk, list(CD57 = "above")))
        add("NK cells NKG2D+", c(nk, list(NKG2D = "above")))
        add("NK cells HLA-DR+ (activated)", c(nk, list(`HLA-DR` = "above")))
    }

    # ---- B cell subsets ------------------------------------------------------
    if (has("CD3", "CD19")) {
        b <- list(CD3 = "below", CD19 = "above")
        # CD38+ without CD27 is plasmablast-LIKE, not plasmablast. Named for
        # what was measured.
        add("B cells CD38+", c(b, list(CD38 = "above")))
        add("B cells CD25+", c(b, list(CD25 = "above")))
        add("B cells HLA-DR+", c(b, list(`HLA-DR` = "above")))
    }

    # ---- monocyte subsets ----------------------------------------------------
    if (has("CD3", "CD14")) {
        m <- list(CD3 = "below", CD14 = "above")
        # The immunoparalysis readout. Already in most hand-written specs;
        # included here so a panel that has the markers gets it without being
        # told.
        add(
            "Monocytes HLA-DR low (immunoparalysis)",
            c(m, list(`HLA-DR` = "below"))
        )
        add("Monocytes CD38+", c(m, list(CD38 = "above")))
        add("Monocytes CD69+", c(m, list(CD69 = "above")))
        add("Monocytes BTN3A1/2/3+", c(m, list(`BTN3A1/2/3` = "above")))
        add("Monocytes BTN2A2+", c(m, list(BTN2A2 = "above")))
        # The canonical three monocyte subsets, available only with CD16.
        if (has("CD16")) {
            add(
                "Classical monocytes (CD14++ CD16-)",
                list(CD3 = "below", CD14 = "above", CD16 = "below")
            )
            # Consensus nomenclature (Ziegler-Heitbrock et al. 2010): classical
            # CD14++ CD16-, intermediate CD14++ CD16+, non-classical CD14+(dim)
            # CD16++. Intermediate monocytes keep the classical CD14 level, so
            # CD14 is `above` here; the `intermediate` direction (the dim band)
            # is the non-classical level, not this one.
            add(
                "Intermediate monocytes (CD14++ CD16+)",
                c(
                    list(CD3 = "below", CD14 = "above", CD16 = "above"),
                    if (has("HLA-DR")) list(`HLA-DR` = "above")
                )
            )
            # CD3- CD14low CD16+ is also every CD16+ NK cell and, in whole
            # blood, every neutrophil; as the most specific match it outranked
            # "NK cells" and named NK and neutrophil clusters non-classical
            # monocytes. Monocytes are HLA-DR+ and those are not, so the subset
            # is defined only with HLA-DR, and CD56- where CD56 is in the panel.
            if (has("HLA-DR")) {
                # CD14 `below` the CD45+ cut is the operational form of
                # CD14-dim: the dim band lies under the valley that separates
                # the bright classical monocytes from CD14-negative cells.
                add(
                    "Non-classical monocytes (CD14dim CD16++)",
                    c(
                        list(
                            CD3 = "below",
                            CD14 = "below",
                            CD16 = "above",
                            `HLA-DR` = "above"
                        ),
                        if (has("CD56")) list(CD56 = "below")
                    )
                )
            }
        }
    }

    out
}

#' Report which canonical subsets the panel cannot reach, and why
#'
#' Written to the log so a reader knows the absence of a subset is a property of
#' the panel rather than of the cohort. A missing label that is never mentioned
#' reads as a population that was looked for and not found.
#'
#' @param markers Character vector of marker names present in the panel.
#' @return Character vector of one sentence per unreachable group.
#' @keywords internal
unreachable_subsets <- function(markers) {
    markers <- as.character(markers)
    msg <- character(0)
    need <- function(what, req) {
        miss <- setdiff(req, markers)
        if (length(miss)) {
            msg <<- c(
                msg,
                sprintf(
                    "%s: needs %s, missing %s",
                    what,
                    paste(req, collapse = " + "),
                    paste(miss, collapse = ", ")
                )
            )
        }
    }
    need(
        "naive / central memory / effector memory / TEMRA T cells",
        c("CD45RA", "CCR7")
    )
    need("classical / intermediate monocytes", c("CD14", "CD16"))
    need(
        "non-classical monocytes (without HLA-DR, CD14low CD16+ is also NK cells and neutrophils)",
        c("CD14", "CD16", "HLA-DR")
    )
    need("senescent T cells (CD28- CD57+)", c("CD28", "CD57"))
    need("plasmablasts (CD19+ CD27++ CD38++)", c("CD19", "CD27", "CD38"))
    need("memory / naive B cells", c("CD19", "CD27", "IgD"))
    msg
}

# Naming explore clusters with subsets
#
# The profile of a cluster is used, the share of its cells positive for each
# marker (explore_cluster_profile.csv). The subsets are not added to the
# declared specification, because that would change every frequency. CyCadas
# (Bioinformatics 2024;40:btae595) assigns cell types to clusters in the same
# way, and in cyCONDOR metaclustering() does it by hand.
#
# A definition matches when all its requirements hold, and the definition with
# the most requirements wins, as in score_populations(). The margin is reported
# as well: a cluster with 51% CD69-positive cells meets "CD69 above" as one with
# 99% does.

#' Annotate clusters with the immune subset their marker profile matches
#'
#' @param prof Cluster profile: one row per cluster, with a `cluster` column and
#'   one `frac_pos.<marker>` column per marker, as written to
#'   explore_cluster_profile.csv.
#' @param subsets Named list of subset definitions; defaults to the ones the
#'   profile's own markers can resolve.
#' @param pos_cut Fraction of a cluster's cells that must be positive for a
#'   marker before the cluster counts as positive for it.
#' @return data.frame with one row per cluster: `cluster`, `subset_label`,
#'   `subset_markers` (the requirements that were checked), `n_requirements`,
#'   `margin` (the smallest distance from `pos_cut` across those requirements)
#'   and `subset_alternatives`.
#' @keywords internal
annotate_clusters_with_subsets <- function(
    prof,
    subsets = NULL,
    pos_cut = 0.5
) {
    if (is.null(prof) || !nrow(prof) || !"cluster" %in% names(prof)) {
        return(NULL)
    }
    fp <- grep("^frac_pos[.]", names(prof), value = TRUE)
    if (!length(fp)) {
        return(NULL)
    }
    mk <- sub("^frac_pos[.]", "", fp)
    if (is.null(subsets)) {
        subsets <- immune_subset_spec(mk, parent = NULL)
    }
    # An "intermediate" or "bright" requirement needs the upper bound derived
    # from the intensity distribution, which a positivity fraction does not
    # carry. Dropped rather than approximated: treating bright as merely
    # positive would label a whole compartment after its upper mode.
    subsets <- Filter(
        function(d) {
            all(vapply(
                d,
                function(x) {
                    x %in% c("above", "below")
                },
                logical(1)
            ))
        },
        subsets
    )
    if (!length(subsets)) {
        return(NULL)
    }

    rows <- lapply(seq_len(nrow(prof)), function(i) {
        v <- suppressWarnings(as.numeric(unlist(prof[i, fp])))
        names(v) <- mk
        hit <- character(0)
        nreq <- integer(0)
        marg <- numeric(0)
        for (nm in names(subsets)) {
            d <- subsets[[nm]]
            if (!all(names(d) %in% mk)) {
                next
            }
            val <- v[names(d)]
            if (anyNA(val)) {
                next
            }
            ok <- vapply(
                seq_along(d),
                function(j) {
                    if (identical(d[[j]], "above")) {
                        val[j] >= pos_cut
                    } else {
                        val[j] < pos_cut
                    }
                },
                logical(1)
            )
            if (!all(ok)) {
                next
            }
            hit <- c(hit, nm)
            nreq <- c(nreq, length(d))
            marg <- c(marg, min(abs(val - pos_cut)))
        }
        if (!length(hit)) {
            return(data.frame(
                cluster = prof$cluster[i],
                subset_label = NA_character_,
                subset_markers = NA_character_,
                n_requirements = 0L,
                margin = NA_real_,
                subset_alternatives = NA_character_,
                stringsAsFactors = FALSE
            ))
        }
        # Most specific first, then the best-separated of equals.
        o <- order(-nreq, -marg)
        best <- hit[o[1]]
        data.frame(
            cluster = prof$cluster[i],
            subset_label = best,
            subset_markers = paste(
                sprintf(
                    "%s %s",
                    names(subsets[[best]]),
                    ifelse(unlist(subsets[[best]]) == "above", "+", "-")
                ),
                collapse = " "
            ),
            n_requirements = nreq[o[1]],
            margin = round(marg[o[1]], 3),
            subset_alternatives = if (length(o) > 1L) {
                paste(utils::head(hit[o[-1]], 3), collapse = "; ")
            } else {
                NA_character_
            },
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, rows)
}
