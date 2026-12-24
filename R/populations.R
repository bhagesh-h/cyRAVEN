# Population definitions

#' Default population definitions
#'
#' Each population is a list of (marker, direction) requirements, with the
#' direction "above", "below" or "intermediate", evaluated against the
#' thresholds within the CD45+ parent. Populations are added or changed in the
#' YAML config. A population whose markers are not in the panel is reported as
#' unavailable.
#'
#' The list follows a written gating strategy with 15 populations. Dendritic
#' cells, double-negative T cells and NKT cells are not part of it. `lineage`
#' marks the three monocyte subsets, which have their own functional markers.
#'
#' The CD25 and CD127 cuts of the regulatory T cells are derived within the CD3+
#' CD4+ T cells (`parent:`). A CD25 cut over all leukocytes also includes
#' activated conventional T cells. The consensus gate is CD25+ CD127lo within
#' CD4+ T cells (Santegoets et al. 2015; Liu et al. 2006; Seddiki et al. 2006).
#' @return a named list with one entry per population: the state required of
#'   each marker (`"above"`, `"below"`, `"intermediate"`), with the conditions
#'   of a parent population filled in.
#' @examples
#' names(default_population_spec())
#' default_population_spec()[[1]]
#' @export
default_population_spec <- function() {
    resolve_population_parents(list(
        "CD14 pos" = list(CD14 = "above"),
        "CD16 pos" = list(CD16 = "above"),
        "CD14 int CD16 int" = list(
            CD14 = "intermediate",
            CD16 = "intermediate"
        ),
        "CD3 pos" = list(CD3 = "above"),
        "CD3 pos CD4 pos" = list(CD3 = "above", CD4 = "above"),
        "CD3 pos CD4 pos CD127 lo CD25 hi" = list(
            parent = "CD3 pos CD4 pos",
            CD127 = "below",
            CD25 = "above"
        ),
        "CD3 pos CD4 pos Vd1 pos" = list(
            CD3 = "above",
            CD4 = "above",
            `TCR-Vd1` = "above"
        ),
        "CD3 pos CD4 pos Vd2 pos" = list(
            CD3 = "above",
            CD4 = "above",
            `TCR-Vd2` = "above"
        ),
        "CD3 pos CD8 pos" = list(CD3 = "above", CD8 = "above"),
        "CD3 pos CD8 pos Vd1 pos" = list(
            CD3 = "above",
            CD8 = "above",
            `TCR-Vd1` = "above"
        ),
        "CD3 pos CD8 pos Vd2 pos" = list(
            CD3 = "above",
            CD8 = "above",
            `TCR-Vd2` = "above"
        ),
        "CD3 pos Vd1 pos" = list(CD3 = "above", `TCR-Vd1` = "above"),
        "CD3 pos Vd2 pos" = list(CD3 = "above", `TCR-Vd2` = "above"),
        "CD56 pos NKG2D pos" = list(CD56 = "above", NKG2D = "above"),
        "CD19 pos" = list(CD19 = "above")
    ))
}

#' The three monocyte subsets, named as in the population spec
#'
#' Used by the functional blocks that apply to the monocyte subsets only, or to
#' every other population.
#' @return a character vector of population names.
#' @keywords internal
monocyte_populations <- function() {
    c("CD14 pos", "CD16 pos", "CD14 int CD16 int")
}

#' Derive the upper bound of an "intermediate" gate
#'
#' Among the cells positive for the marker, the valley between the intermediate
#' and the bright mode is the upper bound. "CD14 int CD16 int" needs it. Returns
#' NA when there is no such valley, and the population is then reported as
#' unavailable.
#' @param tmat The tmat.
#' @param thr The thr.
#' @param parent The parent.
#' @param spec Population specification mapping population name to marker
#'   directions. See [default_population_spec()].
#' @return a named list with one upper bound per marker. Markers without a
#'   second valley above their cut are left out.
#' @keywords internal
derive_intermediate_bounds <- function(tmat, thr, parent, spec) {
    want <- unique(unlist(lapply(spec, function(d) {
        names(d)[vapply(
            d,
            function(x) {
                identical(x, "intermediate") || identical(x, "bright")
            },
            logical(1)
        )]
    })))
    want <- intersect(want, colnames(tmat))
    out <- setNames(rep(NA_real_, length(want)), want)
    for (mk in want) {
        lo <- thr[[mk]]
        if (!is.finite(lo)) {
            next
        }
        x <- tmat[parent & tmat[, mk] > lo, mk]
        v <- density_valley(x, bins = 180L, smooth = 4, min_gap_frac = 0.08)
        if (is.finite(v) && v > lo) out[[mk]] <- v
    }
    as.list(out)
}

#' Default functional marker blocks
#'
#' The scope of a block is a rule, so a population added in the config is scored
#' under the right blocks:
#'
#' * `exclude`: populations to leave out;
#' * `require`: only populations whose definition needs this marker "above".
#'
#' The default blocks are:
#'
#' * exhaustion (LAG-3, TIM-3, PD-1, CTLA-4): every population except the three
#'   monocyte subsets;
#' * homing (CCR5, CCR9, CXCR3): CD3+ populations;
#' * activation (CD69, HLA-DR, CD25, CD57, CD38): CD3+ populations;
#' * monocyte (HLA-DR, BTN2A2, BTN3A1/2/3): the three monocyte subsets.
#' @return a named list of blocks. Each is a list with `markers` and the
#'   populations they are read in, given by `require`, `populations` or
#'   `exclude`.
#' @examples
#' str(default_functional_blocks())
#' @export
default_functional_blocks <- function() {
    list(
        exhaustion = list(
            markers = c("LAG-3", "TIM-3", "PD-1", "CTLA-4"),
            exclude = monocyte_populations()
        ),
        homing = list(markers = c("CCR5", "CCR9", "CXCR3"), require = "CD3"),
        activation = list(
            markers = c("CD69", "HLA-DR", "CD25", "CD57", "CD38"),
            require = "CD3"
        ),
        monocyte = list(
            markers = c("HLA-DR", "BTN2A2", "BTN3A1/2/3"),
            populations = monocyte_populations()
        ),
        # EXTENSION, not from the baseline gating-strategy document:
        # intracellular cytokine / degranulation markers, present in the second
        # panel of the test batch. Scoped to lymphocyte subsets (all
        # non-monocyte populations) because these are effector-function
        # readouts. Markers absent from a panel are skipped, so this block is
        # simply inert on the baseline panel.
        cytokine = list(
            markers = c(
                "IFNg",
                "TNF",
                "IL-17a",
                "Granzyme B",
                "Perforin",
                "CD107a"
            ),
            exclude = monocyte_populations()
        )
    )
}

#' Resolve a functional block's scope to concrete population names
#' Precedence: explicit `populations`, else `require`, else all minus `exclude`.
#' @param block The block.
#' @param spec Population specification mapping population name to marker
#'   directions. See [default_population_spec()].
#' @param available The available.
#' @return a character vector of population names.
#' @keywords internal
resolve_block_populations <- function(block, spec, available) {
    if (!is.null(block$populations)) {
        return(intersect(block$populations, available))
    }
    if (!is.null(block$require)) {
        hit <- names(spec)[vapply(
            spec,
            function(d) {
                isTRUE(d[[block$require]] == "above")
            },
            logical(1)
        )]
        return(intersect(hit, available))
    }
    setdiff(available, block$exclude %||% character(0))
}

#' The markers an `any_of` group reads
#'
#' A member of the group is either one condition (`CD56: above`) or a named set
#' of conditions that must all hold (`CD16, not HLA-DR: {CD16: above, HLA-DR:
#' below}`), so "CD56+, or CD16+ and HLA-DR-" can be written as one population.
#' @param a an `any_of` list, or NULL.
#' @return character vector of marker names.
#' @keywords internal
any_of_markers <- function(a) {
    if (is.null(a) || !length(a)) {
        return(character(0))
    }
    unique(unlist(
        lapply(names(a), function(k) if (is.list(a[[k]])) names(a[[k]]) else k),
        use.names = FALSE
    ))
}

#' Find the cells of each defined population in one file
#'
#' @param tmat matrix of transformed marker values (cells x markers, named cols)
#' @param thr named numeric vector of thresholds
#' @param parent logical mask (the CD45+ parent)
#' @param spec Population specification mapping population name to marker
#'   directions. See [default_population_spec()]. Default
#'   `default_population_spec()`.
#' @param hi_thr named numeric: upper bound for "intermediate" requirements,
#'   from derive_intermediate_bounds(). A population that needs a marker
#'   "intermediate" is unavailable when that marker has no upper bound.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' p <- x$pops$S01
#' s <- score_populations(
#'     p$tmat,
#'     p$thresholds,
#'     x$gates$S01$masks$cd45_pos,
#'     x$spec
#' )
#' vapply(s$masks, sum, integer(1))
#' table(s$labels)
#' @export
#' @param scoped Cuts derived within parent populations, from
#'   [derive_scoped_cuts()], or NULL. Used for every marker the specification's
#'   `cut_scope` attribute (see [resolve_population_parents()]) places within a
#'   parent; without it those markers fall back to the CD45+ cut.
#' @param quiet Suppress the per-population NOTEs about `any_of` groups losing a
#'   member. The gate-uncertainty bootstrap re-scores every population once per
#'   replicate, and the note is a property of the SPECIFICATION against the
#'   panel, identical on every replicate, because neither changes. Emitted
#'   from there it produced 2,120 of 2,399 log lines on a 20-sample run, 88% of
#'   the log saying one of two things, which buries the NOTEs that do differ
#'   between samples. Callers that score once leave it FALSE and see it once per
#'   sample; callers that score in a loop pass TRUE.
#' @param ambiguous Give every cell that matches two definitions, neither nested
#'   in the other, the label "Several definitions", cross-cutting subsets
#'   included. Default `getOption("cyraven.ambiguous_label", FALSE)`, which
#'   `--ambiguous-label` sets.
#' @param overlap_rule How cells claimed by competing definitions are labelled:
#'   `"ambiguous"` or `"conditions"`; see [assign_single_labels()].
#'   Default `getOption("cyraven.overlap_label")`, which `--overlap-label` sets,
#'   else [default_overlap_rule()].
#' @param labels Compute the single label per cell. Callers that need only the
#'   masks (the uncertainty bootstrap, scoped cuts) pass `FALSE`.
#' @return list(masks, labels, unavailable, overlaps, overlap_resolution).
score_populations <- function(
    tmat,
    thr,
    parent,
    spec = default_population_spec(),
    hi_thr = NULL,
    quiet = FALSE,
    scoped = NULL,
    ambiguous = getOption("cyraven.ambiguous_label", FALSE),
    overlap_rule = getOption("cyraven.overlap_label", default_overlap_rule()),
    labels = TRUE
) {
    avail <- colnames(tmat)
    masks <- list()
    unavailable <- list()
    cut_scope <- attr(spec, "cut_scope")
    for (nm in names(spec)) {
        req <- spec[[nm]]
        sc <- cut_scope[[nm]]
        pc <- population_cuts(nm, spec, thr, hi_thr, scoped)
        thr_pop <- pc$thr
        hi_pop <- pc$hi
        # Check only the DIRECT marker requirements here. "any_of" is a reserved
        # key holding a nested disjunction, not a marker name, and its members
        # are checked separately below with different semantics: a direct
        # requirement that is missing makes the population unavailable, whereas
        # a disjunction survives as long as one member remains. Including the
        # literal key here marks every population carrying a disjunction as
        # "marker not in panel".
        direct <- setdiff(names(req), "any_of")
        miss <- setdiff(direct, avail)
        miss <- c(
            miss,
            direct[!is.na(match(direct, avail)) & !is.finite(thr_pop[direct])]
        )
        miss <- unique(miss[!is.na(miss)])
        if (length(miss)) {
            within <- miss[miss %in% names(sc)[!is.na(sc)] & miss %in% avail]
            unavailable[[nm]] <- if (length(within) && !is.null(scoped)) {
                paste0(
                    "no cut derivable within ",
                    sc[[within[1]]],
                    " for: ",
                    paste(within, collapse = ", ")
                )
            } else {
                paste("marker(s) not in panel:", paste(miss, collapse = ", "))
            }
            next
        }
        # "any_of" requirements: a (marker -> direction) map under the reserved
        # key any_of, satisfied when any of its members is. NK cells, for
        # example, are CD3- CD19- and (CD16+ or CD56+). Two separate populations
        # would count the CD16+CD56+ cells twice and give one population two
        # entries in the legend.
        any_req <- req[["any_of"]]
        req_simple <- req[setdiff(names(req), "any_of")]
        # An any_of inherited from a parent is evaluated at the parent's cuts.
        any_owner <- attr(spec, "any_of_owner")[[nm]] %||% nm
        thr_any <- if (identical(any_owner, nm)) {
            thr_pop
        } else {
            population_cuts(any_owner, spec, thr, hi_thr, scoped)$thr
        }
        if (!is.null(any_req)) {
            ua <- usable_any_of(any_req, avail, thr_any)
            amiss <- ua$missing
            # A group of alternatives can be used while one of its markers is in
            # the panel; the missing ones are reported. If every member is
            # missing, the population is unavailable.
            any_req <- ua$members
            if (!length(any_req)) {
                unavailable[[nm]] <- paste(
                    "no any_of marker available:",
                    paste(unique(amiss), collapse = ", ")
                )
                next
            }
            if (length(amiss) && !isTRUE(quiet)) {
                log_msg(
                    "  NOTE ",
                    nm,
                    ": any_of reduced to ",
                    paste(names(any_req), collapse = "/"),
                    " (missing ",
                    paste(unique(amiss), collapse = ", "),
                    ")"
                )
            }
        }
        req <- req_simple
        # "bright" needs the same upper bound as "intermediate", it is the band
        # ABOVE it. Both are checked together, or a bright requirement with no
        # derivable bound would fall through and be scored as if it were
        # "above", silently returning the whole positive population under a name
        # that claims only its upper mode.
        int_mk <- names(req)[vapply(
            req,
            function(d) {
                identical(d, "intermediate") || identical(d, "bright")
            },
            logical(1)
        )]
        no_hi <- int_mk[
            !vapply(
                int_mk,
                function(mk) {
                    is.finite(hi_pop[[mk]] %||% NA_real_)
                },
                logical(1)
            )
        ]
        if (length(no_hi)) {
            unavailable[[nm]] <- paste(
                "no upper bound derivable for intermediate marker(s):",
                paste(no_hi, collapse = ", ")
            )
            next
        }
        m <- parent
        for (mk in names(req)) {
            m <- m &
                switch(
                    req[[mk]],
                    above = tmat[, mk] > thr_pop[[mk]],
                    below = tmat[, mk] < thr_pop[[mk]],
                    intermediate = tmat[, mk] > thr_pop[[mk]] &
                        tmat[, mk] < hi_pop[[mk]],
                    # The band above the intermediate one: CD56-bright NK cells
                    # and the like, where the canonical subset is the upper mode
                    # of a bimodal positive population rather than the whole of
                    # it.
                    bright = tmat[, mk] > hi_pop[[mk]],
                    stop(
                        "unknown direction '",
                        req[[mk]],
                        "' for marker ",
                        mk,
                        " (use above/below/intermediate/bright)"
                    )
                )
        }
        if (!is.null(any_req)) {
            cond <- function(mk, dir) {
                switch(
                    dir,
                    above = tmat[, mk] > thr_any[[mk]],
                    below = tmat[, mk] < thr_any[[mk]],
                    stop("any_of supports only above/below (marker ", mk, ")")
                )
            }
            any_m <- rep(FALSE, nrow(tmat))
            for (k in names(any_req)) {
                v <- any_req[[k]]
                any_m <- any_m |
                    if (is.list(v)) {
                        Reduce(
                            `&`,
                            Map(cond, names(v), as.character(unlist(v))),
                            rep(TRUE, nrow(tmat))
                        )
                    } else {
                        cond(k, v)
                    }
            }
            m <- m & any_m
        }
        masks[[nm]] <- m
    }
    if (length(unavailable) && !isTRUE(quiet)) {
        log_msg(
            "  UNAVAILABLE populations: ",
            paste(names(unavailable), collapse = "; ")
        )
    }
    if (!isTRUE(labels)) {
        return(list(
            masks = masks,
            labels = NULL,
            unavailable = unavailable,
            overlaps = NULL,
            overlap_resolution = NULL
        ))
    }
    sl <- assign_single_labels(
        masks,
        spec,
        parent,
        rule = overlap_rule,
        ambiguous_all = ambiguous
    )
    list(
        masks = masks,
        labels = sl$labels,
        unavailable = unavailable,
        overlaps = sl$overlaps,
        overlap_resolution = sl$resolution
    )
}

#' The cuts one population is scored with in one sample
#'
#' The CD45+ cuts, with every marker the population's specification places
#' within a parent replaced by the cut derived on that parent's events (see
#' [resolve_population_parents()] and [derive_scoped_cuts()]). Shared by
#' [score_populations()] and the gate export, so a written gate uses the cut
#' the population was counted with.
#' @param nm population name.
#' @param spec resolved specification, carrying attribute `cut_scope`.
#' @param thr named CD45+ cuts.
#' @param hi_thr named CD45+ upper bounds, or NULL.
#' @param scoped the [derive_scoped_cuts()] result, or NULL.
#' @return list(thr, hi).
#' @keywords internal
population_cuts <- function(nm, spec, thr, hi_thr = NULL, scoped = NULL) {
    sc <- attr(spec, "cut_scope")[[nm]]
    thr_pop <- thr
    hi_pop <- hi_thr %||% list()
    if (length(sc) && !is.null(scoped)) {
        for (mk in names(sc)[!is.na(sc)]) {
            ws <- scoped[[sc[[mk]]]]
            thr_pop[[mk]] <- if (mk %in% names(ws$thr)) {
                ws$thr[[mk]]
            } else {
                NA_real_
            }
            hi_pop[[mk]] <- ws$hi[[mk]] %||% NA_real_
        }
    }
    list(thr = thr_pop, hi = hi_pop)
}

#' The members of an any_of group a sample can score
#'
#' A member is one condition or a named set of conditions; it is usable only
#' if every marker it reads is in the panel with a finite cut.
#' @param any_req the population's `any_of` list.
#' @param avail markers in the panel.
#' @param thr_pop the population's cuts ([population_cuts()]).
#' @return list(members (the usable ones), missing (markers that removed one)).
#' @keywords internal
usable_any_of <- function(any_req, avail, thr_pop) {
    member_mk <- lapply(names(any_req), function(k) {
        if (is.list(any_req[[k]])) names(any_req[[k]]) else k
    })
    lost <- lapply(member_mk, function(mk) {
        mk[
            !mk %in% avail |
                !is.finite(suppressWarnings(as.numeric(thr_pop[mk])))
        ]
    })
    list(members = any_req[lengths(lost) == 0L], missing = unique(unlist(lost)))
}

#' The single label of each cell
#'
#' Every cell inside the parent gets one label: the most specific declared
#' population it matches, or the remainder. Counted per sample, the labels
#' partition the parent, as the compositional tests, the count models and the
#' colours of the embedding need.
#'
#' Nested definitions: the definition with more conditions is the more specific
#' one, so a cell in CD4 T cells and in T cells is labelled CD4 T cells. An
#' `any_of` group counts as one condition, because it restricts a cell less than
#' the same number of conditions that must all hold.
#'
#' Two definitions of which neither contains the other can also match one cell:
#'
#' * `cross_cut`: a third declared definition is contained in both. CD4 T cells
#'   and NKT cells both contain T cells. A cell can belong to both and takes the
#'   label with more conditions. A pair is also a cross-cut when either one
#'   names the other in `cuts_across:`. `label: false` excludes a subset from
#'   the labels.
#' * `competing`: no declared definition is contained in both, for example NK
#'   cells (CD3- CD56+) and non-classical monocytes (CD3- CD14- CD16+). `rule`
#'   decides: `"ambiguous"` (default) gives the label "Several definitions", and
#'   `"conditions"` the label with more conditions.
#'
#' Competing cells are not assigned by their neighbours. In one data set of
#' PBMC that agreed with a corrected set of definitions for 35% of the
#' contested cells, and the rule by number of conditions for 23%. The remedy is
#' to add the missing condition to a definition.
#'
#' If two subsets of one lineage have no declared common ancestor, their overlap
#' is `competing` unless `cuts_across:` is set, and the run gives a warning.
#'
#' @param masks named list of logical masks, one per scored population.
#' @param spec the resolved specification (attribute `no_label` honoured).
#' @param parent the parent mask.
#' @param rule `"ambiguous"` or `"conditions"`; see above.
#' @param ambiguous_all `TRUE` labels every cell matching two definitions that
#'   are not nested "Several definitions", cross-cutting ones included (the
#'   `--ambiguous-label` behaviour).
#' @return list(labels, overlaps, resolution). `overlaps`: one row per pair of
#'   definitions that are not nested and share cells, with `kind` and
#'   `common_ancestor`. `resolution`: per set of competing definitions, how
#'   many cells got which label by which rule.
#' @keywords internal
assign_single_labels <- function(
    masks,
    spec,
    parent,
    rule = c("ambiguous", "conditions"),
    ambiguous_all = FALSE
) {
    rule <- match.arg(rule)
    n <- length(parent)
    labels <- rep(NA_character_, n)
    nms <- names(masks)
    conds <- lapply(spec, definition_conditions)
    subset_of <- function(a, b) all(conds[[a]] %in% conds[[b]])
    nested <- function(a, b) subset_of(a, b) || subset_of(b, a)
    across <- attr(spec, "cuts_across") %||% list()
    ancestor <- function(a, b) {
        if (b %in% across[[a]] || a %in% across[[b]]) {
            return("(declared: cuts_across)")
        }
        for (c in setdiff(names(spec), c(a, b))) {
            if (length(conds[[c]]) && subset_of(c, a) && subset_of(c, b)) {
                return(c)
            }
        }
        NA_character_
    }
    no_label <- intersect(attr(spec, "no_label") %||% character(0), nms)
    lab_nms <- setdiff(nms, no_label)
    depth <- vapply(
        spec[lab_nms],
        function(d) {
            length(setdiff(names(d), "any_of")) + (!is.null(d[["any_of"]]))
        },
        integer(1)
    )
    ord <- lab_nms[order(depth, decreasing = TRUE)]
    resolution <- NULL

    if (length(ord)) {
        # Cells are grouped by the set of definitions they match: every cell
        # with the same set gets the same treatment, so the rules run per set,
        # not per cell. The key is exact for up to 52 definitions (powers of two
        # in a double).
        M <- vapply(ord, function(nm) masks[[nm]] & parent, logical(n))
        if (n == 1L) {
            M <- matrix(M, nrow = 1L)
        }
        any_m <- rowSums(M) > 0
        key <- if (length(ord) <= 52L) {
            as.vector(M %*% 2^(seq_along(ord) - 1))
        } else {
            apply(M, 1, function(r) paste(as.integer(r), collapse = ""))
        }
        keys <- unique(key[any_m])
        first <- match(keys, key)
        plan <- lapply(seq_along(keys), function(i) {
            matched <- ord[M[first[i], ]]
            default <- matched[1]
            leaves <- matched[
                !vapply(
                    matched,
                    function(a) {
                        any(vapply(
                            setdiff(matched, a),
                            function(b) {
                                subset_of(a, b) && !subset_of(b, a)
                            },
                            logical(1)
                        ))
                    },
                    logical(1)
                )
            ]
            # lineages among the leaves: joined when nested or cross-cutting
            grp <- seq_along(leaves)
            if (length(leaves) > 1L) {
                for (x in seq_along(leaves)) {
                    for (y in seq_along(leaves)) {
                        if (
                            x < y &&
                                grp[x] != grp[y] &&
                                (nested(leaves[x], leaves[y]) ||
                                    !is.na(ancestor(leaves[x], leaves[y])))
                        ) {
                            grp[grp == grp[y]] <- grp[x]
                        }
                    }
                }
            }
            competing <- length(unique(grp)) > 1L
            non_nested <- length(leaves) > 1L &&
                any(utils::combn(leaves, 2, function(p) !nested(p[1], p[2])))
            cand <- vapply(
                unique(grp),
                function(g) ord[ord %in% leaves[grp == g]][1],
                ""
            )
            how <- if (isTRUE(ambiguous_all) && non_nested) {
                "ambiguous"
            } else if (competing) {
                rule
            } else {
                "conditions"
            }
            list(
                default = default,
                cand = cand,
                how = how,
                competing = competing
            )
        })
        how <- vapply(plan, `[[`, "", "how")
        for (i in seq_along(keys)) {
            cells <- which(key == keys[i] & any_m)
            labels[cells] <- if (how[i] == "ambiguous") {
                ambiguous_label()
            } else {
                plan[[i]]$default
            }
        }

        comp <- which(vapply(plan, `[[`, TRUE, "competing"))
        if (length(comp)) {
            res_rows <- list()
            cand_of <- vapply(
                plan[comp],
                function(p) paste(sort(p$cand), collapse = " | "),
                ""
            )
            for (cs in unique(cand_of)) {
                ii <- comp[cand_of == cs]
                cells <- which(key %in% keys[ii] & any_m)
                h <- how[ii[1]]
                tb <- table(labels[cells])
                res_rows[[length(res_rows) + 1L]] <- data.frame(
                    competing_definitions = cs,
                    rule = h,
                    label = names(tb),
                    cells = as.integer(tb),
                    pct_of_parent = 100 * as.integer(tb) / max(1L, sum(parent)),
                    stringsAsFactors = FALSE
                )
            }
            resolution <- do.call(rbind, res_rows)
        }
    }

    # Every pair that is not nested and shares cells, whatever the label rule.
    ov <- list()
    if (length(nms) > 1L) {
        for (i in seq_len(length(nms) - 1L)) {
            for (j in (i + 1L):length(nms)) {
                a <- nms[i]
                b <- nms[j]
                if (nested(a, b)) {
                    next
                }
                both <- masks[[a]] & masks[[b]] & parent
                n_ab <- sum(both)
                if (!n_ab) {
                    next
                }
                anc <- ancestor(a, b)
                ov[[length(ov) + 1L]] <- data.frame(
                    definition_a = a,
                    definition_b = b,
                    kind = if (a %in% no_label || b %in% no_label) {
                        "outside_label"
                    } else if (is.na(anc)) {
                        "competing"
                    } else {
                        "cross_cut"
                    },
                    common_ancestor = anc,
                    cells_matching_both = n_ab,
                    pct_of_parent = 100 * n_ab / max(1L, sum(parent)),
                    label_given = labels[which(both)[1]],
                    stringsAsFactors = FALSE
                )
            }
        }
    }
    labels[is.na(labels) & parent] <- catch_all_label()
    list(
        labels = labels,
        overlaps = if (length(ov)) do.call(rbind, ov) else NULL,
        resolution = resolution
    )
}

#' The conditions of one definition, as strings
#'
#' `marker=direction` for each direct requirement, and one string for an
#' `any_of` group (it counts as one condition, as in the label depth). Used to
#' decide whether one definition is nested in another.
#' @param d one resolved definition.
#' @return character vector.
#' @keywords internal
definition_conditions <- function(d) {
    direct <- d[setdiff(names(d), c("any_of", "parent"))]
    out <- paste0(
        names(direct),
        "=",
        vapply(direct, function(v) paste(v, collapse = ","), "")
    )
    if (!is.null(d[["any_of"]])) {
        out <- c(
            out,
            paste0(
                "any_of(",
                paste(sort(names(d[["any_of"]])), collapse = "|"),
                ")"
            )
        )
    }
    out
}

#' How cells claimed by competing definitions are labelled by default
#'
#' See [assign_single_labels()].
#' @return A single string.
#' @keywords internal
default_overlap_rule <- function() "ambiguous"

#' The label for cells matching two definitions neither of which contains the
#' other
#' @return A single string.
#' @keywords internal
ambiguous_label <- function() "Several definitions"

# =============================================================================

#' Resolve `parent:` declarations in a population specification
#'
#' A cut on the whole CD45+ parent sits wherever the lineages that
#' dominate that mixture put a valley, which is not where a subset is defined.
#' Regulatory T cells are CD25+ CD127lo within CD4+ T cells (Santegoets et al.
#' 2015), and the CD25 valley across all leukocytes is not the one that
#' separates them from activated conventional CD4 T cells (Seddiki et al.
#' 2006); monocyte subsets are split by CD14 and CD16 within monocytes (Abeles
#' et al. 2012). Gating templates express this as a hierarchy, each gate
#' derived on its parent's events (openCyto; Finak et al. 2014).
#'
#' A population may name another in its `parent:` key:
#'
#' ```yaml
#' Tregs:
#'   parent: CD4 T cells
#'   CD25: above
#'   CD127: below
#' ```
#'
#' Its own markers' cuts are then derived on the parent's events (see
#' [derive_scoped_cuts()]), and it is scored within the parent. The parent's
#' conditions are merged into the child here, so the definition every other
#' part of the package reads is the complete one; attribute `cut_scope` records,
#' per population and marker, which parent's events that marker's cut comes
#' from (NA for the CD45+ cut), and `parents` the declared parent of each
#' population.
#'
#' A child may not re-declare a marker its parent requires in a different
#' direction, and parent and child cannot both carry an `any_of` group: both
#' would leave the child's relation to its parent undefined.
#'
#' A population may also carry `label: false`. It is still scored and reported
#' in every frequency table, but takes no part in the single label per cell
#' ([assign_single_labels()]). And it may carry `cuts_across: [A, B]`, which
#' declares that it shares cells with A and B legitimately (NKT-like cells
#' across CD4 and CD8 T cells, where no T-cell population is declared to be
#' their common ancestor): their shared cells take the label with more
#' conditions. Both keys are removed here; the names are kept in attributes
#' `no_label` and `cuts_across`. A `pair:` condition (two markers and the side
#' of a diagonal line, see [pair_projection()]) is turned into a condition on a
#' derived channel; its markers are kept in attribute `pairs`. A `contour:`
#' condition (two markers and the side of the mixture cluster wanted, see
#' [contour_fit()]) likewise; its settings are kept in attribute `contours`.
#'
#' @param spec population specification as read from YAML.
#' @return the specification with every `parent:` resolved, carrying
#'   attributes `cut_scope` and `parents` (absent when no population names a
#'   parent) and `no_label`.
#' @examples
#' spec <- list(
#'     "T cells" = list(CD3 = "above"),
#'     "CD4 T cells" = list(parent = "T cells", CD4 = "above")
#' )
#' resolved <- resolve_population_parents(spec)
#' resolved[["CD4 T cells"]]
#' attr(resolved, "parents")
#' @export
resolve_population_parents <- function(spec) {
    if (!length(spec)) {
        return(spec)
    }
    # `label: false` and `cuts_across:` steer the single label per cell (see
    # [assign_single_labels()]). Neither is a marker, so both are removed here,
    # before anything reads the definition's names as markers, and kept as
    # attributes.
    no_label <- character(0)
    across <- list()
    for (nm in names(spec)) {
        d <- spec[[nm]]
        if (!is.list(d)) {
            next
        }
        v <- d[["label"]]
        if (!is.null(v)) {
            if (!is.logical(v) || length(v) != 1L || is.na(v)) {
                stop(
                    "population '",
                    nm,
                    "': label must be true or false, got '",
                    paste(v, collapse = " "),
                    "'",
                    call. = FALSE
                )
            }
            if (!v) {
                no_label <- c(no_label, nm)
            }
            d[["label"]] <- NULL
        }
        ca <- d[["cuts_across"]]
        if (!is.null(ca)) {
            ca <- as.character(unlist(ca))
            bad <- setdiff(ca, names(spec))
            if (length(bad)) {
                stop(
                    "population '",
                    nm,
                    "': cuts_across names ",
                    paste(bad, collapse = ", "),
                    ", which the specification does not declare",
                    call. = FALSE
                )
            }
            across[[nm]] <- setdiff(ca, nm)
            d[["cuts_across"]] <- NULL
        }
        spec[[nm]] <- d
    }
    # `pair:` becomes a condition on a derived channel (see R/pair-gates.R), so
    # from here on it is cut, scoped and scored like a marker.
    spec <- translate_pair_conditions(spec)
    pairs <- attr(spec, "pairs")
    # `contour:` likewise (see R/contour-gates.R): a channel holding each cell's
    # contour level under a fitted mixture cluster.
    spec <- translate_contour_conditions(spec)
    contours <- attr(spec, "contours")
    out <- resolve_parent_chains(spec)
    attr(out, "pairs") <- pairs
    attr(out, "contours") <- contours
    attr(out, "no_label") <- if (length(no_label)) no_label else NULL
    attr(out, "cuts_across") <- if (length(across)) across else NULL
    out
}

#' Merge `parent:` conditions into each child (see
#' [resolve_population_parents()])
#' @param spec population specification without `label:` or `cuts_across:` keys.
#' @return the resolved specification with attributes `cut_scope`, `parents`
#'   and `any_of_owner` (for each population carrying an any_of group, the
#'   population that declared it, whose cuts it is evaluated with).
#' @keywords internal
resolve_parent_chains <- function(spec) {
    has_par <- vapply(
        spec,
        function(d) is.list(d) && !is.null(d[["parent"]]),
        logical(1)
    )
    if (!any(has_par)) {
        return(spec)
    }
    resolved <- list()
    scope <- list()
    owner <- list()
    visiting <- character(0)
    marker_keys <- function(d) {
        unique(c(setdiff(names(d), "any_of"), any_of_markers(d[["any_of"]])))
    }
    res <- function(nm) {
        if (!is.null(resolved[[nm]])) {
            return(resolved[[nm]])
        }
        if (nm %in% visiting) {
            stop(
                "population specification: the parent chain through '",
                nm,
                "' loops back on itself",
                call. = FALSE
            )
        }
        d <- spec[[nm]]
        p <- d[["parent"]]
        d[["parent"]] <- NULL
        own <- marker_keys(d)
        if (is.null(p)) {
            resolved[[nm]] <<- d
            scope[[nm]] <<- stats::setNames(
                rep(NA_character_, length(own)),
                own
            )
            return(d)
        }
        p <- as.character(p)[1]
        if (!p %in% names(spec)) {
            stop(
                "population '",
                nm,
                "' names parent '",
                p,
                "', which the specification does not declare",
                call. = FALSE
            )
        }
        visiting <<- c(visiting, nm)
        pd <- res(p)
        visiting <<- setdiff(visiting, nm)
        merged <- pd[setdiff(names(pd), "any_of")]
        sc <- scope[[p]]
        for (k in setdiff(names(d), "any_of")) {
            if (k %in% names(merged)) {
                if (
                    !identical(as.character(merged[[k]]), as.character(d[[k]]))
                ) {
                    stop(
                        "population '",
                        nm,
                        "' requires ",
                        k,
                        " ",
                        d[[k]],
                        " but its parent '",
                        p,
                        "' requires ",
                        k,
                        " ",
                        merged[[k]],
                        call. = FALSE
                    )
                }
                next # restated: still the parent's condition and cut
            }
            merged[[k]] <- d[[k]]
            sc[[k]] <- p
        }
        if (!is.null(d[["any_of"]]) && !is.null(pd[["any_of"]])) {
            stop(
                "population '",
                nm,
                "' and its parent '",
                p,
                "' both carry an any_of ",
                "group; a population holds one disjunction",
                call. = FALSE
            )
        }
        if (!is.null(d[["any_of"]])) {
            merged[["any_of"]] <- d[["any_of"]]
            for (k in any_of_markers(d[["any_of"]])) {
                sc[[k]] <- p
            }
            owner[[nm]] <<- nm
        } else if (!is.null(pd[["any_of"]])) {
            # The parent's disjunction, which stays the parent's condition at
            # the parent's cuts: evaluated at this population's cuts, a marker
            # it re-cuts within the parent would loosen or tighten the parent's
            # own condition, and the child would no longer lie inside its
            # parent.
            merged[["any_of"]] <- pd[["any_of"]]
            owner[[nm]] <<- owner[[p]] %||% p
        }
        resolved[[nm]] <<- merged
        scope[[nm]] <<- sc
        merged
    }
    for (nm in names(spec)) {
        res(nm)
    }
    out <- resolved[names(spec)]
    attr(out, "cut_scope") <- scope[names(spec)]
    attr(out, "parents") <- vapply(
        spec,
        function(d) {
            as.character(d[["parent"]] %||% NA_character_)[1]
        },
        ""
    )
    attr(out, "any_of_owner") <- if (length(owner)) owner else NULL
    out
}

#' Derive the cuts a specification places within parent populations
#'
#' For each parent named in the specification's `cut_scope` (see
#' [resolve_population_parents()]), the parent is scored in this sample and
#' every marker a child places within it is cut on the parent's events alone,
#' with the same rule the CD45+ cuts use (`resolve`). Bounds for `bright` and
#' `intermediate` requirements are derived within the parent too. Parents are
#' processed outermost first, so a parent that is itself scoped is scored with
#' its own scoped cuts.
#'
#' A parent with fewer than `min_events` events gives no cut: its children are
#' reported unavailable in that sample rather than cut on a handful of cells.
#'
#' @param tmat transformed marker matrix.
#' @param thr named CD45+ cuts.
#' @param parent the CD45+ mask.
#' @param spec resolved specification.
#' @param hi_thr CD45+ upper bounds, from [derive_intermediate_bounds()].
#' @param resolve `function(marker, x)` returning a [resolve_threshold()]
#'   result for values `x`. Default: `resolve_threshold()` with its defaults.
#'   A function of three arguments is passed the parent's name as the third.
#' @param min_events fewest parent events a cut is derived from. Default 200,
#'   the least the tail rule accepts.
#' @param small_parent `function(marker, parent, n)` returning a
#'   [resolve_threshold()]-like result to use where the parent holds fewer
#'   than `min_events` events, or NULL to leave the cut out. Default NULL.
#' @return list keyed by parent population, each `list(thr, hi, details,
#'   n_parent)`, or NULL when the specification scopes nothing. Attribute
#'   `pair_columns`: for each pair channel cut within a parent, its
#'   [pair_projection()] (the projection of every cell in `values`), which the
#'   caller writes into its marker matrix before scoring. Attribute
#'   `contour_columns`: for each contour channel fitted within a parent, its
#'   [contour_fit()] with the contour level of every cell in `values`.
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' # CD38 is cut within the CD8 T cells, not on all CD45+ cells
#' spec <- resolve_population_parents(c(
#'     x$spec,
#'     list(
#'         "CD38+ CD8 T cells" = list(parent = "CD8 T cells", CD38 = "above")
#'     )
#' ))
#' p <- x$pops$S01
#' cuts <- derive_scoped_cuts(
#'     p$tmat,
#'     p$thresholds,
#'     x$gates$S01$masks$cd45_pos,
#'     spec,
#'     min_events = 100
#' )
#' cuts[["CD8 T cells"]]$thr
#' @export
derive_scoped_cuts <- function(
    tmat,
    thr,
    parent,
    spec,
    hi_thr = NULL,
    resolve = NULL,
    min_events = 200L,
    small_parent = NULL
) {
    cs <- attr(spec, "cut_scope")
    scopes <- unique(stats::na.omit(unlist(cs, use.names = FALSE)))
    if (!length(scopes)) {
        return(NULL)
    }
    resolve <- resolve %||% function(m, x) resolve_threshold(m, x)
    pars <- attr(spec, "parents")
    depth <- function(p) {
        d <- 0L
        while (!is.null(p) && p %in% names(pars) && !is.na(pars[[p]])) {
            p <- pars[[p]]
            d <- d + 1L
        }
        d
    }
    scopes <- scopes[order(vapply(scopes, depth, integer(1)))]
    out <- list()
    prs <- attr(spec, "pairs") %||% list()
    pair_cols <- list()
    cts <- attr(spec, "contours") %||% list()
    contour_cols <- list()
    for (P in scopes) {
        sp <- score_populations(
            tmat,
            thr,
            parent,
            spec,
            hi_thr = hi_thr,
            quiet = TRUE,
            scoped = out,
            labels = FALSE
        )
        m <- sp$masks[[P]]
        n <- if (is.null(m)) 0L else sum(m)
        kids <- names(cs)[vapply(cs, function(x) any(x %in% P), logical(1))]
        mk <- intersect(
            unique(unlist(lapply(kids, function(k) {
                names(cs[[k]])[cs[[k]] %in% P]
            }))),
            colnames(tmat)
        )
        thrP <- stats::setNames(rep(NA_real_, length(mk)), mk)
        det <- list()
        for (k in mk) {
            if (n < min_events) {
                fb <- if (is.function(small_parent)) {
                    small_parent(k, P, n)
                } else {
                    NULL
                }
                if (!is.null(fb)) {
                    thrP[[k]] <- fb$threshold
                    det[[k]] <- fb
                    next
                }
                det[[k]] <- list(
                    threshold = NA_real_,
                    needs_review = TRUE,
                    source = sprintf(
                        "none: %s holds %d event(s), fewer than %d",
                        P,
                        n,
                        as.integer(min_events)
                    )
                )
                next
            }
            # A pair channel's direction is chosen on this parent's cells; the
            # projection of every cell is kept for scoring (attribute
            # pair_columns).
            if (is_pair_key(k) && !is.null(prs[[k]])) {
                ab <- prs[[k]]$markers
                if (!all(ab %in% colnames(tmat))) {
                    det[[k]] <- list(
                        threshold = NA_real_,
                        needs_review = TRUE,
                        source = paste(
                            "none: marker(s) not in panel:",
                            paste(setdiff(ab, colnames(tmat)), collapse = ", ")
                        )
                    )
                    next
                }
                pp <- pair_projection(
                    tmat[, ab[1]],
                    tmat[, ab[2]],
                    m,
                    prs[[k]]$sign
                )
                tmat[, k] <- pp$values
                pair_cols[[k]] <- pp
            }
            # A contour channel: the mixture is fitted on this parent's cells
            # and the cut is the declared contour level, not a density valley.
            if (is_contour_key(k) && !is.null(cts[[k]])) {
                ab <- cts[[k]]$markers
                if (!all(ab %in% colnames(tmat))) {
                    det[[k]] <- list(
                        threshold = NA_real_,
                        needs_review = TRUE,
                        source = paste(
                            "none: marker(s) not in panel:",
                            paste(setdiff(ab, colnames(tmat)), collapse = ", ")
                        )
                    )
                    next
                }
                cf <- contour_fit(
                    tmat[, ab[1]],
                    tmat[, ab[2]],
                    m,
                    cts[[k]],
                    min_events = min_events
                )
                cf$values <- contour_levels(cf, tmat[, ab[1]], tmat[, ab[2]])
                tmat[, k] <- cf$values
                contour_cols[[k]] <- cf
                thrP[[k]] <- if (isTRUE(cf$ok)) cf$level else NA_real_
                det[[k]] <- if (isTRUE(cf$ok)) {
                    list(
                        threshold = cf$level,
                        needs_review = FALSE,
                        source = "mixture_contour"
                    )
                } else {
                    list(
                        threshold = NA_real_,
                        needs_review = TRUE,
                        source = paste("none:", cf$reason)
                    )
                }
                next
            }
            rr <- if (length(formals(resolve)) >= 3L) {
                resolve(k, tmat[m, k], P)
            } else {
                resolve(k, tmat[m, k])
            }
            if (is_pair_key(k) && !is.null(pair_cols[[k]])) {
                ab <- prs[[k]]$markers
                tv <- function(z) if (z %in% names(thr)) thr[[z]] else NA_real_
                rr <- pair_fallback(rr, pair_cols[[k]], tv(ab[1]), tv(ab[2]))
            }
            thrP[[k]] <- rr$threshold
            det[[k]] <- rr
        }
        # bright and intermediate bounds, within the parent, for the markers
        # placed there
        sub <- lapply(kids, function(k) {
            spec[[k]][intersect(
                names(spec[[k]]),
                names(cs[[k]])[cs[[k]] %in% P]
            )]
        })
        hiP <- if (n >= min_events) {
            derive_intermediate_bounds(tmat, thrP, m, sub)
        } else {
            list()
        }
        out[[P]] <- list(thr = thrP, hi = hiP, details = det, n_parent = n)
    }
    attr(out, "pair_columns") <- if (length(pair_cols)) pair_cols else NULL
    attr(out, "contour_columns") <- if (length(contour_cols)) {
        contour_cols
    } else {
        NULL
    }
    out
}

# The label of the remainder
#
# Cells inside the parent gate that match no declared population get this label.
# It is defined once here, because several steps have to tell it from a
# population, for example the findings of explore mode.

#' The cuts behind each population that no density minimum placed
#'
#' A marker with one mode and no control gets a tail gate above the
#' dominant mode (see [tail_gate_cut()]). That is a convention, not a boundary
#' in the data. For a rare functional population such as cytokine-positive T
#' cells it decides almost the whole result: on an open ICS data set the
#' CD107a tail gate sat at asinh 2.2 where the manual gate started at 3.9, and
#' the run reported 1,806 CD107a+ CD4 T cells where the manual gate had 68. In
#' ICS the frequency in the unstimulated sample of the same donor is
#' subtracted from that of the stimulated one (Maecker et al. 2005,
#' https://doi.org/10.1186/1471-2172-6-13); without that control the
#' frequency is not a measurement. This names, per sample and population, the
#' cuts in its definition, inherited ones included, that had no density
#' minimum, so the frequency table can say so beside the number.
#' @param freq frequency table with `sample_id` and `population`.
#' @param spec resolved specification (attribute `cut_scope`).
#' @param thr cuts on the CD45+ cells: `sample_id`, `marker`, `source`.
#' @param scoped cuts within parents: `sample_id`, `marker`, `within`,
#'   `source`; or NULL.
#' @return character per row of `freq`: `"marker (source); ..."`, or `""`.
#' @keywords internal
population_cuts_without_minimum <- function(freq, spec, thr, scoped = NULL) {
    hit <- function(d) {
        s <- as.character(d$source)
        # A within-parent cut taken over from all cells that leaves (almost) the
        # whole parent on one side has no minimum in its favour either.
        no_minimum(s) |
            (s %in%
                c("cd45_cut_fallback", "cd45_valley_fallback") &
                (d$needs_review %||% FALSE) %in% TRUE)
    }
    population_cuts_named(freq, spec, thr, scoped, hit, function(d) {
        paste0(d$marker, " (", d$source, ")")
    })
}

#' The cuts behind each population that meet a condition
#' @inheritParams population_cuts_without_minimum
#' @param hit function of a cut table, TRUE per row that is to be named.
#' @param label function of a cut table, the text per row.
#' @return character per row of `freq`, `""` where no cut is named.
#' @keywords internal
population_cuts_named <- function(freq, spec, thr, scoped, hit, label) {
    cs <- attr(spec, "cut_scope") %||% list()
    key <- function(...) paste(..., sep = "\r")
    named <- function(d, within) {
        if (is.null(d) || !nrow(d)) {
            return(NULL)
        }
        stats::setNames(
            ifelse(hit(d) %in% TRUE, label(d), ""),
            key(d$sample_id, d$marker, within)
        )
    }
    txt <- c(named(thr, NA), if (!is.null(scoped)) named(scoped, scoped$within))
    vapply(
        seq_len(nrow(freq)),
        function(i) {
            P <- freq$population[i]
            d <- spec[[P]]
            if (is.null(d)) {
                return("")
            }
            mk <- setdiff(names(d), "any_of")
            sc <- vapply(
                mk,
                function(k) as.character(cs[[P]][[k]] %||% NA_character_),
                character(1)
            )
            z <- unname(txt[key(freq$sample_id[i], mk, sc)])
            paste(z[!is.na(z) & nzchar(z)], collapse = "; ")
        },
        character(1)
    )
}

#' Populations whose cut lies above a main peak that is probably positive
#'
#' Names, per sample and population, the cuts without a density minimum that
#' lie above the marker's main peak while that peak lies more than `sd_max`
#' SDs above zero signal; see [main_peak_above_zero()]. The marker's share of
#' positive cells is then probably far too low.
#' @inheritParams population_cuts_without_minimum
#' @param sd_max limit in SDs. Default 3.5, the distance the tail gate itself
#'   takes as the edge of a negative population.
#' @return character per row of `freq`, `""` where no cut is named.
#' @keywords internal
population_cuts_above_positive_peak <- function(
    freq,
    spec,
    thr,
    scoped = NULL,
    sd_max = 3.5
) {
    hit <- function(d) {
        if (is.null(d$main_peak_sd)) {
            rep(FALSE, nrow(d))
        } else {
            is.finite(d$main_peak_sd) &
                d$main_peak_sd > sd_max &
                d$threshold > d$main_peak
        }
    }
    population_cuts_named(freq, spec, thr, scoped, hit, function(d) {
        sprintf(
            "%s (peak %.1f SD above zero)",
            d$marker,
            d$main_peak_sd %||% NA_real_
        )
    })
}

#' Say how many tested samples rest on a cut without a density minimum
#'
#' A p-value does not show how the cuts behind it were placed. Where one group
#' has such cuts and the other has minima, a difference between the groups can
#' come from the placement: in an open technical control the same cells gave
#' naive CD4 T cells of 52 to 57% of CD4 T cells with a CCR7 minimum and 0 to
#' 5% without. The tests themselves are unchanged, because in most open data
#' sets the two kinds of cut agree.
#' @param gstats table from [stats_group_comparison()], or NULL.
#' @param freq frequency table with `cuts_without_minimum`.
#' @param group_of named vector, sample id to group.
#' @return `gstats` with `no_minimum_reference` and `no_minimum_comparison`,
#'   samples of each group whose population rests on such a cut.
#' @keywords internal
annotate_cut_support <- function(gstats, freq, group_of) {
    if (
        is.null(gstats) || !nrow(gstats) || is.null(freq$cuts_without_minimum)
    ) {
        return(gstats)
    }
    d <- qc_pass_rows(freq)
    g <- as.character(unname(group_of[as.character(d$sample_id)]))
    n <- function(p, grp) {
        sum(d$population == p & g %in% grp & nzchar(d$cuts_without_minimum))
    }
    gstats$no_minimum_reference <- mapply(
        n,
        gstats$population,
        gstats$reference_group
    )
    gstats$no_minimum_comparison <- mapply(
        n,
        gstats$population,
        gstats$comparison_group
    )
    gstats
}

#' Markers whose cut on all cells chooses between two valleys by a reference
#'
#' A marker with three modes (negative, intermediate, bright) has two valleys,
#' and the intermediate cells can belong to either side. For every marker that
#' defines a population as positive at the scope of all cells (a condition
#' `above`, not cut within a `parent:`), the valley next to the negative mode
#' and the deepest one are both found, and [valley_by_reference()] picks one
#' by the cells the configuration places outside every population positive
#' for the marker. Cuts within a parent split a population into subsets and
#' keep the deepest valley, and so do markers with a `bright:` or
#' `intermediate:` level, whose levels need both valleys.
#'
#' The rule was set on mass cytometry (CD66 in an open whole-blood set) and
#' runs on every platform. On fluorescence it changes almost nothing: on the
#' final runs of six open fluorescence setups the valley next to the negative
#' mode and the deepest one were the same cut for 201 of 202 such markers and
#' samples. The one difference was CD123 in a PBMC sample, where the lower
#' cut was a minimum below the weak bright mode (3.61, 1.6% positive) and the
#' other search ended on a tail gate (1.01, 17%).
#' @param spec resolved specification (attribute `cut_scope`).
#' @return character vector of marker names.
#' @keywords internal
lowest_valley_markers <- function(spec) {
    cs <- attr(spec, "cut_scope") %||% list()
    up <- character(0)
    lv <- character(0)
    for (P in names(spec)) {
        d <- spec[[P]]
        for (k in setdiff(names(d), "any_of")) {
            if (is_derived_key(k)) {
                next
            }
            v <- d[[k]]
            if (!is.character(v) || length(v) != 1L) {
                lv <- c(lv, k)
                next
            }
            if (v %in% c("bright", "intermediate", "dim")) {
                lv <- c(lv, k)
                next
            }
            scope <- cs[[P]][[k]] %||% NA_character_
            if (identical(v, "above") && is.na(scope)) up <- c(up, k)
        }
    }
    setdiff(unique(up), lv)
}

#' Defining cuts with no density minimum on a channel that receives spreading
#'
#' A tail gate lies at a fixed distance above the negative mode. Spillover
#' spreading from another channel widens the negative population, more so with
#' increasing intensity in the source channel (Nguyen et al. 2013,
#' https://doi.org/10.1002/cyto.a.22251), and some negative cells then lie above
#' the cut. For an `above` condition on such a cut, read the frequency as an
#' upper bound. In one open data set the plasmacytoid dendritic cells came out
#' at 2.4% of events, where 0.1 to 0.5% of PBMC is usual, because CD123 received
#' spreading from HLA-DR and CD4.
#' @param freq frequency table with `panel`, `population` and the column
#'   `cuts_without_minimum` from [population_cuts_without_minimum()].
#' @param spec resolved specification.
#' @param receivers `spreading_receivers.csv`: `panel`, `receiver`,
#'   `n_substantial_sources`, `worst_source`.
#' @return character per row of `freq`: `"marker (above; from source)"`
#'   joined with `"; "`, or `""`.
#' @keywords internal
population_cuts_on_spread_receivers <- function(freq, spec, receivers) {
    if (
        is.null(receivers) ||
            !nrow(receivers) ||
            is.null(freq$cuts_without_minimum)
    ) {
        return(rep("", nrow(freq)))
    }
    rec <- receivers[
        is.finite(receivers$n_substantial_sources) &
            receivers$n_substantial_sources > 0,
        ,
        drop = FALSE
    ]
    rkey <- paste(rec$panel, rec$receiver, sep = "\r")
    vapply(
        seq_len(nrow(freq)),
        function(i) {
            cw <- freq$cuts_without_minimum[i]
            if (is.na(cw) || !nzchar(cw)) {
                return("")
            }
            # strip only the final "(source)": marker names carry brackets of
            # their own, e.g. "CD123 (IL3RA) (tailgate)"
            mk <- sub(
                " \\([^()]*\\)$",
                "",
                strsplit(cw, "; ", fixed = TRUE)[[1]]
            )
            pnl <- if (!is.null(freq$panel)) {
                as.character(freq$panel[i])
            } else {
                NA_character_
            }
            j <- match(paste(pnl, mk, sep = "\r"), rkey)
            if (is.na(pnl)) {
                j <- match(mk, rec$receiver)
            }
            hit <- !is.na(j)
            if (!any(hit)) {
                return("")
            }
            d <- spec[[freq$population[i]]]
            dir <- vapply(
                mk[hit],
                function(k) {
                    v <- d[[k]]
                    if (is.character(v) && length(v) == 1L) v else "level"
                },
                character(1)
            )
            paste0(
                mk[hit],
                " (",
                dir,
                "; from ",
                rec$worst_source[j[hit]],
                ")",
                collapse = "; "
            )
        },
        character(1)
    )
}

#' The label assigned to cells inside the parent gate matching no population
#' @return A single string.
#' @keywords internal
catch_all_label <- function() "Other CD45+"

#' Is this population label the catch-all remainder rather than a real lineage?
#'
#' Matches the label this package assigns plus the conventional spellings an
#' imported or hand-edited table may carry, so a caller reasoning about coverage
#' cannot miss the remainder on a technicality of spelling.
#' @param x Character vector of population labels.
#' @return Logical vector, `TRUE` where the label is a catch-all.
#' @keywords internal
is_catch_all_label <- function(x) {
    x <- as.character(x)
    is.na(x) |
        !nzchar(trimws(x)) |
        grepl(
            "^[[:space:]]*(other|unclassified|unlabelled|unlabeled|unassigned|none|ungated)([[:space:]]|$|[+-])",
            x,
            ignore.case = TRUE
        )
}

# Positivity of a marker within a population

#' The cut that decides whether a cell of one population is positive for a
#' marker
#'
#' A cut over all CD45+ cells lies between the lineages that dominate the
#' mixture. For HLA-DR, CD38, CD25 or CD69 that is the gap below the bright
#' monocytes and B cells, so activated T cells of low or intermediate intensity
#' fall below it. Positivity within a subset is therefore gated on the events of
#' that subset, as in the openCyto templates (Finak et al. 2014), with the same
#' rule as the CD45+ cuts (`resolve`); see [derive_scoped_cuts()].
#'
#' The CD45+ cut is kept in three cases:
#'
#' * no minimum is found in the population and its median lies above the CD45+
#'   cut, so it is mostly positive;
#' * the marker belongs to the definition of the population;
#' * the population has fewer than `min_events` events.
#'
#' `scope` says which cut was used.
#'
#' @param x the population's values for the marker, on the analysis scale.
#' @param cd45_cut the marker's CD45+ cut in this sample.
#' @param defining TRUE when the marker is one of the population's own.
#' @param resolve `function(x)` returning a [resolve_threshold()] result.
#' @param min_events fewest events a within-population cut is derived from.
#'   Default 200, as [derive_scoped_cuts()].
#' @param cd45_detail the CD45+ cut's [resolve_threshold()] result, for the
#'   source and review flag of a fallback to it.
#' @return list(threshold, scope, source, needs_review).
#' @keywords internal
within_population_cut <- function(
    x,
    cd45_cut,
    defining = FALSE,
    resolve,
    min_events = 200L,
    cd45_detail = NULL
) {
    x <- x[is.finite(x)]
    cd45 <- function(scope) {
        list(
            threshold = cd45_cut,
            scope = scope,
            source = as.character(cd45_detail$source %||% NA_character_),
            needs_review = isTRUE(cd45_detail$needs_review)
        )
    }
    if (isTRUE(defining)) {
        return(cd45("CD45+ (defining marker)"))
    }
    if (length(x) < min_events) {
        return(cd45(paste0("CD45+ (fewer than ", min_events, " events)")))
    }
    rr <- tryCatch(resolve(x), error = function(e) NULL)
    if (is.null(rr) || !is.finite(rr$threshold)) {
        return(cd45("CD45+ (no cut within population)"))
    }
    # A cut placed on the upper tail of the main mode reads that mode as
    # negative. Where half the population lies above the CD45+ cut the mode is
    # positive, and the tail cut would call almost every cell negative (CD127 on
    # CD4 T cells).
    md <- stats::median(x)
    if (
        is.finite(cd45_cut) &&
            md > cd45_cut &&
            rr$threshold > md &&
            (startsWith(as.character(rr$source), "tailgate") ||
                identical(as.character(rr$source), "quantile_fallback"))
    ) {
        return(cd45("CD45+ (most of the population is positive)"))
    }
    list(
        threshold = rr$threshold,
        scope = "within population",
        source = as.character(rr$source),
        needs_review = isTRUE(rr$needs_review)
    )
}

#' Other lineages' definitions that claim a population's cells
#'
#' `definition_overlaps.csv` lists, per sample, pairs of definitions with no
#' common ancestor that match the same cells. In brain, 77-92% of the
#' CD45-low microglia were above the CD3 cut, the run warned that T cells and
#' microglia overlapped, and `population_frequencies.csv` still reported T
#' cells at 36% of CD45+ as "quantified". This names, beside each value, the
#' competing definitions and the share of the population's own events they
#' also match.
#' @param freq frequency table with `sample_id`, `population`, `count`.
#' @param ovl `definition_overlaps.csv` rows, or NULL.
#' @return list(text = character per row, "B (45%)" joined with "; ", or "";
#'   max_share = the largest share, 0 where none).
#' @keywords internal
population_overlaps <- function(freq, ovl) {
    n <- nrow(freq)
    if (is.null(ovl) || !nrow(ovl)) {
        return(list(text = rep("", n), max_share = rep(0, n)))
    }
    ovl <- ovl[ovl$kind == "competing", , drop = FALSE]
    both <- rbind(
        data.frame(
            s = ovl$sample_id,
            p = ovl$definition_a,
            q = ovl$definition_b,
            k = ovl$cells_matching_both
        ),
        data.frame(
            s = ovl$sample_id,
            p = ovl$definition_b,
            q = ovl$definition_a,
            k = ovl$cells_matching_both
        )
    )
    key <- paste(both$s, both$p, sep = "\r")
    out <- lapply(seq_len(n), function(i) {
        j <- which(
            key == paste(freq$sample_id[i], freq$population[i], sep = "\r")
        )
        cnt <- suppressWarnings(as.numeric(freq$count[i]))
        if (!length(j) || !is.finite(cnt) || cnt <= 0) {
            return(list("", 0))
        }
        sh <- both$k[j] / cnt
        o <- order(-sh)
        j <- j[o]
        sh <- sh[o]
        # Shares are written in whole percent; below 1% a definition would read
        # 0%.
        keep <- sh >= 0.01
        if (!any(keep)) {
            return(list("", 0))
        }
        list(
            paste0(
                both$q[j][keep],
                " (",
                round(100 * sh[keep]),
                "%)",
                collapse = "; "
            ),
            max(sh)
        )
    })
    list(text = vapply(out, `[[`, "", 1), max_share = vapply(out, `[[`, 0, 2))
}

#' Defining cuts the resampling barely found
#' @param freq frequency table with `sample_id`, `population`.
#' @param spec resolved specification (attribute `cut_scope`).
#' @param ut `threshold_uncertainty.csv` rows: `sample_id`, `marker`,
#'   `bootstrap_valley_rate`; or NULL.
#' @param min_rate below this share of resamples the cut is unstable.
#'   Default 0.8.
#' @return character per row: "marker (found in 55% of resamples)" joined with
#'   "; ", or "".
#' @keywords internal
population_unstable_cuts <- function(freq, spec, ut, min_rate = 0.8) {
    if (is.null(ut) || !nrow(ut) || !"bootstrap_valley_rate" %in% names(ut)) {
        return(rep("", nrow(freq)))
    }
    cs <- attr(spec, "cut_scope") %||% list()
    r <- ut$bootstrap_valley_rate
    bad <- ut[is.finite(r) & r < min_rate, , drop = FALSE]
    if (!nrow(bad)) {
        return(rep("", nrow(freq)))
    }
    rate <- stats::setNames(
        bad$bootstrap_valley_rate,
        paste(bad$sample_id, bad$marker, sep = "\r")
    )
    vapply(
        seq_len(nrow(freq)),
        function(i) {
            d <- spec[[freq$population[i]]]
            if (is.null(d)) {
                return("")
            }
            mk <- setdiff(names(d), "any_of")
            mk <- mk[vapply(
                mk,
                function(k) {
                    is.na(cs[[freq$population[i]]][[k]] %||% NA_character_)
                },
                logical(1)
            )]
            v <- rate[paste(freq$sample_id[i], mk, sep = "\r")]
            hit <- !is.na(v)
            if (!any(hit)) {
                ""
            } else {
                paste0(
                    mk[hit],
                    " (found in ",
                    round(100 * v[hit]),
                    "% of resamples)",
                    collapse = "; "
                )
            }
        },
        character(1)
    )
}
