# Steps that place the cuts and count the populations.
# They are called in the order that pipeline.R gives; see run-state.R.

# The cuts each population places within its parent, and the rows that record
# them, for one sample at its current population cuts. Called once per sample,
# and again for a sample whose population cuts --peer-cuts replaced: a parent is
# gated by those cuts, so the cells its within-parent cuts, pairs and contours
# are found on change with them. `floors` is each channel's zero on its own
# scale (-Inf for scatter and derived channels), kept per sample so the second
# call does not need the sample's raw events. `bg`: cuts an unstimulated well
# sets, by parent and marker (see background.R). `peer`: cuts taken from the
# other samples, by parent and marker.
scope_sample <- function(
    s,
    pn,
    tmat,
    thr,
    tdet,
    cd45,
    hi,
    floors,
    pair_pp,
    contour_fit,
    rules,
    bg = NULL,
    peer = NULL
) {
    opt <- rules$opt
    spec <- rules$spec
    cfg_thr <- rules$cfg_thr
    pairs <- rules$pairs
    pair_scopes <- rules$pair_scopes
    contours <- rules$contours
    contour_scopes <- rules$contour_scopes
    scoped <- derive_scoped_cuts(
        tmat,
        thr,
        cd45,
        spec,
        hi_thr = hi,
        resolve = function(k, x, P) {
            rr <- resolve_threshold(
                k,
                x,
                adaptive = isTRUE(opt$adaptive_gates),
                tail = cfg_tail(cfg_thr[[k]]),
                floor = if (k %in% names(floors)) floors[[k]] else -Inf
            )
            rr <- replace_unsupported_cut(k, x, P, rr, thr, tdet, bg, peer)
            rr
        },
        # A parent too small to derive a cut in takes the marker's CD45+ cut
        # where that one is a density minimum; see the fallback above.
        small_parent = function(k, P, n) {
            if (
                !k %in% names(thr) ||
                    !is.finite(thr[[k]]) ||
                    !startsWith(
                        as.character(tdet[[k]]$source %||% ""),
                        "valley"
                    )
            ) {
                return(NULL)
            }
            list(
                threshold = thr[[k]],
                source = "cd45_valley_fallback",
                needs_review = FALSE,
                derived_threshold = NA_real_,
                derived_source = sprintf(
                    "none: %s holds %d event(s)",
                    P,
                    as.integer(n)
                )
            )
        }
    )
    for (.k in names(attr(scoped, "pair_columns"))) {
        pair_pp[[.k]] <- attr(scoped, "pair_columns")[[.k]]
        tmat[, .k] <- pair_pp[[.k]]$values
    }
    part <- pair_cut_rows(s, pn, thr, tdet, pair_pp, pairs, pair_scopes, scoped)
    pair_rows <- part$pair_rows
    pair_pp <- part$pair_pp
    for (.k in names(attr(scoped, "contour_columns"))) {
        contour_fit[[.k]] <- attr(scoped, "contour_columns")[[.k]]
        tmat[, .k] <- contour_fit[[.k]]$values
    }
    part <- contour_cut_rows(
        s,
        pn,
        tmat,
        tdet,
        cd45,
        contour_fit,
        contours,
        contour_scopes,
        scoped
    )
    contour_rows <- part$contour_rows
    contour_fit <- part$contour_fit
    scoped_rows <- parent_cut_rows(s, pn, thr, scoped)
    list(
        scoped = scoped,
        tmat = tmat,
        pair_pp = pair_pp,
        contour_fit = contour_fit,
        pair_rows = pair_rows,
        contour_rows = contour_rows,
        scoped_rows = scoped_rows
    )
}

# the share of a within-parent contour's parent inside it, once scored
contour_inside <- function(rows, masks, tmat) {
    lapply(rows, function(r) {
        if (r$within != "CD45+" && isTRUE(r$fitted)) {
            m <- masks[[r$within]]
            if (!is.null(m) && sum(m)) {
                r$pct_of_scope_inside <- 100 *
                    mean(tmat[m, r$contour] < r$level)
            }
        }
        r
    })
}

# Score a sample again after its cuts changed: the cuts, pairs and contours
# found within parents are derived again (with `peer`, the within-parent cuts
# set from the other samples), and its rows in thresholds_within_parents.csv,
# pair_cuts.csv and contour_cuts.csv replace the old ones where they stood.
rescore_sample <- function(
    s,
    pops,
    pair_rows,
    contour_rows,
    scoped_rows,
    gates,
    fpr,
    rules,
    peer = NULL
) {
    spec <- rules$spec
    pair_scopes <- rules$pair_scopes
    contour_scopes <- rules$contour_scopes
    P <- pops[[s]]
    cd45 <- gates[[s]]$masks$cd45_pos
    pn <- fpr$assignment[[s]]
    # what was found within the old parents goes, so a parent now too small
    # leaves no fit behind
    .within <- c(
        names(pair_scopes)[!is.na(unlist(pair_scopes))],
        names(contour_scopes)[!is.na(unlist(contour_scopes))]
    )
    .within <- intersect(.within, colnames(P$tmat))
    P$tmat[, .within] <- NA_real_
    P$pairs <- P$pairs[setdiff(names(P$pairs), .within)]
    P$contours <- P$contours[setdiff(names(P$contours), .within)]
    hi <- derive_intermediate_bounds(P$tmat, P$thresholds, cd45, spec)
    .sc <- scope_sample(
        s,
        pn,
        P$tmat,
        P$thresholds,
        P$details,
        cd45,
        hi,
        P$floors,
        P$pairs,
        P$contours,
        rules,
        peer = peer
    )
    sp <- score_populations(
        .sc$tmat,
        P$thresholds,
        cd45,
        spec,
        hi_thr = hi,
        scoped = .sc$scoped
    )
    # the sample's rows are replaced where they stood
    .swap <- function(rows, new) {
        is_s <- vapply(rows, function(r) identical(r$sample_id, s), logical(1))
        if (!any(is_s)) {
            return(c(rows, new))
        }
        i <- seq_along(rows)
        first <- which(is_s)[1]
        c(rows[i < first], new, rows[i > first & !is_s])
    }
    pair_rows <- .swap(pair_rows, .sc$pair_rows)
    contour_rows <- .swap(
        contour_rows,
        contour_inside(.sc$contour_rows, sp$masks, .sc$tmat)
    )
    scoped_rows <- .swap(scoped_rows, .sc$scoped_rows)
    pops[[s]]$scored <- sp
    pops[[s]]$hi_thresholds <- hi
    pops[[s]]$tmat <- .sc$tmat
    pops[[s]]$scoped <- .sc$scoped
    pops[[s]]$pairs <- .sc$pair_pp
    pops[[s]]$contours <- .sc$contour_fit
    pops[[s]]$peer <- peer
    list(
        pops = pops,
        pair_rows = pair_rows,
        contour_rows = contour_rows,
        scoped_rows = scoped_rows
    )
}

# Count and percentage of every population in every sample.
core_frequencies <- function(pops, gates, fpr, verdicts, opt) {
    do.call(
        rbind,
        lapply(names(pops), function(s) {
            m <- pops[[s]]$scored$masks
            par <- sum(gates[[s]]$masks$cd45_pos)
            if (!length(m)) {
                return(NULL)
            }
            out <- data.frame(
                sample_id = s,
                panel = fpr$assignment[[s]],
                population = names(m),
                count = vapply(m, sum, integer(1)),
                pct_of_cd45_pos = 100 *
                    vapply(m, sum, integer(1)) /
                    max(1L, par),
                is_control = isTRUE(verdicts[[s]]$is_control),
                qc_status = verdicts[[s]]$qc_status %||% "pass",
                row.names = NULL,
                stringsAsFactors = FALSE
            )

            # "Other CD45+" as a row, with --other. It holds the CD45+ cells
            # that match no definition and shows how much of the data the
            # specification does not describe. The cells outside the union of
            # the populations are counted, because the populations overlap and a
            # sum would count cells twice.
            if (isTRUE(opt$include_other)) {
                covered <- Reduce(`|`, m)
                oth <- gates[[s]]$masks$cd45_pos & !covered
                out <- rbind(
                    out,
                    data.frame(
                        sample_id = s,
                        panel = fpr$assignment[[s]],
                        population = "Other CD45+",
                        count = sum(oth),
                        pct_of_cd45_pos = 100 * sum(oth) / max(1L, par),
                        is_control = isTRUE(verdicts[[s]]$is_control),
                        qc_status = verdicts[[s]]$qc_status %||% "pass",
                        row.names = NULL,
                        stringsAsFactors = FALSE
                    )
                )
            }
            out
        })
    )
}

# A cut within a parent that its own density does not support is replaced.
replace_unsupported_cut <- function(k, x, P, rr, thr, tdet, bg, peer) {
    if (k %in% names(bg[[P]])) {
        rr$derived_threshold <- rr$threshold
        rr$derived_source <- rr$source
        rr$threshold <- bg[[P]][[k]]
        rr$source <- "background_q999"
        rr$needs_review <- FALSE
    } else if (k %in% names(peer[[P]])) {
        # the median of the minima the other samples found within the same
        # parent; see peer_scoped_replacements()
        rr$derived_threshold <- rr$threshold
        rr$derived_source <- rr$source
        rr$threshold <- peer[[P]][[k]]
        rr$source <- "peer_median"
        rr$needs_review <- TRUE
    } else if (
        no_minimum(rr$source) &&
            k %in% names(thr) &&
            is.finite(thr[[k]]) &&
            startsWith(as.character(tdet[[k]]$source %||% ""), "valley")
    ) {
        # A cut within the parent that has no minimum does not replace a CD45+
        # cut that has one. A parent of a few hundred cells often shows no
        # significant minimum, and the tail gate then lies above its dominant
        # mode, which within T cells is the CD4+ one: CD4 T cells were 0% in
        # all six files of a public CyTOF data set whose CD45+ cells had a CD4
        # valley. The cut is flagged where the CD45+ minimum leaves almost the
        # whole parent on one side. In lung T cells it lay below a small group
        # of autofluorescent events, above every T cell.
        .fa <- mean(x > thr[[k]], na.rm = TRUE)
        rr$derived_threshold <- rr$threshold
        rr$derived_source <- rr$source
        rr$threshold <- thr[[k]]
        rr$source <- "cd45_valley_fallback"
        rr$needs_review <- !(.fa >= 0.01 && .fa <= 0.99)
    } else if (
        no_minimum(rr$source) &&
            k %in% names(thr) &&
            is.finite(thr[[k]]) &&
            is.finite(rr$threshold) &&
            !((.fr <- mean(x > rr$threshold, na.rm = TRUE)) >= 0.01 &&
                .fr <= 0.99)
    ) {
        # A tail gate that leaves 99% of the parent on one side does not
        # divide it. Within CD4 T cells CD127 has one mode; the tail gate lay
        # above 99.2% of the parent, `CD127: below` removed nothing, and
        # regulatory T cells were 31% of the CD4 T cells. The CD45+ cut of the
        # marker is used instead.
        #
        # Cytokines in ICS are often below 1% of their parent and are treated
        # in the same way. On an open ICS set the cut on all cells then agreed
        # with the manual IFNg and TNFa gates within CD4 T cells with F1 0.97
        # and 1.00 in the responding well, and 0.75-1.00 in two wells with
        # 4-28 manual events. Of 235 cuts at a density minimum within a parent
        # in the open data, 234 left at least 1% on the smaller side, and this
        # rule does not change cuts at a minimum.
        .fa <- mean(x > thr[[k]], na.rm = TRUE)
        rr$derived_threshold <- rr$threshold
        rr$derived_source <- rr$source
        rr$threshold <- thr[[k]]
        rr$source <- "cd45_cut_fallback"
        # still flagged when the CD45+ cut splits the parent no better
        rr$needs_review <- !(.fa >= 0.01 && .fa <= 0.99)
    }
    rr
}

# The rows of pair_cuts.csv for one sample.
pair_cut_rows <- function(
    s,
    pn,
    thr,
    tdet,
    pair_pp,
    pairs,
    pair_scopes,
    scoped
) {
    pair_rows <- list()
    for (.k in names(pair_pp)) {
        .w <- pair_scopes[[.k]]
        .tv <- if (is.na(.w)) thr else scoped[[.w]]$thr
        .t <- if (.k %in% names(.tv)) .tv[[.k]] else NA_real_
        .d <- if (is.na(.w)) tdet[[.k]] else scoped[[.w]]$details[[.k]]
        .ln <- if (is.finite(.t)) {
            pair_line(pair_pp[[.k]], .t)
        } else {
            c(
                a = NA_real_,
                b = NA_real_,
                c = NA_real_,
                slope = NA_real_,
                intercept = NA_real_
            )
        }
        pair_rows[[length(pair_rows) + 1L]] <- data.frame(
            sample_id = s,
            panel = pn,
            pair = .k,
            marker_x = pairs[[.k]]$markers[1],
            marker_y = pairs[[.k]]$markers[2],
            within = if (is.na(.w)) "CD45+" else .w,
            angle_deg = pair_pp[[.k]]$angle_deg,
            angle_at_limit = isTRUE(pair_pp[[.k]]$at_limit),
            valley_rel_depth = pair_pp[[.k]]$rel_depth,
            angles_with_valley = pair_pp[[.k]]$n_angles_with_valley,
            threshold = .t,
            source = .d$source %||% NA_character_,
            needs_review = isTRUE(.d$needs_review),
            line_slope = unname(.ln["slope"]),
            line_intercept = unname(.ln["intercept"]),
            stringsAsFactors = FALSE
        )
        pair_pp[[.k]]$values <- NULL
    }
    list(pair_rows = pair_rows, pair_pp = pair_pp)
}

# The rows of contour_cuts.csv for one sample.
contour_cut_rows <- function(
    s,
    pn,
    tmat,
    tdet,
    cd45,
    contour_fit,
    contours,
    contour_scopes,
    scoped
) {
    contour_rows <- list()
    for (.k in names(contours)) {
        .w <- contour_scopes[[.k]]
        .st <- contours[[.k]]
        .src <- if (is.na(.w)) {
            tdet[[.k]]$source
        } else {
            scoped[[.w]]$details[[.k]]$source
        }
        # a contour not fitted at all in this sample (parent too small, marker
        # missing) still gets its row, with the reason
        .cf <- contour_fit[[.k]] %||%
            list(
                ok = FALSE,
                level = .st$level,
                reason = sub("^none: ", "", .src %||% "marker(s) not in panel")
            )
        contour_rows[[length(contour_rows) + 1L]] <- data.frame(
            sample_id = s,
            panel = pn,
            contour = .k,
            marker_x = .st$markers[1],
            marker_y = .st$markers[2],
            within = if (is.na(.w)) "CD45+" else .w,
            source = .src %||% NA_character_,
            k_tried = paste(range(.st$k), collapse = "-"),
            contour_fit_summary(.cf),
            # within a parent this is filled in once the parent is scored
            pct_of_scope_inside = if (isTRUE(.cf$ok) && is.na(.w)) {
                100 * mean(tmat[cd45, .k] < .st$level)
            } else {
                NA_real_
            },
            stringsAsFactors = FALSE
        )
        if (!is.null(contour_fit[[.k]])) contour_fit[[.k]]$values <- NULL
    }
    list(contour_rows = contour_rows, contour_fit = contour_fit)
}

# The rows of thresholds_within_parents.csv for one sample.
parent_cut_rows <- function(s, pn, thr, scoped) {
    scoped_rows <- list()
    for (.P in names(scoped)) {
        for (.k in names(scoped[[.P]]$thr)) {
            .d <- scoped[[.P]]$details[[.k]]
            scoped_rows[[length(scoped_rows) + 1L]] <- data.frame(
                sample_id = s,
                panel = pn,
                marker = .k,
                within = .P,
                n_parent_events = scoped[[.P]]$n_parent,
                threshold = scoped[[.P]]$thr[[.k]],
                upper_bound = scoped[[.P]]$hi[[.k]] %||% NA_real_,
                source = .d$source %||% NA_character_,
                needs_review = isTRUE(.d$needs_review),
                cd45_threshold = if (.k %in% names(thr)) {
                    thr[[.k]]
                } else {
                    NA_real_
                },
                main_peak = unname((.d$main_peak %||% NA_real_)[1]),
                main_peak_sd = unname((.d$main_peak %||% c(NA_real_, NA_real_))[
                    2
                ]),
                stringsAsFactors = FALSE
            )
            # what the parent's own data gave, where a background well or the
            # other samples set the cut
            .rep_by <- isTRUE(
                .d$source %in% c("background_q999", "peer_median")
            )
            scoped_rows[[length(scoped_rows)]]$derived_threshold <-
                if (.rep_by) .d$derived_threshold %||% NA_real_ else NA_real_
            scoped_rows[[length(scoped_rows)]]$derived_source <-
                if (.rep_by) {
                    .d$derived_source %||% NA_character_
                } else {
                    NA_character_
                }
        }
    }
    scoped_rows
}

# The transformed values of one sample, one column per marker that is needed.
#
# Channels a population can use: fluorescence markers, and scatter channels
# that the specification names. Granulocytes are defined by high side
# scatter and not by an antibody in many panels. Scatter is transformed with
# log10, because it is positive and spans decades; the cofactor derived for
# fluorescence does not apply.
transform_sample <- function(rules, cf, g, rd, pn) {
    spec <- rules$spec
    blocks <- rules$blocks
    transforms <- rules$transforms
    pairs <- rules$pairs
    pair_scopes <- rules$pair_scopes
    contours <- rules$contours
    contour_scopes <- rules$contour_scopes
    needed <- spec_marker_names(spec)
    # Markers of the functional blocks are transformed too, also when no gate
    # uses them. tmat is the only transformed matrix, and both MFI tables read
    # from it; a marker missing there would have no rows.
    needed <- unique(c(needed, unlist(lapply(blocks, `[[`, "markers"))))
    avail <- intersect(needed, names(rd$marker_cols))
    sc_need <- intersect(needed, names(rd$scatter_cols))
    tr <- transforms[[pn]] %||% make_transform("arcsinh", cofactor = cf)
    tmat <- vapply(
        avail,
        function(m) tr$fn(rd$exprs[, rd$marker_cols[[m]]], m),
        numeric(nrow(rd$exprs))
    )
    colnames(tmat) <- avail
    if (length(sc_need)) {
        smat <- vapply(
            sc_need,
            function(k) {
                log10(pmax(rd$exprs[, rd$scatter_cols[[k]]], 1))
            },
            numeric(nrow(rd$exprs))
        )
        colnames(smat) <- sc_need
        tmat <- cbind(tmat, smat)
        avail <- c(avail, sc_need)
        log_msg(
            "  scatter channel(s) used as gates: ",
            paste(sc_need, collapse = ", "),
            " (log10 scale)"
        )
    }
    # Pair channels (R/pair-gates.R): the projection across a two-marker line.
    # One cut on the CD45+ cells gets its direction here and is then cut like
    # a marker; one cut within a parent is filled in by derive_scoped_cuts().
    pair_pp <- list()
    for (.k in names(pairs)) {
        .ab <- pairs[[.k]]$markers
        if (!all(.ab %in% colnames(tmat))) {
            next
        }
        if (is.na(pair_scopes[[.k]])) {
            .pp <- pair_projection(
                tmat[, .ab[1]],
                tmat[, .ab[2]],
                g$masks$cd45_pos,
                pairs[[.k]]$sign
            )
            tmat <- cbind(tmat, .pp$values)
            avail <- c(avail, .k)
            pair_pp[[.k]] <- .pp
        } else {
            tmat <- cbind(tmat, NA_real_)
        }
        colnames(tmat)[ncol(tmat)] <- .k
    }
    # Contour channels (R/contour-gates.R): each cell's contour level under the
    # declared cluster of a two-marker mixture. One fitted on the CD45+ cells
    # is fitted here; one within a parent by derive_scoped_cuts().
    contour_fits <- list()
    for (.k in names(contours)) {
        .ab <- contours[[.k]]$markers
        if (!all(.ab %in% colnames(tmat))) {
            next
        }
        if (is.na(contour_scopes[[.k]])) {
            .cf <- contour_fit(
                tmat[, .ab[1]],
                tmat[, .ab[2]],
                g$masks$cd45_pos,
                contours[[.k]]
            )
            tmat <- cbind(
                tmat,
                contour_levels(.cf, tmat[, .ab[1]], tmat[, .ab[2]])
            )
            avail <- c(avail, .k)
            contour_fits[[.k]] <- .cf
        } else {
            tmat <- cbind(tmat, NA_real_)
        }
        colnames(tmat)[ncol(tmat)] <- .k
    }
    list(
        avail = avail,
        tr = tr,
        tmat = tmat,
        pair_pp = pair_pp,
        contour_fits = contour_fits
    )
}

# The values of the control that is the reference for one marker, if there is
# one.
#
# The control is gated to the same level as the sample it is a control
# for. Taken one level looser it carries events, dead cells, CD45
# negatives, that the sample's own distribution no longer contains, and
# the reference is then not the comparison it claims to be.
control_values <- function(rules, ovr_applied, reads, gates, s, ctrl_s, tr, m) {
    cfg_ovr <- rules$cfg_ovr
    fmo_map <- rules$fmo_map
    fmo_group <- rules$fmo_group
    cx <- if (
        !is.null(ctrl_s) &&
            ctrl_s != s &&
            m %in% names(reads[[ctrl_s]]$marker_cols)
    ) {
        tr$fn(
            reads[[ctrl_s]]$exprs[
                gates[[ctrl_s]]$masks$cd45_pos,
                reads[[ctrl_s]]$marker_cols[[m]]
            ],
            m
        )
    } else {
        NULL
    }
    override <- sample_override(cfg_ovr, s, m)
    if (!is.null(override)) {
        ovr_applied <- c(ovr_applied, paste0(s, "\r", m))
    }
    # An FMO that is declared for this marker and applies to this sample is
    # the better reference, because it has the spreading of the real samples.
    # The calculation is the same; the reference and the recorded source
    # differ. See fmo.R.
    cut_kind <- "control_q995"
    fmo_id <- fmo_for_sample(fmo_map, s, m, fmo_group)
    if (
        !is.na(fmo_id) &&
            !is.null(reads[[fmo_id]]) &&
            m %in% names(reads[[fmo_id]]$marker_cols)
    ) {
        cx <- tr$fn(
            reads[[fmo_id]]$exprs[
                gates[[fmo_id]]$masks$cd45_pos,
                reads[[fmo_id]]$marker_cols[[m]]
            ],
            m
        )
        # A minus-multiple tube is recorded under its own source string, because
        # its negative is narrower than a true FMO's and the resulting cut is
        # therefore permissive. The reader sees which control produced each
        # threshold in thresholds_used.csv rather than having to infer it.
        .ck <- fmo_map$control_kind[
            fmo_map$sample_id == fmo_id &
                fmo_map$marker == m
        ]
        cut_kind <- if (length(.ck) && identical(.ck[1], "minus_multiple")) {
            "fmm_q995"
        } else {
            "fmo_q995"
        }
    }
    list(
        cx = cx,
        override = override,
        ovr_applied = ovr_applied,
        cut_kind = cut_kind,
        fmo_id = fmo_id
    )
}

# The cut on the control, and whether the control can be used.
#
# Place the cut on the control and check whether the control can be used.
# A high percentile of a control with a bright tail lies in the tail, and
# a tube that is brighter than the sample is no minus control. See
# control_cut().
judge_control <- function(
    fmo_used,
    ctrl_refused,
    s,
    g,
    ctrl_s,
    tmat,
    m,
    cx,
    fmo_id
) {
    ctrl_cut <- NULL
    if (!is.null(cx)) {
        ctrl_cut <- control_cut(cx, tmat[g$masks$cd45_pos, m])
        if (!is.na(fmo_id)) {
            fmo_used[[length(fmo_used) + 1L]] <- data.frame(
                sample_id = s,
                marker = m,
                fmo_threshold = ctrl_cut$threshold,
                fmo_quantile_cut = ctrl_cut$quantile_cut,
                fmo_robust_cut = ctrl_cut$robust_cut,
                fmo_verdict = ctrl_cut$verdict,
                fmo_sample = fmo_id,
                stringsAsFactors = FALSE
            )
        }
        if (!is.finite(ctrl_cut$threshold)) {
            ctrl_refused[[length(ctrl_refused) + 1L]] <- data.frame(
                sample_id = s,
                marker = m,
                control = if (!is.na(fmo_id)) {
                    fmo_id
                } else {
                    (ctrl_s %||% NA_character_)
                },
                reason = ctrl_cut$verdict,
                stringsAsFactors = FALSE
            )
        }
    }
    ctrl_ok <- !is.null(ctrl_cut) && is.finite(ctrl_cut$threshold)
    list(
        ctrl_cut = ctrl_cut,
        fmo_used = fmo_used,
        ctrl_refused = ctrl_refused,
        ctrl_ok = ctrl_ok
    )
}

# Places the cut of one marker in one sample.
#
# A contour's cut is its declared level, not a density valley; like a
# pair channel it is kept out of thresholds_used.csv (contour_cuts.csv
# records the fit).
place_marker_cut <- function(
    rules,
    ovr_applied,
    fmo_used,
    ctrl_refused,
    reads,
    gates,
    s,
    thr_rows,
    g,
    rd,
    pn,
    ctrl_s,
    tr,
    tmat,
    pair_pp,
    contour_fits,
    thr,
    tdet,
    qdens,
    valley_alt,
    lowpeak_alt,
    m
) {
    opt <- rules$opt
    cfg_thr <- rules$cfg_thr
    pairs <- rules$pairs
    .lowest_mk <- rules$lowest_mk
    if (is_contour_key(m)) {
        .cf <- contour_fits[[m]]
        thr[[m]] <- if (isTRUE(.cf$ok)) .cf$level else NA_real_
        tdet[[m]] <- if (isTRUE(.cf$ok)) {
            list(
                threshold = .cf$level,
                needs_review = FALSE,
                source = "mixture_contour"
            )
        } else {
            list(
                threshold = NA_real_,
                needs_review = TRUE,
                source = paste("none:", .cf$reason)
            )
        }
        return(list(
            thr = thr,
            tdet = tdet,
            ovr_applied = ovr_applied,
            fmo_used = fmo_used,
            ctrl_refused = ctrl_refused,
            lowpeak_alt = lowpeak_alt,
            valley_alt = valley_alt,
            qdens = qdens,
            thr_rows = thr_rows
        ))
    }
    part <- control_values(rules, ovr_applied, reads, gates, s, ctrl_s, tr, m)
    cx <- part$cx
    override <- part$override
    ovr_applied <- part$ovr_applied
    cut_kind <- part$cut_kind
    fmo_id <- part$fmo_id
    part <- judge_control(
        fmo_used,
        ctrl_refused,
        s,
        g,
        ctrl_s,
        tmat,
        m,
        cx,
        fmo_id
    )
    ctrl_cut <- part$ctrl_cut
    fmo_used <- part$fmo_used
    ctrl_refused <- part$ctrl_refused
    ctrl_ok <- part$ctrl_ok
    .rargs <- list(
        m,
        tmat[g$masks$cd45_pos, m],
        cfg_threshold(cfg_thr[[m]]),
        if (ctrl_ok) cx else NULL,
        override = override,
        control_kind = cut_kind,
        control_threshold = if (ctrl_ok) ctrl_cut$threshold else NULL,
        adaptive = isTRUE(opt$adaptive_gates),
        fmo_sets_cut = isTRUE(opt$fmo_sets_cut),
        tail = cfg_tail(cfg_thr[[m]]),
        # zero signal on this marker's scale; scatter is
        # log10 and strictly positive, so it has no floor
        floor = if (m %in% names(rd$marker_cols)) tr$fn(0, m) else -Inf,
        tail_gate = TRUE
    )
    # A lineage-defining cut tries the valley next to the negative mode; when
    # the deepest valley is another one, the choice is made after this loop,
    # once the cuts of the excluding markers exist: see valley_by_reference().
    rr <- do.call(
        resolve_threshold,
        c(.rargs, list(prefer = if (m %in% .lowest_mk) "lowest" else "deepest"))
    )
    if (m %in% .lowest_mk && identical(rr$source, "valley_low_peak")) {
        .rl <- do.call(
            resolve_threshold,
            c(.rargs, list(prefer = "lowest", low_peak = FALSE))
        )
        if (is.finite(.rl$threshold) && .rl$threshold < rr$threshold) {
            lowpeak_alt[[m]] <- .rl
        }
    }
    if (m %in% .lowest_mk && identical(rr$source, "valley")) {
        .rd <- do.call(resolve_threshold, c(.rargs, list(prefer = "deepest")))
        if (
            identical(.rd$source, "valley") &&
                is.finite(.rd$threshold) &&
                abs(.rd$threshold - rr$threshold) > 1e-6
        ) {
            valley_alt[[m]] <- .rd
        }
    }
    # A pair channel: no valley gives the corner of its two markers' cuts,
    # resolved earlier in this loop (pair channels come last in avail). Its
    # values are standardised per sample, so it is not compared across
    # samples (peer cuts, drift, scale outliers): pair_cuts.csv records it.
    if (is_pair_key(m)) {
        .ab <- pairs[[m]]$markers
        .tv <- function(z) if (z %in% names(thr)) thr[[z]] else NA_real_
        rr <- pair_fallback(rr, pair_pp[[m]], .tv(.ab[1]), .tv(.ab[2]))
        thr[[m]] <- rr$threshold
        tdet[[m]] <- rr
        return(list(
            thr = thr,
            tdet = tdet,
            ovr_applied = ovr_applied,
            fmo_used = fmo_used,
            ctrl_refused = ctrl_refused,
            lowpeak_alt = lowpeak_alt,
            valley_alt = valley_alt,
            qdens = qdens,
            thr_rows = thr_rows
        ))
    }
    thr[[m]] <- rr$threshold
    tdet[[m]] <- rr
    qdens[[m]] <- tmat[g$masks$cd45_pos, m]
    thr_rows[[length(thr_rows) + 1L]] <- data.frame(
        sample_id = s,
        panel = pn,
        marker = m,
        threshold = rr$threshold,
        source = rr$source,
        needs_review = rr$needs_review,
        # The arcsinh cofactor this cut sits under; NA under logicle or no
        # transform, where the panel's derived cofactor was not applied, and
        # for a scatter channel, which is on log10.
        cofactor = if (
            !is.null(tr$cofactor_of) && m %in% names(rd$marker_cols)
        ) {
            tr$cofactor_of(m)
        } else {
            NA_real_
        },
        # The cut the sample's own density implied, kept even where a control
        # replaced it, so the two remain comparable downstream.
        derived_threshold = rr$derived_threshold %||% NA_real_,
        derived_source = rr$derived_source %||% NA_character_,
        main_peak = unname((rr$main_peak %||% NA_real_)[1]),
        main_peak_sd = unname((rr$main_peak %||% c(NA_real_, NA_real_))[2]),
        # Carried on every row, but dropped again before the table is written
        # unless the run actually declares an override. Two all-NA columns are
        # still a change to a published file, and a run with no overrides must
        # produce the table it always produced.
        override_reason = rr$override_reason %||% NA_character_,
        override_by = rr$override_by %||% NA_character_,
        stringsAsFactors = FALSE
    )
    list(
        thr = thr,
        tdet = tdet,
        ovr_applied = ovr_applied,
        fmo_used = fmo_used,
        ctrl_refused = ctrl_refused,
        lowpeak_alt = lowpeak_alt,
        valley_alt = valley_alt,
        qdens = qdens,
        thr_rows = thr_rows
    )
}

# Two density minima: the excluded cells decide which one is the cut.
#
# Two density minima on a lineage-defining marker: cells the configuration
# excludes from every population positive for it decide which one
# separates the negatives (see valley_by_reference()).
choose_between_minima <- function(
    rules,
    s,
    thr_rows,
    g,
    tmat,
    thr,
    tdet,
    valley_alt
) {
    spec <- rules$spec
    for (m in names(valley_alt)) {
        .ch <- valley_by_reference(
            m,
            tmat[g$masks$cd45_pos, , drop = FALSE],
            thr,
            spec,
            low = thr[[m]],
            deep = valley_alt[[m]]$threshold
        )
        .pc <- function(z) {
            if (is.finite(z)) paste0(round(100 * z, 1), "%") else "NA"
        }
        if (identical(.ch$choice, "lowest")) {
            log_msg(
                "  ",
                s,
                " / ",
                m,
                ": two density minima (",
                round(thr[[m]], 2),
                " and ",
                round(.ch$threshold, 2),
                " is lower); the lower one is kept: ",
                .pc(.ch$ref_above_low),
                " of ",
                .ch$n_reference,
                " cells positive for ",
                paste(.ch$from, collapse = " or "),
                " lie above it, against ",
                .pc(.ch$other_above_low),
                " of the other cells"
            )
            next
        }
        .why <- if (is.finite(.ch$ref_above_low)) {
            paste0(
                .pc(.ch$ref_above_low),
                " of ",
                .ch$n_reference,
                " cells positive for ",
                paste(.ch$from, collapse = " or "),
                ", which the configuration excludes from ",
                "every population positive for ",
                m,
                ", lie above the lower one, against ",
                .pc(.ch$other_above_low),
                " of the other cells"
            )
        } else {
            "no reference of cells known to be negative, so the deepest minimum is kept"
        }
        log_msg(
            "  ",
            s,
            " / ",
            m,
            ": two density minima, ",
            round(thr[[m]], 2),
            " and ",
            round(.ch$threshold, 2),
            "; the upper (deepest) one is taken: ",
            .why
        )
        .old <- thr[[m]]
        tdet[[m]] <- valley_alt[[m]]
        tdet[[m]]$lower_valley <- .old
        thr[[m]] <- .ch$threshold
        .k <- which(vapply(
            thr_rows,
            function(r) {
                identical(as.character(r$sample_id), s) &&
                    identical(as.character(r$marker), m)
            },
            logical(1)
        ))
        if (length(.k)) {
            .k <- max(.k)
            thr_rows[[.k]]$threshold <- .ch$threshold
            thr_rows[[.k]]$needs_review <- tdet[[m]]$needs_review %||% FALSE
        }
    }
    list(tdet = tdet, thr = thr, thr_rows = thr_rows)
}

# A minimum below a weak bright population is kept only for the marker's own
# positives.
#
# A minimum below a weak bright population is kept only where that
# population is the marker's own positives, not cells the configuration
# excludes (see reference_share_above()).
reject_low_minima <- function(
    rules,
    s,
    thr_rows,
    g,
    tmat,
    thr,
    tdet,
    lowpeak_alt
) {
    spec <- rules$spec
    for (m in names(lowpeak_alt)) {
        .alt <- lowpeak_alt[[m]]
        .sh <- reference_share_above(
            m,
            tmat[g$masks$cd45_pos, , drop = FALSE],
            thr,
            spec,
            c(thr[[m]], .alt$threshold)
        )
        if (is.null(.sh) || !all(is.finite(.sh)) || .sh[1] < .sh[2]) {
            next
        }
        log_msg(
            "  ",
            s,
            " / ",
            m,
            ": the minimum below a weak bright population (",
            round(thr[[m]], 2),
            ") is not used: ",
            round(100 * .sh[1]),
            "% of the events above it are cells the configuration excludes ",
            "from every population positive for ",
            m,
            ", against ",
            round(100 * .sh[2]),
            "% above ",
            round(.alt$threshold, 2),
            " (",
            .alt$source,
            "), which is taken"
        )
        tdet[[m]] <- .alt
        thr[[m]] <- .alt$threshold
        .k <- which(vapply(
            thr_rows,
            function(r) {
                identical(as.character(r$sample_id), s) &&
                    identical(as.character(r$marker), m)
            },
            logical(1)
        ))
        if (length(.k)) {
            .k <- max(.k)
            thr_rows[[.k]]$threshold <- .alt$threshold
            thr_rows[[.k]]$source <- .alt$source
            thr_rows[[.k]]$needs_review <- .alt$needs_review %||% FALSE
        }
    }
    list(tdet = tdet, thr = thr, thr_rows = thr_rows)
}

# Ion counts: a cut without a minimum is raised to the limit of negative
# cells.
#
# Ion counts: a cut without a density minimum is raised to the negative
# limit shown by cells that the configuration excludes from the positive
# population; see negative_reference_cut().
raise_to_negative_limit <- function(
    rules,
    s,
    thr_rows,
    g,
    rd,
    tmat,
    thr,
    tdet
) {
    spec <- rules$spec
    if (identical(rd$platform, "mass")) {
        .xc <- tmat[g$masks$cd45_pos, , drop = FALSE]
        for (m in intersect(names(thr), colnames(.xc))) {
            .src <- as.character(tdet[[m]]$source %||% "")
            # Not a count_background cut: that rule found most of the parent
            # above the background limit, i.e. most cells carry the tag, and
            # conjugates at the top of a reference then decide the quantile (on
            # an open marrow file CD3 went from 10 counts to 6.51 and the T
            # cells from 48% to 0.7%).
            if (
                is_derived_key(m) ||
                    !no_minimum(.src) ||
                    .src == "count_background"
            ) {
                next
            }
            .nr <- negative_reference_cut(m, .xc, thr, spec, current = thr[[m]])
            if (
                is.null(.nr) ||
                    !is.finite(.nr$threshold) ||
                    .nr$threshold <= thr[[m]]
            ) {
                next
            }
            .pc <- function(z) paste0(round(100 * z), "%")
            if (!isTRUE(.nr$accepted)) {
                if (
                    !(is.finite(.nr$ref_share_raised) &&
                        is.finite(.nr$ref_share_current) &&
                        .nr$ref_share_raised < .nr$ref_share_current)
                ) {
                    log_msg(
                        "  ",
                        s,
                        " / ",
                        m,
                        ": no density minimum; cut kept at ",
                        round(thr[[m]], 2),
                        " (",
                        .src,
                        "), not raised to ",
                        round(.nr$threshold, 2),
                        ", the 99.5th percentile of ",
                        .nr$n,
                        " cells positive for ",
                        paste(.nr$from, collapse = " or "),
                        ": ",
                        .pc(.nr$ref_share_raised),
                        " of the events above that would be such cells, ",
                        "against ",
                        .pc(.nr$ref_share_current),
                        " above the current cut, so the top of ",
                        "the reference is cell conjugates carrying ",
                        m,
                        ", not negative cells"
                    )
                } else {
                    log_msg(
                        "  ",
                        s,
                        " / ",
                        m,
                        ": no density minimum; cut kept at ",
                        round(thr[[m]], 2),
                        " (",
                        .src,
                        "), not raised to ",
                        round(.nr$threshold, 2),
                        ", the 99.5th percentile of ",
                        .nr$n,
                        " cells positive for ",
                        paste(.nr$from, collapse = " or "),
                        ": the events between the two cuts are ",
                        .pc(.nr$ref_share_band),
                        " such cells, against ",
                        .pc(.nr$ref_share_below),
                        " below the current cut and ",
                        .pc(.nr$ref_share_raised),
                        " above the raised one, so an estimated ",
                        .pc(
                            if (is.finite(.nr$negative_frac_band)) {
                                .nr$negative_frac_band
                            } else {
                                0
                            }
                        ),
                        " of them are negatives and the raise would remove ",
                        "more positive cells than negative ones"
                    )
                }
                next
            }
            log_msg(
                "  ",
                s,
                " / ",
                m,
                ": no density minimum; cut raised from ",
                round(thr[[m]], 2),
                " (",
                .src,
                ") to ",
                round(.nr$threshold, 2),
                ", the 99.5th percentile of ",
                .nr$n,
                " cells positive for ",
                paste(.nr$from, collapse = " or "),
                ", which the configuration excludes ",
                "from every population positive for ",
                m,
                " (",
                .pc(.nr$ref_share_raised),
                " of the events above it are such cells, against ",
                .pc(.nr$ref_share_current),
                " above the old cut; an estimated ",
                .pc(.nr$negative_frac_band),
                " of the events between the cuts are negatives)"
            )
            .k <- which(vapply(
                thr_rows,
                function(r) {
                    identical(as.character(r$sample_id), s) &&
                        identical(as.character(r$marker), m)
                },
                logical(1)
            ))
            if (!length(.k)) {
                next
            }
            .k <- max(.k)
            thr_rows[[.k]]$derived_threshold <- thr[[m]]
            thr_rows[[.k]]$derived_source <- .src
            thr_rows[[.k]]$threshold <- .nr$threshold
            thr_rows[[.k]]$source <- "negative_reference"
            thr_rows[[.k]]$needs_review <- FALSE
            tdet[[m]]$derived_threshold <- thr[[m]]
            tdet[[m]]$derived_source <- .src
            tdet[[m]]$threshold <- .nr$threshold
            tdet[[m]]$source <- "negative_reference"
            tdet[[m]]$needs_review <- FALSE
            thr[[m]] <- .nr$threshold
        }
    }
    list(thr_rows = thr_rows, tdet = tdet, thr = thr)
}

# Which cells the events removed at the margins were.
#
# Which cells the events removed at the margins were (see margin_events()).
compare_margin_events <- function(rules, s, margin_comp, rd, tr, tmat, thr) {
    .lowest_mk <- rules$lowest_mk
    if (!is.null(rd$margin_removed) && nrow(rd$margin_removed) >= 20L) {
        for (m in intersect(
            .lowest_mk,
            intersect(names(thr), names(rd$marker_cols))
        )) {
            if (!is.finite(thr[[m]])) {
                next
            }
            .xr <- tr$fn(rd$margin_removed[, rd$marker_cols[[m]]], m)
            .pr <- mean(.xr > thr[[m]], na.rm = TRUE)
            .pk <- mean(tmat[, m] > thr[[m]], na.rm = TRUE)
            margin_comp[[length(margin_comp) + 1L]] <- data.frame(
                sample_id = s,
                marker = m,
                n_removed = rd$margin$n %||% nrow(rd$margin_removed),
                n_removed_examined = nrow(rd$margin_removed),
                pct_removed_positive = round(100 * .pr, 2),
                pct_kept_positive = round(100 * .pk, 2),
                enrichment = if (.pk > 0) round(.pr / .pk, 2) else NA_real_,
                stringsAsFactors = FALSE
            )
        }
    }
    margin_comp
}

# Places all cuts of one sample and counts its populations.
score_sample <- function(
    rules,
    ovr_applied,
    fmo_used,
    ctrl_refused,
    reads,
    gates,
    s,
    pops,
    thr_rows,
    qc_recon,
    scoped_rows,
    margin_comp,
    pair_rows,
    contour_rows
) {
    spec <- rules$spec
    fpr <- rules$fpr
    ctrl_by_panel <- rules$ctrl_by_panel
    g <- gates[[s]]
    rd <- reads[[s]]
    cf <- g$cofactor
    pn <- fpr$assignment[[s]]
    ctrl_s <- ctrl_by_panel[[pn]]
    part <- transform_sample(rules, cf, g, rd, pn)
    avail <- part$avail
    tr <- part$tr
    tmat <- part$tmat
    pair_pp <- part$pair_pp
    contour_fits <- part$contour_fits
    thr <- setNames(rep(NA_real_, length(avail)), avail)
    tdet <- list()
    qdens <- list()
    valley_alt <- list()
    lowpeak_alt <- list()
    for (m in avail) {
        part <- place_marker_cut(
            rules,
            ovr_applied,
            fmo_used,
            ctrl_refused,
            reads,
            gates,
            s,
            thr_rows,
            g,
            rd,
            pn,
            ctrl_s,
            tr,
            tmat,
            pair_pp,
            contour_fits,
            thr,
            tdet,
            qdens,
            valley_alt,
            lowpeak_alt,
            m
        )
        thr <- part$thr
        tdet <- part$tdet
        ovr_applied <- part$ovr_applied
        fmo_used <- part$fmo_used
        ctrl_refused <- part$ctrl_refused
        lowpeak_alt <- part$lowpeak_alt
        valley_alt <- part$valley_alt
        qdens <- part$qdens
        thr_rows <- part$thr_rows
    }
    part <- choose_between_minima(
        rules,
        s,
        thr_rows,
        g,
        tmat,
        thr,
        tdet,
        valley_alt
    )
    tdet <- part$tdet
    thr <- part$thr
    thr_rows <- part$thr_rows
    part <- reject_low_minima(
        rules,
        s,
        thr_rows,
        g,
        tmat,
        thr,
        tdet,
        lowpeak_alt
    )
    tdet <- part$tdet
    thr <- part$thr
    thr_rows <- part$thr_rows
    part <- raise_to_negative_limit(rules, s, thr_rows, g, rd, tmat, thr, tdet)
    thr_rows <- part$thr_rows
    tdet <- part$tdet
    thr <- part$thr
    margin_comp <- compare_margin_events(
        rules,
        s,
        margin_comp,
        rd,
        tr,
        tmat,
        thr
    )
    hi <- derive_intermediate_bounds(tmat, thr, g$masks$cd45_pos, spec)
    # Cuts a population places within its parent, derived on the parent's
    # events by the same rule as the CD45+ ones. Controls are not used here:
    # they are gated to CD45+, which is not the parent these cuts describe.
    .floors <- vapply(
        stats::setNames(colnames(tmat), colnames(tmat)),
        function(k) {
            if (k %in% names(rd$marker_cols)) tr$fn(0, k) else -Inf
        },
        numeric(1)
    )
    .sc <- scope_sample(
        s,
        pn,
        tmat,
        thr,
        tdet,
        g$masks$cd45_pos,
        hi,
        .floors,
        pair_pp,
        contour_fits,
        rules
    )
    tmat <- .sc$tmat
    sp <- score_populations(
        tmat,
        thr,
        g$masks$cd45_pos,
        spec,
        hi_thr = hi,
        scoped = .sc$scoped
    )
    pair_rows <- c(pair_rows, .sc$pair_rows)
    contour_rows <- c(
        contour_rows,
        contour_inside(.sc$contour_rows, sp$masks, tmat)
    )
    scoped_rows <- c(scoped_rows, .sc$scoped_rows)
    pops[[s]] <- list(
        scored = sp,
        thresholds = thr,
        hi_thresholds = hi,
        details = tdet,
        tmat = tmat,
        scoped = .sc$scoped,
        pairs = .sc$pair_pp,
        contours = .sc$contour_fit,
        floors = .floors
    )
    qc_recon[[s]] <- list(
        sample_id = s,
        thresholds = tdet,
        marker_densities = qdens
    )
    list(
        ctrl_s = ctrl_s,
        ovr_applied = ovr_applied,
        fmo_used = fmo_used,
        ctrl_refused = ctrl_refused,
        thr_rows = thr_rows,
        margin_comp = margin_comp,
        pair_rows = pair_rows,
        contour_rows = contour_rows,
        scoped_rows = scoped_rows,
        pops = pops,
        qc_recon = qc_recon
    )
}

# Names the markers that the events removed at the margins carry.
report_margin_events <- function(opt, spec, margin_comp) {
    if (length(margin_comp)) {
        .mc <- do.call(rbind, margin_comp)
        write.csv(
            .mc,
            out_file(opt$outdir, "margin_composition.csv"),
            row.names = FALSE
        )
        log_msg(
            "wrote margin_composition.csv (the events removed at the margins, ",
            "by marker)"
        )
        # Warned at more than twice the kept share and at least 5% of the
        # removed events. On an open bone-marrow set, before events saturated
        # only in scatter were kept, 26% of the removed events were CD41+
        # against 3.9% of the kept (6.7-fold, megakaryocytes in a study of
        # them); on an open ICS set the removed events hold fewer CD3+ events
        # than the kept (0.2-0.3). Fewer than 20 removed events (the detection
        # limit used for counts) are not examined.
        .mb <- .mc[
            is.finite(.mc$enrichment) &
                .mc$enrichment > 2 &
                .mc$pct_removed_positive >= 5,
            ,
            drop = FALSE
        ]
        if (nrow(.mb)) {
            log_msg(
                "WARNING the events removed as saturated are not a random ",
                "subset: markers positive more than twice as often among them ",
                "as among the kept events. Populations positive for these ",
                "markers are under-counted:"
            )
            for (i in seq_len(min(nrow(.mb), 12L))) {
                log_msg(
                    "    ",
                    .mb$sample_id[i],
                    " / ",
                    .mb$marker[i],
                    ": ",
                    .mb$pct_removed_positive[i],
                    "% of ",
                    .mb$n_removed[i],
                    " removed against ",
                    .mb$pct_kept_positive[i],
                    "% of kept",
                    {
                        .pu <- populations_using_cut(spec, .mb$marker[i])
                        if (length(.pu)) {
                            paste0(
                                " (",
                                paste(utils::head(.pu, 4), collapse = ", "),
                                ")"
                            )
                        } else {
                            ""
                        }
                    }
                )
            }
            if (nrow(.mb) > 12L) {
                log_msg("    ... and ", nrow(.mb) - 12L, " more")
            }
        }
    }
    invisible(NULL)
}

# Stops when the files have none of the markers that the populations need.
#
# Most often the files name their dyes and not their markers. Nothing after
# this step has anything to work on.
stop_without_populations <- function(spec, fpr, pops) {
    if (
        length(spec) &&
            length(pops) &&
            !any(vapply(
                pops,
                function(p) length(p$scored$masks) > 0L,
                logical(1)
            ))
    ) {
        stop(
            "no population could be scored: each one needs a marker these ",
            "files do not have. They call their channels: ",
            paste(
                unique(unlist(lapply(fpr$panels, `[[`, "markers"))),
                collapse = ", "
            ),
            ". Use these names in the configuration, or export the files with ",
            "marker names. --explore-only clusters the cells without a ",
            "configuration",
            call. = FALSE
        )
    }
    invisible(NULL)
}

# Replaces population cuts that a sample's own density does not support.
#
# Keyed on thr_rows itself, not on .thr_df: the controls were taken out of
# .thr_df, so its positions are not thr_rows' wherever a control row came
# first, and the replacement was written onto another sample's row.
take_peer_cuts <- function(
    opt,
    fpr,
    gates,
    gadj,
    pops,
    thr_rows,
    qc_recon,
    scoped_rows,
    pair_rows,
    contour_rows,
    rules,
    peer_cuts
) {
    .row_of <- thr_row_index(thr_rows)
    for (r in seq_len(nrow(peer_cuts))) {
        s <- peer_cuts$sample_id[r]
        m <- peer_cuts$marker[r]
        k <- .row_of[[paste(s, m, sep = "\r")]]
        thr_rows[[k]]$derived_threshold <- thr_rows[[k]]$threshold
        thr_rows[[k]]$derived_source <- thr_rows[[k]]$source
        thr_rows[[k]]$threshold <- peer_cuts$threshold[r]
        thr_rows[[k]]$source <- "peer_median"
        pops[[s]]$thresholds[[m]] <- peer_cuts$threshold[r]
        pops[[s]]$details[[m]]$threshold <- peer_cuts$threshold[r]
        pops[[s]]$details[[m]]$source <- "peer_median"
        qc_recon[[s]]$thresholds[[m]] <- pops[[s]]$details[[m]]
    }
    # The parents these cuts gate have changed, so the cuts, pairs and
    # contours found within them are derived again on the new parents, and
    # the sample's rows in thresholds_within_parents.csv, pair_cuts.csv and
    # contour_cuts.csv are replaced.
    for (s in unique(peer_cuts$sample_id)) {
        part <- rescore_sample(
            s,
            pops,
            pair_rows,
            contour_rows,
            scoped_rows,
            gates,
            fpr,
            rules
        )
        pops <- part$pops
        pair_rows <- part$pair_rows
        contour_rows <- part$contour_rows
        scoped_rows <- part$scoped_rows
    }
    .padj <- do.call(
        rbind,
        lapply(seq_len(nrow(peer_cuts)), function(r) {
            gate_adjustment_row(
                peer_cuts$sample_id[r],
                "population cut",
                peer_cuts$marker[r],
                peer_cuts$old_source[r],
                peer_cuts$old_threshold[r],
                sprintf("replaced by %.3f", peer_cuts$threshold[r]),
                peer_cuts$reason[r],
                NA_real_,
                NA_real_
            )
        })
    )
    gadj <- if (!is.null(gadj) && nrow(gadj)) rbind(gadj, .padj) else .padj
    write.csv(
        gadj,
        out_file(opt$outdir, "gate_adjustments.csv"),
        row.names = FALSE
    )
    log_msg(
        "--peer-cuts: ",
        nrow(peer_cuts),
        " population cut(s) in ",
        length(unique(peer_cuts$sample_id)),
        " sample(s) replaced from the other ",
        "samples' cuts (gate_adjustments.csv):"
    )
    for (r in seq_len(nrow(peer_cuts))) {
        log_msg(
            "    ",
            peer_cuts$sample_id[r],
            " / ",
            peer_cuts$marker[r],
            ": ",
            round(peer_cuts$old_threshold[r], 3),
            " (",
            peer_cuts$old_source[r],
            ") -> ",
            round(peer_cuts$threshold[r], 3)
        )
    }
    list(
        thr_rows = thr_rows,
        pops = pops,
        qc_recon = qc_recon,
        pair_rows = pair_rows,
        contour_rows = contour_rows,
        scoped_rows = scoped_rows,
        gadj = gadj
    )
}

# The same for the cuts within a parent.
#
# Cuts within parents, once the parents themselves are final: a sample
# with no minimum where most of its panel found one takes the median of
# those minima. See peer_scoped_replacements().
take_peer_parent_cuts <- function(
    opt,
    smap,
    fpr,
    gates,
    gadj,
    pops,
    scoped_rows,
    pair_rows,
    contour_rows,
    rules,
    peer_grp
) {
    .sr_df <- if (length(scoped_rows)) {
        do.call(
            rbind,
            lapply(scoped_rows, function(r) {
                r[, c(
                    "sample_id",
                    "panel",
                    "marker",
                    "within",
                    "threshold",
                    "source",
                    "needs_review"
                )]
            })
        )
    }
    if (!is.null(.sr_df)) {
        .sr_df <- .sr_df[
            !.sr_df$sample_id %in% declared_controls(smap),
            ,
            drop = FALSE
        ]
        .sr_df$group <- if (!is.null(peer_grp) && nrow(.sr_df)) {
            unname(peer_grp[as.character(.sr_df$sample_id)])
        } else {
            rep(NA_character_, nrow(.sr_df))
        }
    }
    .srep <- if (!is.null(.sr_df) && nrow(.sr_df)) {
        peer_scoped_replacements(.sr_df)
    } else {
        NULL
    }
    if (!is.null(.srep)) {
        for (s in unique(.srep$sample_id)) {
            .ps <- .srep[.srep$sample_id == s, , drop = FALSE]
            .peer <- list()
            for (r in seq_len(nrow(.ps))) {
                .peer[[.ps$within[r]]][[.ps$marker[r]]] <- .ps$threshold[r]
            }
            part <- rescore_sample(
                s,
                pops,
                pair_rows,
                contour_rows,
                scoped_rows,
                gates,
                fpr,
                rules,
                peer = .peer
            )
            pops <- part$pops
            pair_rows <- part$pair_rows
            contour_rows <- part$contour_rows
            scoped_rows <- part$scoped_rows
        }
        .padj <- do.call(
            rbind,
            lapply(seq_len(nrow(.srep)), function(r) {
                gate_adjustment_row(
                    .srep$sample_id[r],
                    paste("cut within", .srep$within[r]),
                    .srep$marker[r],
                    .srep$old_source[r],
                    .srep$old_threshold[r],
                    sprintf("replaced by %.3f", .srep$threshold[r]),
                    .srep$reason[r],
                    NA_real_,
                    NA_real_
                )
            })
        )
        gadj <- if (!is.null(gadj) && nrow(gadj)) rbind(gadj, .padj) else .padj
        write.csv(
            gadj,
            out_file(opt$outdir, "gate_adjustments.csv"),
            row.names = FALSE
        )
        log_msg(
            "--peer-cuts: ",
            nrow(.srep),
            " cut(s) within parents in ",
            length(unique(.srep$sample_id)),
            " sample(s) replaced by the median of the minima the other ",
            "samples found within the same parent (gate_adjustments.csv):"
        )
        for (r in seq_len(nrow(.srep))) {
            log_msg(
                "    ",
                .srep$sample_id[r],
                " / ",
                .srep$marker[r],
                " within ",
                .srep$within[r],
                ": ",
                round(.srep$old_threshold[r], 3),
                " (",
                .srep$old_source[r],
                ") -> ",
                round(.srep$threshold[r], 3)
            )
        }
    }
    list(
        pops = pops,
        pair_rows = pair_rows,
        contour_rows = contour_rows,
        scoped_rows = scoped_rows
    )
}

# Cuts taken from the other samples of the panel (--peer-cuts).
use_peer_cuts <- function(
    opt,
    smap,
    fpr,
    gates,
    gadj,
    pops,
    thr_rows,
    qc_recon,
    scoped_rows,
    pair_rows,
    contour_rows,
    rules
) {
    .thr_df <- do.call(rbind, thr_rows)
    # Peers are the cohort's samples. A control tube's cuts describe a
    # different experiment, and as a peer they would move the median that a
    # sample's unsupported cut is replaced by.
    .thr_df <- .thr_df[
        !.thr_df$sample_id %in% declared_controls(smap),
        ,
        drop = FALSE
    ]
    # Peers are the samples of the same tissue, across groups and conditions:
    # autofluorescence and the negative populations differ between tissues,
    # while samples that are compared with each other need the same cut.
    # See peer_cut_replacements().
    .tcol <- opt[["tissue_column", exact = TRUE]] %||% "tissue"
    peer_grp <- sample_tissues(smap, .tcol)
    if (!is.null(peer_grp)) {
        log_msg(
            "--peer-cuts: peers are taken within each tissue ('",
            .tcol,
            "': ",
            paste(sort(unique(peer_grp)), collapse = ", "),
            ")"
        )
    } else if (!is.null(opt[["tissue_column", exact = TRUE]])) {
        log_msg(
            "NOTE --peer-cuts: --tissue-column '",
            .tcol,
            "' is not in the sample sheet, so all samples are peers"
        )
    }
    .thr_df$group <- if (!is.null(peer_grp)) {
        unname(peer_grp[as.character(.thr_df$sample_id)])
    } else {
        NA_character_
    }
    peer_cuts <- if (nrow(.thr_df)) peer_cut_replacements(.thr_df) else NULL
    if (!is.null(peer_cuts)) {
        part <- take_peer_cuts(
            opt,
            fpr,
            gates,
            gadj,
            pops,
            thr_rows,
            qc_recon,
            scoped_rows,
            pair_rows,
            contour_rows,
            rules,
            peer_cuts
        )
        thr_rows <- part$thr_rows
        pops <- part$pops
        qc_recon <- part$qc_recon
        pair_rows <- part$pair_rows
        contour_rows <- part$contour_rows
        scoped_rows <- part$scoped_rows
        gadj <- part$gadj
    }
    part <- take_peer_parent_cuts(
        opt,
        smap,
        fpr,
        gates,
        gadj,
        pops,
        scoped_rows,
        pair_rows,
        contour_rows,
        rules,
        peer_grp
    )
    pops <- part$pops
    pair_rows <- part$pair_rows
    contour_rows <- part$contour_rows
    scoped_rows <- part$scoped_rows
    list(
        thr_rows = thr_rows,
        pops = pops,
        qc_recon = qc_recon,
        pair_rows = pair_rows,
        contour_rows = contour_rows,
        scoped_rows = scoped_rows
    )
}

# Functional cuts set on the unstimulated well.
use_background_cuts <- function(
    spec,
    blocks,
    fpr,
    gates,
    pops,
    scoped_rows,
    bmap,
    rules
) {
    .fmk <- unique(unlist(lapply(blocks, `[[`, "markers")))
    .bg_cuts <- list()
    for (b in unique(bmap)) {
        if (is.null(pops[[b]])) {
            next
        }
        .bg_cuts[[b]] <- background_cuts(
            pops[[b]]$tmat,
            pops[[b]]$scored$masks,
            spec,
            .fmk
        )
        .nb <- sum(lengths(.bg_cuts[[b]]))
        log_msg(
            "background well ",
            b,
            ": ",
            .nb,
            " functional cut(s) within ",
            length(.bg_cuts[[b]]),
            " parent(s) set at its 99.9th percentile, for ",
            sum(bmap == b),
            " well(s): ",
            paste(names(bmap)[bmap == b], collapse = ", ")
        )
        if (!.nb) {
            log_msg(
                "  WARNING no cut could be set: no functional-block marker is ",
                "cut within a parent of at least 1,000 events in ",
                b
            )
        }
    }
    for (s in names(bmap)) {
        by_batch <- .bg_cuts[[bmap[[s]]]]
        if (!length(by_batch) || is.null(pops[[s]])) {
            next
        }
        P <- pops[[s]]
        cd45 <- gates[[s]]$masks$cd45_pos
        pn <- fpr$assignment[[s]]
        hi <- derive_intermediate_bounds(P$tmat, P$thresholds, cd45, spec)
        .sc <- scope_sample(
            s,
            pn,
            P$tmat,
            P$thresholds,
            P$details,
            cd45,
            hi,
            P$floors,
            P$pairs,
            P$contours,
            rules,
            bg = by_batch,
            peer = P$peer
        )
        sp <- score_populations(
            .sc$tmat,
            P$thresholds,
            cd45,
            spec,
            hi_thr = hi,
            scoped = .sc$scoped
        )
        .is_s <- vapply(
            scoped_rows,
            function(r) identical(r$sample_id, s),
            logical(1)
        )
        .first <- which(.is_s)[1]
        if (is.na(.first)) {
            scoped_rows <- c(scoped_rows, .sc$scoped_rows)
        } else {
            .i <- seq_along(scoped_rows)
            scoped_rows <- c(
                scoped_rows[.i < .first],
                .sc$scoped_rows,
                scoped_rows[.i > .first & !.is_s]
            )
        }
        pops[[s]]$scored <- sp
        pops[[s]]$hi_thresholds <- hi
        pops[[s]]$tmat <- .sc$tmat
        pops[[s]]$scoped <- .sc$scoped
    }
    list(scoped_rows = scoped_rows, pops = pops)
}

# Markers that did not stain in a sample.
#
# A marker with no positive cells in a sample, whose cut had to come from
# outside that sample's own density, is flagged and its cut marked for
# review. Nothing is removed: a failed stain and a sample with almost none of
# those cells look the same, so the user decides. See lineage_staining_check().
report_lineage_staining <- function(
    opt,
    spec,
    smap,
    fpr,
    gates,
    pops,
    thr_rows
) {
    .lst <- tryCatch(
        lineage_staining_check(
            pops,
            gates,
            spec,
            controls = declared_controls(smap),
            panel = unlist(fpr$assignment)
        ),
        error = function(e) NULL
    )
    if (!is.null(.lst)) {
        write.csv(
            .lst,
            out_file(opt$outdir, "lineage_staining.csv"),
            row.names = FALSE
        )
        .bad <- .lst[.lst$suspect_failed_stain, , drop = FALSE]
        if (nrow(.bad)) {
            log_msg(
                "WARNING ",
                nrow(.bad),
                " sample x marker stain(s) show almost no cells above the ",
                "panel's reference cut, and their own cut had no density ",
                "minimum or one far below the panel's (lineage_staining.csv). ",
                "Their populations are reported as measured; check the gating ",
                "pages and leave the sample out if the stain failed:"
            )
            for (r in seq_len(nrow(.bad))) {
                log_msg(
                    "    ",
                    .bad$sample_id[r],
                    " / ",
                    .bad$marker[r],
                    ": ",
                    signif(.bad$pct_above_reference[r], 3),
                    "% above the panel's reference cut ",
                    .bad$reference_cut[r],
                    ", cohort median ",
                    signif(.bad$cohort_median_pct[r], 3),
                    "% (own cut: ",
                    .bad$cut_source[r],
                    ")"
                )
            }
            for (r in seq_len(nrow(.bad))) {
                kk <- thr_row_index(thr_rows)[[paste(
                    .bad$sample_id[r],
                    .bad$marker[r],
                    sep = "\r"
                )]]
                if (!is.null(kk)) thr_rows[[kk]]$needs_review <- TRUE
            }
        }
        .cs_all <- attr(spec, "cut_scope") %||% list()
        .none <- markers_positive_nowhere(
            .lst,
            controls = declared_controls(smap),
            n_cd45 = vapply(
                gates,
                function(g) sum(g$masks$cd45_pos %||% FALSE),
                numeric(1)
            ),
            lod_events = opt$lod_events %||% 20L,
            markers = unique(unlist(lapply(names(spec), function(P) {
                d <- spec[[P]]
                names(d)[vapply(
                    names(d),
                    function(k) {
                        identical(d[[k]], "above") &&
                            is.na(.cs_all[[P]][[k]] %||% NA_character_)
                    },
                    logical(1)
                )]
            })))
        )
        for (r in seq_len(nrow(.none))) {
            log_msg(
                "WARNING ",
                .none$marker[r],
                " is above its cut in fewer than ",
                opt$lod_events %||% 20L,
                " events (at most ",
                .none$max_pct[r],
                "% of CD45+) in every sample (",
                .none$n_samples[r],
                "), and every population that needs it above its cut is ",
                "nearly empty. Either no cell in this run carries it, or its ",
                "cut lies above the stained cells (cuts: ",
                .none$sources[r],
                "). Check its ",
                "gating page; a thresholds: entry or a control sets the cut"
            )
        }
    }
    thr_rows
}

# Events positive for markers that the config keeps apart.
#
# Conjugates, missed doublets or unresolved autofluorescent cells; they enter
# several definitions at once. Counted, not removed. See lineage_conflicts().
# Warned above 2% of CD45+: on the open data sets, pairs of measured cuts
# gave at most 0.62% where nothing was wrong, and 2.7-4.7% where conjugates
# or a donor's CD66 background were found.
report_lineage_conflicts <- function(opt, spec, smap, reads, gates, pops) {
    .lcf <- tryCatch(
        lineage_conflicts(
            pops,
            gates,
            spec,
            saturated = lapply(reads, function(r) {
                z <- r$scatter_saturated
                if (is.null(z)) NULL else z$fsc | z$ssc
            })
        ),
        error = function(e) {
            log_msg(
                "NOTE lineage_conflicts.csv not written: ",
                conditionMessage(e)
            )
            NULL
        }
    )
    if (!is.null(.lcf) && nrow(.lcf)) {
        write.csv(
            .lcf,
            out_file(opt$outdir, "lineage_conflicts.csv"),
            row.names = FALSE
        )
        .lcs <- .lcf[
            !.lcf$sample_id %in% declared_controls(smap),
            ,
            drop = FALSE
        ]
        .lw <- .lcs[
            is.finite(.lcs$pct_two_plus_measured) &
                .lcs$pct_two_plus_measured > 2,
            ,
            drop = FALSE
        ]
        .ln <- .lcs[
            .lcs$pct_two_plus > 2 &
                !.lcs$sample_id %in% .lw$sample_id &
                nzchar(.lcs$cuts_not_measured),
            ,
            drop = FALSE
        ]
        if (nrow(.ln)) {
            log_msg(
                "NOTE ",
                nrow(.ln),
                " sample(s) have more than 2% of CD45+ events above the cuts ",
                "of two markers that the configuration keeps apart, but over ",
                "pairs with a cut placed without a density minimum (",
                paste(
                    unique(unlist(strsplit(
                        .ln$cuts_not_measured,
                        ", "
                    ))),
                    collapse = ", "
                ),
                "): such a cut can lie in the negatives' tail, and those ",
                "events are then in no population (lineage_conflicts.csv)"
            )
        }
        if (nrow(.lw)) {
            log_msg(
                "WARNING ",
                nrow(.lw),
                " sample(s) have more than 2% of CD45+ events above the cuts, ",
                "at density minima, of two markers that the configuration ",
                "keeps apart (lineage_conflicts.csv), so no population holds ",
                "them. They are cell conjugates, doublets the singlet gate ",
                "missed, large autofluorescent cells, or a cell type the ",
                "configuration does not define (CD3+ NK1.1+ NKT cells, for ",
                "instance):"
            )
            for (r in seq_len(nrow(.lw))) {
                log_msg(
                    "    ",
                    .lw$sample_id[r],
                    ": ",
                    .lw$pct_two_plus_measured[r],
                    "% (all pairs: ",
                    .lw$pct_two_plus[r],
                    "%; three or more: ",
                    .lw$pct_three_plus[r],
                    "%; most often ",
                    .lw$top_pair[r],
                    ", ",
                    .lw$pct_top_pair[r],
                    "%",
                    if (is.finite(.lw$pct_scatter_saturated[r])) {
                        paste0(
                            "; ",
                            .lw$pct_scatter_saturated[r],
                            "% saturated in scatter"
                        )
                    } else {
                        ""
                    },
                    ")"
                )
            }
        }
    }
    invisible(NULL)
}

# Cells of another lineage inside a population.
#
# Descriptive: the lineage markers of competing definitions read inside each
# population, with a density-minimum test. See population_purity().
report_purity <- function(opt, spec, smap, pops) {
    .pur <- tryCatch(
        population_purity(pops, spec, controls = declared_controls(smap)),
        error = function(e) {
            log_msg(
                "NOTE population_purity.csv not written: ",
                conditionMessage(e)
            )
            NULL
        }
    )
    if (!is.null(.pur) && nrow(.pur)) {
        write.csv(
            .pur,
            out_file(opt$outdir, "population_purity.csv"),
            row.names = FALSE
        )
        .ps <- .pur[
            !.pur$is_control & !is.na(.pur$valley_inside),
            ,
            drop = FALSE
        ]
        .pv <- if (nrow(.ps)) {
            stats::aggregate(valley_inside ~ population + marker, .ps, mean)
        } else {
            .ps
        }
        .pv <- .pv[.pv$valley_inside >= 0.5, , drop = FALSE]
        log_msg(
            "wrote population_purity.csv (",
            length(unique(paste(.pur$population, .pur$marker))),
            " population x marker pairs read; ",
            nrow(.pv),
            " with a density minimum inside ",
            "the population in at least half the samples",
            if (nrow(.pv)) {
                paste0(
                    ": ",
                    paste0(.pv$population, " / ", .pv$marker, collapse = "; ")
                )
            } else {
                ""
            },
            ")"
        )
    }
    invisible(NULL)
}

# Cells that match no definition.
report_unlabelled <- function(opt, smap, gates, pops) {
    .unl <- tryCatch(unlabelled_cells_table(pops, gates), error = function(e) {
        NULL
    })
    if (!is.null(.unl) && nrow(.unl)) {
        write.csv(
            .unl,
            out_file(opt$outdir, "unlabelled_cells.csv"),
            row.names = FALSE
        )
        .us <- .unl[
            !.unl$sample_id %in% declared_controls(smap),
            ,
            drop = FALSE
        ]
        .mp <- stats::median(.us$pct_unlabelled, na.rm = TRUE)
        .mr <- stats::median(.us$ssc_ratio, na.rm = TRUE)
        if (is.finite(.mp) && .mp >= 20 && is.finite(.mr) && .mr >= 2) {
            log_msg(
                "WARNING a median ",
                signif(.mp, 3),
                "% of CD45+ cells match no definition, ",
                "and their side scatter is ",
                signif(.mr, 2),
                "x the labelled cells' (unlabelled_cells.csv): granulocytes, ",
                "most likely. They stay in the CD45+ denominator; consider a ",
                "granulocyte definition (SSC-A above, CD16 where present)"
            )
        }
    }
    invisible(NULL)
}

# Definitions that match the same cells.
#
# See assign_single_labels(): a pair with a declared common ancestor is two
# subsets of one lineage cutting across each other (cross_cut); a pair
# without one is two lineages claiming the same cells (competing), labelled
# by --overlap-label.
report_overlaps <- function(opt, smap, pops) {
    overlaps <- do.call(
        rbind,
        lapply(names(pops), function(s) {
            o <- pops[[s]]$scored$overlaps
            if (is.null(o) || !nrow(o)) {
                return(NULL)
            }
            cbind(sample_id = s, o, stringsAsFactors = FALSE)
        })
    )
    if (!is.null(overlaps) && nrow(overlaps)) {
        write.csv(
            overlaps,
            out_file(opt$outdir, "definition_overlaps.csv"),
            row.names = FALSE
        )
        .ovs <- overlaps[
            !overlaps$sample_id %in% declared_controls(smap),
            ,
            drop = FALSE
        ]
        .agg <- if (nrow(.ovs)) {
            stats::aggregate(
                pct_of_parent ~ definition_a + definition_b + kind,
                data = .ovs,
                FUN = stats::median
            )
        } else {
            .ovs
        }
        .agg <- .agg[.agg$pct_of_parent >= 1, , drop = FALSE]
        .cmp <- .agg[.agg$kind == "competing", , drop = FALSE]
        .cut <- .agg[.agg$kind == "cross_cut", , drop = FALSE]
        if (nrow(.cmp)) {
            log_msg(
                "WARNING ",
                nrow(.cmp),
                " pair(s) of definitions with no declared population ",
                "contained in both match the same cells (median share of ",
                "CD45+ >= 1%; ",
                "definition_overlaps.csv): two lineages claim those cells. ",
                if (isTRUE(opt$ambiguous_label)) {
                    "They are labelled 'Several definitions' (--ambiguous-label)."
                } else if (identical(opt$overlap_label, "conditions")) {
                    "Each takes the definition with more conditions (--overlap-label conditions)."
                } else {
                    "They are labelled 'Several definitions' (overlap_resolution.csv)."
                },
                " A definition probably lacks a condition; if the two are ",
                "subsets of one lineage, declare that lineage, or name one in ",
                "the other's cuts_across:, and they are treated as ",
                "cross-cutting subsets:"
            )
            for (r in seq_len(nrow(.cmp))) {
                log_msg(
                    "    ",
                    .cmp$definition_a[r],
                    " & ",
                    .cmp$definition_b[r],
                    ": median ",
                    signif(.cmp$pct_of_parent[r], 3),
                    "% of CD45+"
                )
            }
        }
        if (nrow(.cut)) {
            log_msg(
                "NOTE ",
                nrow(.cut),
                " pair(s) of subsets of one lineage cut across each other ",
                "(median share of CD45+ >= 1%; definition_overlaps.csv, kind ",
                "cross_cut). ",
                if (isTRUE(opt$ambiguous_label)) {
                    "Their shared cells are labelled 'Several definitions' (--ambiguous-label). "
                } else {
                    "Their shared cells take the definition with more conditions. "
                },
                "Give a subset `label: false` to keep it out of the single ",
                "label: ",
                paste0(
                    .cut$definition_a,
                    " & ",
                    .cut$definition_b,
                    " (",
                    signif(.cut$pct_of_parent, 3),
                    "%)",
                    collapse = "; "
                )
            )
        }
    }
    .ovr <- do.call(
        rbind,
        lapply(names(pops), function(s) {
            o <- pops[[s]]$scored$overlap_resolution
            if (is.null(o) || !nrow(o)) {
                return(NULL)
            }
            cbind(sample_id = s, o, stringsAsFactors = FALSE)
        })
    )
    if (!is.null(.ovr) && nrow(.ovr)) {
        write.csv(
            .ovr,
            out_file(opt$outdir, "overlap_resolution.csv"),
            row.names = FALSE
        )
    }
    overlaps
}

# Writes the cell labels and the gating figure, and releases the controls.
finish_scoring <- function(
    opt,
    fmo_map,
    reads,
    gates,
    transforms,
    ctrl_by_panel,
    pops,
    qc_recon
) {
    if (isTRUE(opt$export_cell_labels)) {
        tryCatch(
            {
                .n <- write_cell_labels(
                    pops,
                    gates,
                    reads,
                    out_file(opt$outdir, "cell_labels.csv.gz")
                )
                log_msg(
                    "wrote cell_labels.csv.gz (",
                    .n,
                    " CD45+ events: file_event, exclusive ",
                    "label and one 0/1 column per population)"
                )
            },
            error = function(e) {
                log_msg(
                    "  WARNING cell labels not written: ",
                    conditionMessage(e)
                )
            }
        )
    }

    # The controls held back above are released now that every sample that could
    # reference them has been scored.
    if (!isTRUE(opt$keep_exprs)) {
        for (.cs in c(unlist(ctrl_by_panel), unique(fmo_map$sample_id))) {
            if (!is.null(.cs) && !is.null(reads[[.cs]])) {
                reads[[.cs]]$exprs <- NULL
            }
        }
    }
    .tr_lab <- unique(vapply(
        transforms,
        function(t) t$label %||% "transformed intensity",
        ""
    ))
    fig_gating_qc(
        qc_recon,
        out_file(opt$outdir, "gating_qc.png"),
        x_label = if (length(.tr_lab) == 1L) {
            .tr_lab
        } else {
            "transformed intensity"
        }
    )
    reads
}

# Writes the cuts and cofactors of this run as a config.
#
# Every sample's cut summarised per marker, not the first sample's cut: a
# value under thresholds: would fix that cut for every sample next run.
write_derived_config <- function(opt, spec, blocks, cofactors, pops) {
    .d <- do.call(
        rbind,
        lapply(names(pops), function(s) {
            do.call(
                rbind,
                lapply(names(pops[[s]]$details), function(m) {
                    d <- pops[[s]]$details[[m]]
                    data.frame(
                        marker = m,
                        threshold = d$threshold,
                        source = d$source,
                        needs_review = isTRUE(d$needs_review),
                        stringsAsFactors = FALSE
                    )
                })
            )
        })
    )
    derived <- if (is.null(.d)) {
        list()
    } else {
        lapply(split(.d, .d$marker), function(x) {
            t <- x$threshold[is.finite(x$threshold)]
            list(
                median = if (length(t)) {
                    round(stats::median(t), 4)
                } else {
                    NA_real_
                },
                range = if (length(t)) round(range(t), 4) else NA_real_,
                n_samples = nrow(x),
                sources = as.list(table(x$source)),
                n_needs_review = sum(x$needs_review)
            )
        })
    }
    write_config(
        opt$write_config,
        derived,
        cofactors,
        spec,
        blocks,
        colors = fcs_colors(),
        transform_method = opt$transform %||% "arcsinh"
    )
    invisible(NULL)
}

# How the frequencies change without the unstable intervals.
#
# Effect of leaving out the flagged intervals. Computed only while the events
# are present: with --drop-unstable-events they are already removed, and after
# --peacoqc the flags no longer match the remaining events.
report_unstable_impact <- function(opt, spec, acq_qc, gates, pops) {
    if (
        !is.null(acq_qc) &&
            !is.null(acq_qc$flagged) &&
            !isTRUE(opt$drop_unstable_events) &&
            !isTRUE(opt$peacoqc)
    ) {
        .imp <- list()
        for (s in names(acq_qc$flagged)) {
            fl <- acq_qc$flagged[[s]]
            P <- pops[[s]]
            g <- gates[[s]]
            if (is.null(P$tmat) || is.null(g) || is.null(fl)) {
                next
            }
            if (length(fl) != nrow(P$tmat) || !any(fl)) {
                next
            }
            d <- tryCatch(
                frequency_delta_if_cleaned(
                    P$tmat,
                    P$thresholds,
                    g$masks$cd45_pos,
                    spec,
                    !fl,
                    scoped = P$scoped
                ),
                error = function(e) NULL
            )
            if (is.null(d)) {
                next
            }
            d$sample_id <- s
            .imp[[length(.imp) + 1L]] <- d
        }
        if (length(.imp)) {
            .imp <- do.call(rbind, .imp)
            write.csv(
                .imp,
                out_file(opt$outdir, "acquisition_qc_impact.csv"),
                row.names = FALSE
            )
            .worst <- max(abs(.imp$pct_delta_if_cleaned), na.rm = TRUE)
            log_msg(
                "wrote acquisition_qc_impact.csv (largest movement if the ",
                "flagged intervals were excluded: ",
                round(.worst, 3),
                " percentage points). Compare against that population's ",
                "u_pct_points before deciding the file needs re-acquiring"
            )
        }
    }
    invisible(NULL)
}

# The counts, written before the first forked step.
write_partial_tables <- function(opt, fpr, gates, verdicts, pops) {
    try(
        {
            utils::write.csv(
                do.call(rbind, lapply(gates, `[[`, "counts")),
                out_file(opt$outdir, "gate_counts.partial.csv"),
                row.names = FALSE
            )
            utils::write.csv(
                core_frequencies(pops, gates, fpr, verdicts, opt),
                out_file(opt$outdir, "population_frequencies.partial.csv"),
                row.names = FALSE
            )
            log_msg(
                "wrote gate_counts.partial.csv and ",
                "population_frequencies.partial.csv (counts and percentages; ",
                "replaced at STEP 7 by the full tables)"
            )
        },
        silent = TRUE
    )
    invisible(NULL)
}

# The uncertainty of the cuts and the detection limits.
#
# Computed directly after scoring, because the transformed matrices and the
# parent masks are available there. It changes no threshold, frequency or
# p-value. run_gate_uncertainty() saves .Random.seed and restores it, because
# the selection of cells in step 6 uses the same stream.
estimate_uncertainty <- function(opt, spec, fpr, gates, verdicts, pops) {
    unc <- NULL
    if (!isTRUE(opt$no_uncertainty)) {
        log_step("STEP 4b - gate placement uncertainty")
        .u_t0 <- Sys.time()
        unc <- tryCatch(
            run_gate_uncertainty(
                pops,
                gates,
                verdicts,
                fpr$assignment,
                spec,
                B = opt$uncertainty_boot %||% 100L,
                seed = opt$seed %||% 42L,
                max_events = opt$uncertainty_max_events %||% 20000L,
                lod_events = opt$lod_events %||% 20L,
                cores = n_cores(opt$threads),
                loq_events = opt$loq_events %||% 50L
            ),
            error = function(e) {
                log_msg(
                    "  WARNING uncertainty analysis failed: ",
                    conditionMessage(e),
                    ", every other output is unaffected"
                )
                NULL
            }
        )
        if (!is.null(unc) && !is.null(unc$thresholds)) {
            write.csv(
                unc$thresholds,
                out_file(opt$outdir, "threshold_uncertainty.csv"),
                row.names = FALSE
            )
            ut <- unc$thresholds
            log_msg(
                "wrote threshold_uncertainty.csv (",
                nrow(ut),
                " threshold(s), ",
                round(as.numeric(difftime(Sys.time(), .u_t0, units = "secs"))),
                "s)"
            )
            # A threshold whose bootstrap rarely finds the valley is unresolved
            # and is named in the log. The limit is 80% of the resamples. In the
            # open data, 1,894 of 2,145 cuts at a density minimum were found in
            # every resample and 2,051 (96%) in at least 80%; the other 94 were
            # spread evenly between 0 and 80%. population_unstable_cuts() and
            # the note per population use the same limit.
            shaky <- ut[
                is.finite(ut$bootstrap_valley_rate) &
                    ut$bootstrap_valley_rate < 0.8,
                ,
                drop = FALSE
            ]
            if (nrow(shaky)) {
                log_msg(
                    "  NOTE ",
                    nrow(shaky),
                    " threshold(s) were found in fewer than 80% of resamples, ",
                    "so the cut is barely determined by the data. Worst: ",
                    paste(
                        utils::head(
                            paste0(
                                shaky$sample_id[order(
                                    shaky$bootstrap_valley_rate
                                )],
                                "/",
                                shaky$marker[order(shaky$bootstrap_valley_rate)]
                            ),
                            4L
                        ),
                        collapse = ", "
                    )
                )
            }
        }
        if (!is.null(unc) && !is.null(unc$budget)) {
            write.csv(
                unc$budget,
                out_file(opt$outdir, "uncertainty_budget.csv"),
                row.names = FALSE
            )
            bb <- stats::aggregate(u_pct_points ~ term, unc$budget, median)
            bb <- bb[order(-bb$u_pct_points), , drop = FALSE]
            log_msg(
                "wrote uncertainty_budget.csv (largest median contribution: ",
                bb$term[1],
                ", ",
                round(bb$u_pct_points[1], 3),
                " percentage points)"
            )
        }
        # Counting is not a gate term and is not part of the budget above. It is
        # reported here and in the frequency table, because a population can
        # have a well-placed cut and too few events.
        if (
            !is.null(unc) &&
                !is.null(unc$frequencies) &&
                "detection" %in% names(unc$frequencies)
        ) {
            .df <- qc_pass_rows(unc$frequencies)
            if (!is.null(.df) && nrow(.df)) {
                .nq <- sum(
                    .df$detection %in% c("below LOD", "detected, below LOQ")
                )
                if (.nq) {
                    log_msg(
                        "NOTE ",
                        .nq,
                        " of ",
                        nrow(.df),
                        " population-sample values rest on fewer than ",
                        opt$loq_events %||% 50L,
                        " events and are not quantifiable at this acquisition ",
                        "depth (",
                        sum(.df$detection == "below LOD"),
                        " below the limit of detection). See the detection ",
                        "column of population_frequencies.csv; raising ",
                        "--max-events-per-file lowers the limit, changing the ",
                        "gating does not"
                    )
                }
            }
        }
    }
    unc
}

# The attributes of the subjects.
load_patients <- function(opt, cfg, sheet) {
    patients <- NULL
    if (!is.null(sheet)) {
        patients <- sheet$patients
        if (!is.null(patients)) {
            log_step("STEP 5 - patient metadata")
            write.csv(
                patients,
                out_file(opt$outdir, "patient_metadata_english.csv"),
                row.names = FALSE,
                na = ""
            )
            log_msg(
                "wrote patient_metadata_english.csv (from the sample sheet)"
            )
        }
    } else if (!is.null(opt$patient_table)) {
        log_step("STEP 5 - patient metadata")
        cm <- cfg$metadata$column_map %||% default_column_map()
        vm <- cfg$metadata$value_translations %||% default_value_map()
        refd <- if (!is.null(opt$reference_date)) {
            rr <- as.Date(opt$reference_date, format = "%Y-%m-%d")
            if (is.na(rr)) {
                stop(
                    "--reference-date must be YYYY-MM-DD, got: ",
                    opt$reference_date
                )
            }
            rr
        } else {
            Sys.Date()
        }
        log_msg(
            "  reference date for age derivation: ",
            format(refd),
            if (is.null(opt$reference_date)) {
                " (today - pass --reference-date for reproducible ages)"
            } else {
                ""
            }
        )
        patients <- load_patient_table(
            opt$patient_table,
            cm,
            vm,
            reference_date = refd
        )
        write.csv(
            patients,
            out_file(opt$outdir, "patient_metadata_english.csv"),
            row.names = FALSE,
            na = ""
        )
        log_msg("wrote patient_metadata_english.csv")
    }
    patients
}
