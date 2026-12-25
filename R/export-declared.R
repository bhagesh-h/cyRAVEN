# The declared populations of one sample as a Gating-ML 2.0 document
#
# Written are all gates through which the populations of a sample were counted,
# with the cuts of that sample: the scatter, singlet, live and CD45 gates of
# apply_gate_hierarchy(), then each declared population with CD45+ as its
# parent. The forms are those of Gating-ML 2.0 (Spidlen et al. 2015, Cytometry A
# 87:683):
# * scatter gate: RectangleGate on FSC-A and SSC-A in linear units, the powers
#   of ten of the bounds on log10(x).
# * mass cytometry: both gates as RectangleGates on the ion counts of DNA,
#   140Ce, event length and the Gaussian parameters.
# * singlet gate: RectangleGate on the ratio FSC-H / FSC-A, a new dimension
#   through Gating-ML's fratio (A = 1, B = C = 0).
# * live, CD45: RectangleGates with one dimension on the analysis scale.
# * a population: a RectangleGate with every one-marker condition (above: a
#   minimum; below: a maximum; intermediate and bright: the band and the bound
#   above it), then one PolygonGate per pair: condition, one EllipsoidGate per
#   contour: condition, then the any_of group as a BooleanGate `or` of one
#   RectangleGate per member. Each step has the one before as its parent, the
#   first has CD45+, and the last carries the id of the population.
#
# The populations are written directly under CD45+ and not under their declared
# parent. resolve_parent_chains() has already merged the conditions of a parent
# into its children, and the markers of a child carry the cut derived within the
# parent (population_cuts()), so the chain is the test that score_populations()
# applies.
#
# A pair: cut is a straight line on the analysis scale (pair_line()), which is
# the Gating-ML scale times a constant per marker (gating_ml_scale()), so it is
# a straight line there too. Gating-ML has no half-plane; the side of the line
# is written as a half-plane clipped to a square far beyond the data.
#
# A contour: gate is the set (x - mu)' Sigma^-1 (x - mu) <= d2_cut on the
# analysis scale, which is Gating-ML's EllipsoidGate (mean, covarianceMatrix,
# distanceSquare). With X = x / u per marker the mean is mu / u and the matrix
# Sigma_ij / (u_i u_j); the distance does not change. The matrix is the scale
# matrix of the t cluster and not its covariance, as in openCyto.
#
# Not written are the steps that remove events before the gates: saturated
# events, PeacoQC, --drop-unstable-events and the --max-events-per-file
# subsample. They are no regions in the measurement space. Applied to the whole
# file, the counts of the document therefore differ from the run by these
# events. --keep-margin-events sets values above the declared range to that
# range before compensation, which changes the compensated values of the event
# in every channel, so some events above the range can fall on the other side of
# a cut (up to 122 of the CD45+ events of a sample in one cohort).
#
# Checked with flowCore's Gating-ML classes on every sample of two cohorts: with
# the default handling of saturated events, every event the run kept was
# assigned as in the run. Gating-ML includes a minimum and excludes a maximum,
# cyRAVEN excludes both; this matters only for an event that lies on a cut.

#' Write one sample's declared populations as Gating-ML 2.0
#'
#' See the header of `R/export-declared.R` for what is written and how.
#'
#' @param sample_id the sample, recorded in the document.
#' @param gate the sample's [apply_gate_hierarchy()] result.
#' @param pop the sample's population record: `thresholds`, `hi_thresholds`,
#'   `scoped`, `pairs`, `contours` and `scored` (its `masks` name the
#'   populations scored).
#' @param spec the resolved specification ([resolve_population_parents()]).
#' @param path destination `.xml`.
#' @param transform the transform the run used.
#' @param technical_map for mass cytometry, named character vector: the measure
#'   (`dna`, `bead`, `event_length`, ...) to the file's `$PnN`.
#' @param scatter_map named character vector, scatter channel (`FSC-A`,
#'   `FSC-H`, `SSC-A`) to the file's `$PnN`.
#' @param cd45_name the CD45 marker the run gated on.
#' @inheritParams write_gating_ml
#' @return `path` invisibly, or NULL when the transform has no Gating-ML form.
#' @examples
#' set.seed(1)
#' x <- example_cohort(n_donors = 2)
#' file <- tempfile(fileext = ".xml")
#' write_declared_gating_ml(
#'     "S01",
#'     x$gates$S01,
#'     x$pops$S01,
#'     x$spec,
#'     file,
#'     x$transform,
#'     channel_map = x$reads$S01$channel_names
#' )
#' grep("Gate gating:id", readLines(file), value = TRUE)
#' @export
write_declared_gating_ml <- function(
    sample_id,
    gate,
    pop,
    spec,
    path,
    transform,
    scatter_map = NULL,
    channel_map = NULL,
    cd45_name = "CD45",
    compensation_ref = c("FCS", "uncompensated", "supplied"),
    spillover = NULL,
    M = 4.5,
    technical_map = NULL
) {
    compensation_ref <- match.arg(compensation_ref)
    ctx <- gating_ml_context(
        transform,
        channel_map,
        compensation_ref,
        spillover,
        M
    )
    identity_scale <- identical(transform$method, "none")
    if (is.null(ctx$gml) && !identity_scale) {
        log_msg(
            "  WARNING declared gates not written for ",
            sample_id,
            ": the ",
            transform$label %||% transform$method,
            " scale has no Gating-ML form"
        )
        return(invisible(NULL))
    }
    num <- function(x) ctx$num(x, 15)
    # A marker's analysis value is its Gating-ML value times `unit`.
    unit <- function(m) if (identity_scale) 1 else ctx$gml(m)$unit
    scat <- function(k) xml_escape(unname(scatter_map[k]) %||% k)
    is_scatter <- function(m) {
        m %in%
            c(
                "FSC-A",
                "FSC-H",
                "SSC-A",
                "SSC-H",
                "FSC-W",
                "SSC-W",
                names(scatter_map)
            )
    }
    fcs_dim <- function(name) {
        paste0('      <data-type:fcs-dimension data-type:name="', name, '"/>')
    }
    # One dimension of a RectangleGate: a marker on the analysis scale, or a
    # scatter channel in linear units (its analysis scale is log10).
    rect_dim <- function(m, lo = NA_real_, hi = NA_real_) {
        if (is_scatter(m)) {
            open <- '    <gating:dimension gating:compensation-ref="uncompensated"'
            name <- scat(m)
            f <- function(v) 10^v
        } else {
            open <- sub(
                ">$",
                "",
                ctx$dim_open(m, transformed = !identity_scale)
            )
            name <- ctx$chan(m)
            u <- unit(m)
            f <- function(v) v / u
        }
        c(
            paste0(
                open,
                if (is.finite(lo)) {
                    paste0(' gating:min="', num(f(lo)), '"')
                } else {
                    ""
                },
                if (is.finite(hi)) {
                    paste0(' gating:max="', num(f(hi)), '"')
                } else {
                    ""
                },
                '>'
            ),
            fcs_dim(name),
            '    </gating:dimension>'
        )
    }
    gate_open <- function(type, id, parent) {
        paste0(
            '  <gating:',
            type,
            ' gating:id="',
            xml_escape(id),
            '"',
            if (!is.null(parent)) {
                paste0(' gating:parent_id="', xml_escape(parent), '"')
            } else {
                ""
            },
            '>'
        )
    }
    rect_gate <- function(id, parent, dims) {
        c(
            gate_open("RectangleGate", id, parent),
            unlist(dims),
            '  </gating:RectangleGate>'
        )
    }
    bounds <- function(dir, t, h) {
        switch(
            dir,
            above = c(t, NA),
            below = c(NA, t),
            intermediate = c(t, h),
            bright = c(h, NA),
            stop("unknown direction '", dir, "'")
        )
    }

    markers_used <- character(0)
    body <- character(0)

    # ---- the gates every population sits under -------------------------------
    sg <- gate$scatter_gate
    parent <- NULL
    # Mass cytometry: every step is a cut on a channel's ion counts.
    if (identical(sg$platform, "mass")) {
        for (g in list(
            list("leukocytes", sg$limits),
            list("single_cells", gate$singlet$limits)
        )) {
            if (!is.null(g[[2]])) {
                body <- c(
                    body,
                    rect_gate(
                        g[[1]],
                        parent,
                        lapply(seq_len(nrow(g[[2]])), function(i) {
                            l <- g[[2]][i, ]
                            c(
                                paste0(
                                    '    <gating:dimension ',
                                    'gating:compensation-ref="uncompensated"',
                                    if (is.finite(l$lo)) {
                                        paste0(' gating:min="', num(l$lo), '"')
                                    } else {
                                        ""
                                    },
                                    if (is.finite(l$hi)) {
                                        paste0(' gating:max="', num(l$hi), '"')
                                    } else {
                                        ""
                                    },
                                    '>'
                                ),
                                fcs_dim(xml_escape(unname(technical_map[
                                    l$measure
                                ]))),
                                '    </gating:dimension>'
                            )
                        })
                    )
                )
                parent <- g[[1]]
            }
        }
    } else if (
        !is.null(sg) &&
            all(is.finite(c(sg$fsc_lo, sg$fsc_hi, sg$ssc_lo, sg$ssc_hi)))
    ) {
        body <- c(
            body,
            rect_gate(
                "leukocytes",
                NULL,
                list(
                    rect_dim("FSC-A", sg$fsc_lo, sg$fsc_hi),
                    rect_dim("SSC-A", sg$ssc_lo, sg$ssc_hi)
                )
            )
        )
        parent <- "leukocytes"
    }
    sb <- gate$singlet
    ratio <- character(0)
    if (!is.null(sb) && !isTRUE(sb$skipped) && is.finite(sb$lo %||% NA_real_)) {
        ratio <- c(
            '  <transforms:transformation transforms:id="R_FSC_H_over_A">',
            '    <transforms:fratio transforms:A="1" transforms:B="0" transforms:C="0">',
            fcs_dim(scat("FSC-H")),
            fcs_dim(scat("FSC-A")),
            '    </transforms:fratio>',
            '  </transforms:transformation>'
        )
        body <- c(
            body,
            gate_open("RectangleGate", "single_cells", parent),
            paste0(
                '    <gating:dimension ',
                'gating:compensation-ref="uncompensated" gating:min="',
                num(sb$lo),
                '">'
            ),
            '      <data-type:new-dimension data-type:transformation-ref="R_FSC_H_over_A"/>',
            '    </gating:dimension>',
            '  </gating:RectangleGate>'
        )
        parent <- "single_cells"
    }
    vmk <- gate$viability_marker
    if (
        !is.null(vmk) &&
            !is.na(vmk) &&
            is.finite(gate$viability_threshold %||% NA_real_)
    ) {
        # dead cells are the bright side unless the dye marks the living
        lohi <- if ((gate$viability_sign %||% 1) < 0) {
            c(gate$viability_threshold, NA)
        } else {
            c(NA, gate$viability_threshold)
        }
        body <- c(
            body,
            rect_gate(
                "live_cells",
                parent,
                list(rect_dim(vmk, lohi[1], lohi[2]))
            )
        )
        markers_used <- c(markers_used, vmk)
        parent <- "live_cells"
    }
    if (is.finite(gate$cd45_threshold %||% NA_real_)) {
        cd45 <- cd45_name
        or <- gate$cd45_or
        if (is.null(or)) {
            body <- c(
                body,
                rect_gate(
                    "cd45_pos",
                    parent,
                    list(rect_dim(cd45, gate$cd45_threshold))
                )
            )
        } else {
            # mass: CD45 above its cut OR the granulocyte marker above the
            # background limit (MDIPA: granulocytes are CD45lo CD66b+), as the
            # any_of groups below
            refs <- c("cd45_pos_or1", "cd45_pos_or2")
            body <- c(
                body,
                rect_gate(
                    refs[1],
                    NULL,
                    list(rect_dim(cd45, gate$cd45_threshold))
                ),
                rect_gate(
                    refs[2],
                    NULL,
                    list(rect_dim(or$marker, or$threshold))
                ),
                gate_open("BooleanGate", "cd45_pos", parent),
                '    <gating:or>',
                paste0('      <gating:gateReference gating:ref="', refs, '"/>'),
                '    </gating:or>',
                '  </gating:BooleanGate>'
            )
            markers_used <- c(markers_used, or$marker)
        }
        markers_used <- c(markers_used, cd45)
        parent <- "cd45_pos"
    }
    root <- parent

    # ---- the populations -----------------------------------------------------
    pops <- names(pop$scored$masks %||% list())
    pairs <- attr(spec, "pairs") %||% list()
    avail <- colnames(pop$tmat) %||%
        unique(c(names(pop$thresholds), names(scatter_map)))
    written <- character(0)
    skipped <- character(0)
    for (i in seq_along(pops)) {
        nm <- pops[i]
        req <- spec[[nm]]
        pc <- population_cuts(
            nm,
            spec,
            pop$thresholds,
            pop$hi_thresholds,
            pop$scoped
        )
        tv <- function(k) {
            suppressWarnings(as.numeric(pc$thr[[k]] %||% NA_real_))
        }
        hv <- function(k) suppressWarnings(as.numeric(pc$hi[[k]] %||% NA_real_))
        base <- sprintf("pop%02d_%s", i, ctx$safe_id(nm))
        steps <- list()
        simple <- setdiff(names(req), "any_of")
        one <- simple[!is_derived_key(simple)]
        if (length(one)) {
            steps[[length(steps) + 1L]] <- list(
                type = "rect",
                dims = lapply(one, function(k) {
                    b <- bounds(as.character(req[[k]]), tv(k), hv(k))
                    rect_dim(k, b[1], b[2])
                })
            )
        }
        for (k in simple[is_pair_key(simple)]) {
            pp <- pop$pairs[[k]]
            mk <- pairs[[k]]$markers
            t <- tv(k)
            if (
                is.null(pp) ||
                    is.null(mk) ||
                    !is.finite(t) ||
                    any(is_scatter(mk))
            ) {
                steps <- NULL
                break
            }
            steps[[length(steps) + 1L]] <- list(
                type = "pair",
                markers = mk,
                poly = pair_half_plane(
                    pair_line(pp, t),
                    as.character(req[[k]]),
                    unit(mk[1]),
                    unit(mk[2])
                )
            )
        }
        for (k in if (is.null(steps)) {
            character(0)
        } else {
            simple[is_contour_key(simple)]
        }) {
            cf <- pop$contours[[k]]
            mk <- (attr(spec, "contours") %||% list())[[k]]$markers
            if (!isTRUE(cf$ok) || is.null(mk) || any(is_scatter(mk))) {
                steps <- NULL
                break
            }
            uu <- c(unit(mk[1]), unit(mk[2]))
            steps[[length(steps) + 1L]] <- list(
                type = "ellipse",
                markers = mk,
                mean = cf$mu / uu,
                cov = cf$sigma / outer(uu, uu),
                d2 = cf$d2_cut
            )
        }
        if (is.null(steps)) {
            skipped <- c(skipped, nm)
            next
        }
        if (!is.null(req[["any_of"]])) {
            # at the cuts of the population that declared it, as
            # score_populations() does
            ao <- attr(spec, "any_of_owner")[[nm]] %||% nm
            ta <- if (identical(ao, nm)) {
                pc$thr
            } else {
                population_cuts(
                    ao,
                    spec,
                    pop$thresholds,
                    pop$hi_thresholds,
                    pop$scoped
                )$thr
            }
            tv_any <- function(k) {
                suppressWarnings(as.numeric(ta[[k]] %||% NA_real_))
            }
            members <- usable_any_of(req[["any_of"]], avail, ta)$members
            steps[[length(steps) + 1L]] <- list(
                type = "any",
                members = lapply(names(members), function(k) {
                    v <- members[[k]]
                    conds <- if (is.list(v)) v else stats::setNames(list(v), k)
                    lapply(names(conds), function(m) {
                        b <- bounds(
                            as.character(conds[[m]]),
                            tv_any(m),
                            NA_real_
                        )
                        rect_dim(m, b[1], b[2])
                    })
                })
            )
        }
        markers_used <- c(
            markers_used,
            expand_pair_markers(simple, spec),
            any_of_markers(req[["any_of"]])
        )
        body <- c(body, paste0('  <!-- ', xml_comment_text(nm), ' -->'))
        prev <- root
        for (j in seq_along(steps)) {
            st <- steps[[j]]
            id <- if (j == length(steps)) base else paste0(base, "_", j)
            if (identical(st$type, "rect")) {
                body <- c(body, rect_gate(id, prev, st$dims))
            } else if (identical(st$type, "pair")) {
                body <- c(
                    body,
                    gate_open("PolygonGate", id, prev),
                    ctx$dim_open(st$markers[1], transformed = !identity_scale),
                    fcs_dim(ctx$chan(st$markers[1])),
                    '    </gating:dimension>',
                    ctx$dim_open(st$markers[2], transformed = !identity_scale),
                    fcs_dim(ctx$chan(st$markers[2])),
                    '    </gating:dimension>'
                )
                for (r in seq_len(nrow(st$poly))) {
                    body <- c(
                        body,
                        '    <gating:vertex>',
                        paste0(
                            '      <gating:coordinate data-type:value="',
                            num(st$poly[r, 1]),
                            '"/>'
                        ),
                        paste0(
                            '      <gating:coordinate data-type:value="',
                            num(st$poly[r, 2]),
                            '"/>'
                        ),
                        '    </gating:vertex>'
                    )
                }
                body <- c(body, '  </gating:PolygonGate>')
            } else if (identical(st$type, "ellipse")) {
                body <- c(
                    body,
                    gate_open("EllipsoidGate", id, prev),
                    ctx$dim_open(st$markers[1], transformed = !identity_scale),
                    fcs_dim(ctx$chan(st$markers[1])),
                    '    </gating:dimension>',
                    ctx$dim_open(st$markers[2], transformed = !identity_scale),
                    fcs_dim(ctx$chan(st$markers[2])),
                    '    </gating:dimension>',
                    '    <gating:mean>',
                    paste0(
                        '      <gating:coordinate data-type:value="',
                        num(st$mean),
                        '"/>'
                    ),
                    '    </gating:mean>',
                    '    <gating:covarianceMatrix>'
                )
                for (r in 1:2) {
                    body <- c(
                        body,
                        '      <gating:row>',
                        paste0(
                            '        <gating:entry data-type:value="',
                            num(st$cov[r, ]),
                            '"/>'
                        ),
                        '      </gating:row>'
                    )
                }
                body <- c(
                    body,
                    '    </gating:covarianceMatrix>',
                    paste0(
                        '    <gating:distanceSquare data-type:value="',
                        num(st$d2),
                        '"/>'
                    ),
                    '  </gating:EllipsoidGate>'
                )
            } else if (length(st$members) == 1L) {
                body <- c(body, rect_gate(id, prev, st$members[[1]]))
            } else {
                refs <- paste0(id, "_or", seq_along(st$members))
                for (r in seq_along(refs)) {
                    body <- c(body, rect_gate(refs[r], NULL, st$members[[r]]))
                }
                body <- c(
                    body,
                    gate_open("BooleanGate", id, prev),
                    '    <gating:or>',
                    paste0(
                        '      <gating:gateReference gating:ref="',
                        xml_escape(refs),
                        '"/>'
                    ),
                    '    </gating:or>',
                    '  </gating:BooleanGate>'
                )
            }
            prev <- id
        }
        written <- c(written, nm)
    }

    L <- ctx$open(paste0(
        '  <!-- written by cyRAVEN ',
        as.character(utils::packageVersion("cyRAVEN")),
        ' for sample ',
        xml_comment_text(sample_id),
        ': the gates its declared populations were counted through, with its ',
        'own cuts. Events removed before gating (margin events, PeacoQC, ',
        'subsampling) are not gates and are not stated here. -->'
    ))
    if (!identity_scale) {
        L <- c(
            L,
            ctx$transforms(setdiff(
                unique(markers_used[!is.na(markers_used)]),
                names(scatter_map)
            ))
        )
    }
    L <- c(L, ratio, ctx$spectrum(), body, '</gating:Gating-ML>')
    writeLines(L, path)
    if (length(skipped)) {
        log_msg(
            "  NOTE ",
            basename(path),
            ": not written, a pair: line without a finite cut, ",
            "a contour: without a fit, or either on a scatter channel: ",
            paste(skipped, collapse = ", ")
        )
    }
    invisible(path)
}

#' The side of a pair line as a polygon in Gating-ML coordinates
#'
#' The line a x + b y = c on the analysis scale ([pair_line()]) is, in Gating-ML
#' coordinates X = x / ux and Y = y / uy, the line a ux X + b uy Y = c. The side
#' kept (`above`: a x + b y > c) is clipped to a square of half-width `big`
#' around the origin, far beyond any transformed value, by one
#' Sutherland-Hodgman pass.
#' @param ln the [pair_line()] result.
#' @param direction "above" or "below".
#' @param ux,uy the two markers' units ([gating_ml_scale()]).
#' @param big half-width of the square.
#' @return two-column matrix of vertices, in order.
#' @keywords internal
pair_half_plane <- function(ln, direction, ux, uy, big = 1e4) {
    a <- ln[["a"]] * ux
    b <- ln[["b"]] * uy
    cc <- ln[["c"]]
    s <- if (identical(direction, "above")) 1 else -1
    f <- function(p) s * (a * p[1] + b * p[2] - cc)
    box <- rbind(c(-big, -big), c(big, -big), c(big, big), c(-big, big))
    out <- NULL
    for (i in seq_len(4L)) {
        p <- box[i, ]
        q <- box[if (i == 4L) 1L else i + 1L, ]
        fp <- f(p)
        fq <- f(q)
        if (fp >= 0) {
            out <- rbind(out, p)
        }
        if ((fp >= 0) != (fq >= 0)) {
            out <- rbind(out, p + (q - p) * fp / (fp - fq))
        }
    }
    unname(out)
}

#' Text safe inside an XML comment
#' @param x character.
#' @return `x` with "--" broken up, which a comment may not contain.
#' @keywords internal
xml_comment_text <- function(x) {
    x <- as.character(x)
    while (any(grepl("--", x, fixed = TRUE))) {
        x <- gsub("--", "- -", x, fixed = TRUE)
    }
    x
}
