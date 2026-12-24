# Writing a learned gate to a file
#
# cluster_gate_strategy_*.png shows where to draw a gate by hand. To sort on it
# or to apply it to many files a gate file is needed. Gating-ML 2.0 is the ISAC
# exchange format (Spidlen et al. 2015, Cytometry A 87:683), read by Cytobank,
# FlowRepository and, through an ACS archive, FlowJo.
#
# The gates are written on the analysis scale, where their edges are straight.
# The inverse hyperbolic sine and the logicle of Gating-ML 2.0 (section 6) are
# the transforms of cyRAVEN with other parameters: asinh(x / c) is fasinh(x; T,
# M, A = 0) times M ln 10 with T = c sinh(M ln 10), and flowCore's logicle is
# that of Gating-ML times M + A. Both were checked against flowCore's
# asinhtGml2() and logicletGml2(). The coordinates of the vertices are divided
# by these factors.
#
# `space = "linear"` is for software that does not read Gating-ML transforms. It
# writes the region in the units of the FCS file, where a straight edge becomes
# a curve. Each edge is therefore subdivided before the inversion.
#
# The XML is written directly, so flowWorkspace and CytoML are not needed.

#' Subdivide polygon edges and return them in linear units
#'
#' @param poly two-column matrix of vertices on the analysis scale
#' @param transform the transform object built by [make_transform()]
#' @param marker_x,marker_y marker names, needed for a per-marker transform
#' @param n_per_edge points inserted along each edge before inversion
#' @return two-column matrix of vertices in the units the FCS file stores
#' @examples
#' tr <- make_transform("arcsinh", cofactor = 150)
#' square <- cbind(c(1, 4, 4, 1), c(1, 1, 4, 4))
#' polygon_to_linear(square, tr, "CD3", "CD4", n_per_edge = 2)
#' @export
polygon_to_linear <- function(
    poly,
    transform,
    marker_x,
    marker_y,
    n_per_edge = 24L
) {
    poly <- as.matrix(poly)
    if (nrow(poly) < 3L) {
        return(NULL)
    }
    if (is.null(transform$inv)) {
        stop(
            "this transform has no inverse; cannot express the gate in linear ",
            "units",
            call. = FALSE
        )
    }
    n <- nrow(poly)
    k <- max(1L, as.integer(n_per_edge))
    t_seq <- seq(0, 1, length.out = k + 1L)[-(k + 1L)]
    xs <- numeric(0)
    ys <- numeric(0)
    for (i in seq_len(n)) {
        j <- if (i == n) 1L else i + 1L
        xs <- c(xs, poly[i, 1L] + t_seq * (poly[j, 1L] - poly[i, 1L]))
        ys <- c(ys, poly[i, 2L] + t_seq * (poly[j, 2L] - poly[i, 2L]))
    }
    cbind(transform$inv(xs, marker_x), transform$inv(ys, marker_y))
}

#' Escape text for inclusion in XML
#' @param x character vector
#' @return `x` with the five predefined entities replaced
#' @keywords internal
xml_escape <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    x <- gsub("\"", "&quot;", x, fixed = TRUE)
    gsub("'", "&apos;", x, fixed = TRUE)
}

#' Write learned gating strategies as a Gating-ML 2.0 document
#'
#' Each strategy is written as a chain of polygon gates, level *n* as the child
#' of level *n-1*, so that software applies them in order.
#'
#' Coordinates are on the analysis scale by default: one Gating-ML
#' transformation per marker (`fasinh` for arcsinh, `logicle` for logicle), with
#' each vertex in its units. `space = "linear"` writes the units stored in the
#' FCS file, with the edges subdivided before inversion.
#'
#' A gate drawn on data compensated with the file's own `$SPILLOVER` is declared
#' `compensation-ref="FCS"`, and a reader applies the same matrix. Data without
#' a matrix in the file are declared `uncompensated`. Data compensated with a
#' matrix from `--spillover` (`"supplied"`) carry it in the document as a
#' `spectrumMatrix`, and each compensated dimension refers to it (Gating-ML 2.0,
#' section 7). A dimension whose detector is not in the matrix is declared
#' `uncompensated`.
#'
#' flowCore 2.18 to 2.22 (up to Bioconductor 3.22) cannot apply an `"FCS"` gate
#' on R 4.2 or later and stops with "the condition has length > 1". The fix is
#' in flowCore 2.25, and the cyRAVEN image installs 2.18.0 with it
#' (`inst/scripts/patch_flowcore.R`). On the patched version flowUtils 1.63.0
#' counted the same events as cyRAVEN in all three cases.
#'
#' Gating-ML names a dimension of an FCS file by its `$PnN` (section 4.1), so
#' `channel_map` should map each marker to the files' `$PnN`
#' ([gating_ml_markers()]). Without it the marker names are written, which are
#' not column names of an FCS file. Under a `spectrumMatrix` a compensated
#' dimension is named by its fluorochrome (section 7.3), here the marker, with
#' `Comp-` in front where the name equals a detector name (section 7.2). A
#' detector without a marker is `Comp-` and its `$PnN`.
#'
#' @param polygons a polygons table from [explain_external_labels()] or
#'   [explain_unmatched_clusters()]
#' @param path destination `.xml`
#' @param transform the transform object the run used
#' @param id_col column naming the strategy each row belongs to
#' @param x_col,y_col columns holding the vertex coordinates
#' @param n_per_edge edge subdivision passed to [polygon_to_linear()], for
#'   `space = "linear"`
#' @param channel_map optional named character vector, marker symbol to the
#'   files' `$PnN`; required with `compensation_ref = "supplied"`
#' @param space "transformed" (default where the transform has a Gating-ML
#'   form) or "linear"
#' @param compensation_ref "FCS" (default), "uncompensated" or "supplied"; see
#'   above
#' @param spillover for `compensation_ref = "supplied"`, the spillover matrix
#'   the files were compensated with, the files' `$PnN` as its column names
#'   (see [gating_ml_spillover()])
#' @param M decades for the Gating-ML asinh parameters. Any positive value
#'   states the same transform; 4.5 matches the logicle default.
#' @return `path`, invisibly, or NULL when there was nothing to write
#' @examples
#' polygon <- data.frame(
#'     label = "CD4 T cells",
#'     depth = 1,
#'     vertex = 1:4,
#'     marker_x = "CD3",
#'     marker_y = "CD4",
#'     x_transformed = c(2, 6, 6, 2),
#'     y_transformed = c(2, 2, 6, 6)
#' )
#' tr <- make_transform("arcsinh", cofactor = 150)
#' file <- tempfile(fileext = ".xml")
#' write_gating_ml(polygon, file, tr)
#' readLines(file)[1:8]
#' @export
write_gating_ml <- function(
    polygons,
    path,
    transform,
    id_col = "label",
    x_col = "x_transformed",
    y_col = "y_transformed",
    n_per_edge = 24L,
    channel_map = NULL,
    space = c("transformed", "linear"),
    compensation_ref = c("FCS", "uncompensated", "supplied"),
    spillover = NULL,
    M = 4.5
) {
    space <- match.arg(space)
    compensation_ref <- match.arg(compensation_ref)
    ctx <- gating_ml_context(
        transform,
        channel_map,
        compensation_ref,
        spillover,
        M
    )
    gml <- if (identical(space, "transformed")) ctx$gml else NULL
    if (identical(space, "transformed") && is.null(gml)) {
        space <- "linear"
    }
    if (is.null(polygons) || !nrow(polygons)) {
        return(invisible(NULL))
    }
    need <- c(id_col, "depth", "marker_x", "marker_y", x_col, y_col)
    miss <- setdiff(need, names(polygons))
    if (length(miss)) {
        stop(
            "polygon table is missing: ",
            paste(miss, collapse = ", "),
            call. = FALSE
        )
    }

    L <- ctx$open(
        paste0(
            '  <!-- written by cyRAVEN ',
            as.character(utils::packageVersion("cyRAVEN")),
            if (identical(space, "transformed")) {
                paste0(
                    '. Coordinates are on the ',
                    xml_escape(transform$label %||% "analysis"),
                    ' scale the gates were fitted on, through the',
                    ' transformations declared below. -->'
                )
            } else {
                paste0(
                    '. Coordinates are in the linear units stored in the',
                    ' FCS file; polygon edges were subdivided before',
                    ' inversion from the ',
                    xml_escape(transform$label %||% "analysis"),
                    ' scale. -->'
                )
            }
        )
    )
    if (identical(space, "transformed")) {
        L <- c(
            L,
            ctx$transforms(unique(c(polygons$marker_x, polygons$marker_y)))
        )
    }
    L <- c(L, ctx$spectrum())
    dim_open <- function(m) {
        ctx$dim_open(m, transformed = identical(space, "transformed"))
    }
    num <- ctx$num
    chan <- ctx$chan
    safe_id <- ctx$safe_id

    n_gates <- 0L
    incomplete <- character(0)
    for (id in unique(polygons[[id_col]])) {
        d <- polygons[polygons[[id_col]] == id, , drop = FALSE]
        # A strategy is exported whole or not at all. Skipping one level would
        # leave the next parented on the level above it, a gate that selects a
        # different population on the instrument than the one scored here.
        lvls <- list()
        whole <- TRUE
        for (dp in sort(unique(d$depth))) {
            v <- d[d$depth == dp, , drop = FALSE]
            v <- v[order(v$vertex), , drop = FALSE]
            mx <- v$marker_x[1L]
            my <- v$marker_y[1L]
            lin <- if (identical(space, "transformed")) {
                px <- gml(mx)
                py <- gml(my)
                if (is.null(px) || is.null(py)) {
                    NULL
                } else {
                    cbind(v[[x_col]] / px$unit, v[[y_col]] / py$unit)
                }
            } else {
                tryCatch(
                    polygon_to_linear(
                        cbind(v[[x_col]], v[[y_col]]),
                        transform,
                        mx,
                        my,
                        n_per_edge
                    ),
                    error = function(e) NULL
                )
            }
            if (is.null(lin)) {
                whole <- FALSE
                break
            }
            lvls[[length(lvls) + 1L]] <- list(
                dp = dp,
                mx = mx,
                my = my,
                lin = lin
            )
        }
        if (!whole) {
            incomplete <- c(incomplete, as.character(id))
            next
        }
        prev <- NULL
        for (lv in lvls) {
            dp <- lv$dp
            mx <- lv$mx
            my <- lv$my
            lin <- lv$lin
            gid <- paste0(safe_id(id), "_L", dp)
            L <- c(
                L,
                paste0(
                    '  <gating:PolygonGate gating:id="',
                    xml_escape(gid),
                    '"',
                    if (!is.null(prev)) {
                        paste0(' gating:parent_id="', xml_escape(prev), '"')
                    } else {
                        ""
                    },
                    '>'
                ),
                dim_open(mx),
                paste0(
                    '      <data-type:fcs-dimension data-type:name="',
                    chan(mx),
                    '"/>'
                ),
                '    </gating:dimension>',
                dim_open(my),
                paste0(
                    '      <data-type:fcs-dimension data-type:name="',
                    chan(my),
                    '"/>'
                ),
                '    </gating:dimension>'
            )
            for (i in seq_len(nrow(lin))) {
                L <- c(
                    L,
                    '    <gating:vertex>',
                    paste0(
                        '      <gating:coordinate data-type:value="',
                        num(lin[i, 1L], 8),
                        '"/>'
                    ),
                    paste0(
                        '      <gating:coordinate data-type:value="',
                        num(lin[i, 2L], 8),
                        '"/>'
                    ),
                    '    </gating:vertex>'
                )
            }
            L <- c(L, '  </gating:PolygonGate>')
            prev <- gid
            n_gates <- n_gates + 1L
        }
    }
    if (length(incomplete)) {
        log_msg(
            "  WARNING ",
            basename(path),
            ": ",
            length(incomplete),
            " strategy/strategies not exported, a level could not be ",
            "expressed on the instrument's scale: ",
            paste(incomplete, collapse = ", ")
        )
    }
    if (!n_gates) {
        return(invisible(NULL))
    }
    L <- c(L, '</gating:Gating-ML>')
    writeLines(L, path)
    log_msg(
        "wrote ",
        basename(path),
        " (",
        n_gates,
        " polygon gate(s) in ",
        length(unique(polygons[[id_col]])) - length(incomplete),
        " strategy/strategies, Gating-ML 2.0)"
    )
    invisible(path)
}

#' The parts every Gating-ML document cyRAVEN writes shares
#'
#' Dimension naming, compensation references, the transformations and the
#' spectrum matrix, as documented in [write_gating_ml()]; one place, so a gate
#' file of learned polygons and one of declared populations name and scale a
#' dimension the same way.
#' @inheritParams write_gating_ml
#' @return a list of closures: `gml` (the transform's Gating-ML form, or NULL),
#'   `pnn`, `chan`, `comp_of`, `dim_open(m, transformed)`, `tid`, `num`,
#'   `safe_id`, `open(comment)` (the document's opening lines),
#'   `transforms(markers)`, `spectrum()`.
#' @keywords internal
gating_ml_context <- function(
    transform,
    channel_map = NULL,
    compensation_ref = "FCS",
    spillover = NULL,
    M = 4.5
) {
    if (
        identical(compensation_ref, "supplied") &&
            (is.null(spillover) || is.null(channel_map))
    ) {
        stop(
            "compensation_ref = \"supplied\" needs the spillover matrix and ",
            "channel_map",
            call. = FALSE
        )
    }
    gml <- gating_ml_scale(transform, M)
    pnn <- function(m) {
        v <- if (!is.null(channel_map)) unname(channel_map[m])
        if (is.null(v) || is.na(v)) m else v
    }
    # formatC pads to its digits; an attribute value is the number alone.
    num <- function(x, digits) trimws(formatC(x, format = "g", digits = digits))
    safe_id <- function(x) gsub("[^A-Za-z0-9_.-]", "_", as.character(x))

    # Under the supplied matrix, one fluorochrome per detector: the marker the
    # detector carries, or Comp- and the detector where that name is taken by a
    # detector or there is no marker.
    spill_id <- "cyRAVEN_spillover"
    det <- if (identical(compensation_ref, "supplied")) {
        colnames(spillover)
    } else {
        character(0)
    }
    det_of <- function(m) {
        i <- match(make.names(pnn(m)), make.names(det))
        if (is.na(i)) NA_character_ else det[i]
    }
    fluor_of_det <- function(d) {
        m <- names(channel_map)[match(make.names(d), make.names(channel_map))]
        if (is.na(m) || m %in% det) paste0("Comp-", d) else m
    }
    fluor <- vapply(det, fluor_of_det, "", USE.NAMES = FALSE)
    compensated <- function(m) {
        identical(compensation_ref, "supplied") && !is.na(det_of(m))
    }
    comp_of <- function(m) {
        if (!identical(compensation_ref, "supplied")) {
            return(compensation_ref)
        }
        if (compensated(m)) spill_id else "uncompensated"
    }
    chan <- function(m) {
        xml_escape(if (compensated(m)) fluor_of_det(det_of(m)) else pnn(m))
    }
    tid <- function(m) paste0("T_", safe_id(m))

    ns <- c(
        "gating" = "http://www.isac-net.org/std/Gating-ML/v2.0/gating",
        "data-type" = "http://www.isac-net.org/std/Gating-ML/v2.0/datatypes",
        "transforms" = "http://www.isac-net.org/std/Gating-ML/v2.0/transformations"
    )
    open <- function(comment) {
        c(
            '<?xml version="1.0" encoding="UTF-8"?>',
            paste0('<gating:Gating-ML xmlns:gating="', ns[["gating"]], '"'),
            paste0(
                '                  xmlns:data-type="',
                ns[["data-type"]],
                '"'
            ),
            paste0(
                '                  xmlns:transforms="',
                ns[["transforms"]],
                '"'
            ),
            '                  xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">',
            comment
        )
    }
    transforms <- function(markers) {
        L <- character(0)
        if (is.null(gml)) {
            return(L)
        }
        for (m in markers) {
            p <- gml(m)
            if (is.null(p)) {
                next
            }
            L <- c(
                L,
                paste0(
                    '  <transforms:transformation transforms:id="',
                    xml_escape(tid(m)),
                    '">'
                ),
                paste0(
                    '    <transforms:',
                    p$element,
                    ' ',
                    paste0(
                        'transforms:',
                        names(p$params),
                        '="',
                        num(unlist(p$params), 10),
                        '"',
                        collapse = " "
                    ),
                    '/>'
                ),
                '  </transforms:transformation>'
            )
        }
        L
    }
    spectrum <- function() {
        if (!length(fluor)) {
            return(character(0))
        }
        fcs_dims <- function(x) {
            paste0(
                '      <data-type:fcs-dimension data-type:name="',
                xml_escape(x),
                '"/>'
            )
        }
        L <- c(
            paste0(
                '  <transforms:spectrumMatrix transforms:id="',
                spill_id,
                '">'
            ),
            '    <transforms:fluorochromes>',
            fcs_dims(fluor),
            '    </transforms:fluorochromes>',
            '    <transforms:detectors>',
            fcs_dims(det),
            '    </transforms:detectors>'
        )
        for (i in seq_len(nrow(spillover))) {
            L <- c(
                L,
                '    <transforms:spectrum>',
                paste0(
                    '      <transforms:coefficient transforms:value="',
                    num(spillover[i, ], 10),
                    '"/>'
                ),
                '    </transforms:spectrum>'
            )
        }
        c(L, '  </transforms:spectrumMatrix>')
    }
    dim_open <- function(m, transformed = TRUE) {
        paste0(
            '    <gating:dimension gating:compensation-ref="',
            comp_of(m),
            '"',
            if (transformed) {
                paste0(' gating:transformation-ref="', xml_escape(tid(m)), '"')
            } else {
                ""
            },
            '>'
        )
    }
    list(
        gml = gml,
        pnn = pnn,
        chan = chan,
        comp_of = comp_of,
        dim_open = dim_open,
        tid = tid,
        num = num,
        safe_id = safe_id,
        open = open,
        transforms = transforms,
        spectrum = spectrum
    )
}

#' The Gating-ML 2.0 form of a cyRAVEN transform
#'
#' @param transform the transform object from [make_transform()].
#' @param M decades for the asinh parameters.
#' @return a function of the marker name returning `list(element, params,
#'   unit)`, where a value on the analysis scale divided by `unit` is the
#'   Gating-ML transformed value; or NULL when the transform has no Gating-ML
#'   form here.
#' @keywords internal
gating_ml_scale <- function(transform, M = 4.5) {
    if (identical(transform$method, "arcsinh")) {
        cof <- transform$cofactor_of %||% function(m) transform$params$cofactor
        return(function(m) {
            c0 <- cof(m)
            list(
                element = "fasinh",
                params = list(T = c0 * sinh(M * log(10)), M = M, A = 0),
                unit = M * log(10)
            )
        })
    }
    if (identical(transform$method, "logicle")) {
        return(function(m) {
            p <- transform$params[[m]]
            if (is.null(p)) {
                return(NULL)
            }
            # flowCore's logicle reaches M at T; Gating-ML's reaches 1 there,
            # whatever A is. Dividing by M + A was low by A/(M + A) once A > 0.
            list(
                element = "logicle",
                params = list(T = p$t, W = p$w, M = p$m, A = p$a),
                unit = p$m
            )
        })
    }
    NULL
}

#' The same polygons as a plain table in linear units
#'
#' The format anyone can read without an XML parser, and the one to use when
#' redrawing the gate by hand at the instrument. Carries both scales side by
#' side, so a vertex can be checked against the figure it came from.
#'
#' @inheritParams write_gating_ml
#' @return a data.frame, or NULL
#' @examples
#' polygon <- data.frame(
#'     label = "CD4 T cells",
#'     depth = 1,
#'     vertex = 1:4,
#'     marker_x = "CD3",
#'     marker_y = "CD4",
#'     x_transformed = c(2, 6, 6, 2),
#'     y_transformed = c(2, 2, 6, 6)
#' )
#' tr <- make_transform("arcsinh", cofactor = 150)
#' polygons_linear_table(polygon, tr, n_per_edge = 2)
#' @export
polygons_linear_table <- function(
    polygons,
    transform,
    id_col = "label",
    x_col = "x_transformed",
    y_col = "y_transformed",
    n_per_edge = 24L
) {
    if (is.null(polygons) || !nrow(polygons)) {
        return(NULL)
    }
    rows <- list()
    incomplete <- character(0)
    for (id in unique(polygons[[id_col]])) {
        d <- polygons[polygons[[id_col]] == id, , drop = FALSE]
        # Whole strategies only, for the reason given in write_gating_ml().
        srows <- list()
        for (dp in sort(unique(d$depth))) {
            v <- d[d$depth == dp, , drop = FALSE]
            v <- v[order(v$vertex), , drop = FALSE]
            mx <- v$marker_x[1L]
            my <- v$marker_y[1L]
            lin <- tryCatch(
                polygon_to_linear(
                    cbind(v[[x_col]], v[[y_col]]),
                    transform,
                    mx,
                    my,
                    n_per_edge
                ),
                error = function(e) NULL
            )
            if (is.null(lin)) {
                srows <- NULL
                break
            }
            srows[[length(srows) + 1L]] <- data.frame(
                strategy = as.character(id),
                depth = dp,
                marker_x = mx,
                marker_y = my,
                vertex = seq_len(nrow(lin)),
                x_linear = round(lin[, 1L], 4),
                y_linear = round(lin[, 2L], 4),
                row.names = NULL,
                stringsAsFactors = FALSE
            )
        }
        if (is.null(srows)) {
            incomplete <- c(incomplete, as.character(id))
        } else {
            rows <- c(rows, srows)
        }
    }
    if (length(incomplete)) {
        log_msg(
            "  WARNING linear vertex table: ",
            length(incomplete),
            " strategy/strategies left out, a level could not be expressed in ",
            "instrument units: ",
            paste(incomplete, collapse = ", ")
        )
    }
    if (!length(rows)) {
        return(NULL)
    }
    do.call(rbind, rows)
}

#' The compensation a Gating-ML gate should declare for this run
#'
#' "supplied" where the files were compensated with the `--spillover` matrix,
#' which the document must then carry ([gating_ml_spillover()]); "FCS" where
#' they were compensated with their own `$SPILLOVER`; "uncompensated" where none
#' had a matrix and the stored values were gated as they are. Counts corrected
#' by non-negative least squares are "uncompensated" too: Gating-ML has no term
#' for that correction, so those gates apply to files that hold the corrected
#' counts.
#' @param reads the run's reads, each carrying `compensation`.
#' @return "supplied", "FCS" or "uncompensated".
#' @keywords internal
gating_ml_compensation <- function(reads) {
    st <- vapply(
        reads,
        function(r) as.character(r$compensation %||% NA_character_)[1],
        ""
    )
    # Gating-ML inverts a matrix; it cannot say non-negative least squares
    if (any(grepl("non-negative least squares", st))) {
        "uncompensated"
    } else if (any(grepl("^compensated.*--spillover", st))) {
        "supplied"
    } else if (any(grepl("^compensated", st))) {
        "FCS"
    } else {
        "uncompensated"
    }
}

#' Each channel's `$PnN` as the file writes it
#'
#' `channel_names` carry the `alter.names` spelling (`FITC.A`); Gating-ML names
#' a dimension by the `$PnN` keyword itself (`FITC-A`).
#' @param r one read, carrying `channel_names` and `keywords`.
#' @return character vector parallel to `channel_names`.
#' @keywords internal
read_pnn <- function(r) {
    vapply(
        seq_along(r$channel_names),
        function(i) {
            as.character(
                r$keywords[[paste0("$P", i, "N")]] %||% r$channel_names[i]
            )[1]
        },
        ""
    )
}

#' The supplied spillover matrix as the run applied it
#'
#' [maybe_compensate()] inverts only the detectors a file holds, so the matrix
#' a reader must apply is the supplied one restricted to the detectors the
#' run's files hold. Its columns are renamed to the files' `$PnN`, since
#' [read_spillover_file()] also accepts a header in `make.names` spelling, which
#' no file holds.
#' @param reads the run's reads, each carrying `channel_names` and `keywords`.
#' @param spillover the matrix from [read_spillover_file()], or NULL.
#' @return the restricted matrix, or NULL.
#' @keywords internal
gating_ml_spillover <- function(reads, spillover) {
    if (is.null(spillover)) {
        return(NULL)
    }
    pn <- unique(unlist(lapply(reads, read_pnn)))
    i <- match(make.names(colnames(spillover)), make.names(pn))
    keep <- !is.na(i)
    out <- spillover[keep, keep, drop = FALSE]
    colnames(out) <- pn[i[keep]]
    out
}

#' Marker symbol to the files' `$PnN`, over the run's reads
#' @param reads the run's reads, each carrying `marker_cols` (indices into
#'   `channel_names`), `channel_names` and `keywords`.
#' @return named character vector, marker symbol to the first `$PnN` seen for
#'   it; the `channel_map` of [write_gating_ml()].
#' @keywords internal
gating_ml_markers <- function(reads) {
    mc <- do.call(
        c,
        unname(lapply(reads, function(r) {
            stats::setNames(read_pnn(r)[r$marker_cols], names(r$marker_cols))
        }))
    )
    mc[!duplicated(names(mc))]
}
