# =============================================================================
# Small shared helpers
# =============================================================================

#' Default value for `NULL` or empty
#' @noRd
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

#' Case- and whitespace-insensitive identifier matching
#'
#' Used everywhere a hand-typed sample map is joined against a clinically
#' exported patient table, where `"PT_004"` and `"pt_004"` are the same donor
#' and a plain `merge()` would silently produce all-NA covariates.
#' @noRd
#' @param x A vector of values.
norm_id <- function(x) toupper(trimws(as.character(x)))

#' Save a ggplot at a DPI that cannot exceed the device's raster ceiling
#'
#' @description
#' A drop-in for [ggplot2::ggsave()] that lowers `dpi`, never raises it, when
#' the requested canvas would produce a raster larger than the graphics device
#' can allocate (about 32,767 px per side).
#'
#' @details Several figures scale their width or height with the number of
#' samples, populations or markers, so a large cohort or a wide panel can ask
#' for a canvas bigger than the device supports; the run would then die on a
#' figure rather than on the analysis. `ggsave()`'s own `limitsize` guards the
#' opposite mistake, an accidentally huge size in inches, and does not help
#' here.
#'
#' Reducing DPI keeps the requested *physical* size, and therefore every
#' relative font, point and line size in the theme, exactly as specified. At
#' extreme scale the figure becomes less sharp; it does not become smaller or
#' more crowded, and the run finishes.
#'
#' The ceiling is `getOption("cyRAVEN.max_raster_px")`, default 30000.
#'
#' @param filename Output path.
#' @param plot A ggplot or patchwork object.
#' @param width,height Canvas size in inches.
#' @param dpi Requested resolution; the effective value may be lower.
#' @param ... Passed to [ggplot2::ggsave()].
#' @return The path, invisibly.
#' @keywords internal
safe_ggsave <- function(filename, plot, width, height, dpi = 300, ...) {
    max_px <- getOption("cyRAVEN.max_raster_px", 30000L)
    dpi_cap <- floor(max_px / max(width, height, 0.1))
    dpi_use <- max(36L, min(dpi, dpi_cap))
    if (dpi_use < dpi) {
        log_msg(
            "  NOTE ",
            basename(filename),
            ": ",
            round(width, 1),
            "x",
            round(height, 1),
            "in at ",
            dpi,
            " dpi would exceed the ",
            max_px,
            "px raster limit; writing at ",
            dpi_use,
            " dpi instead (physical size, and everything's relative size,",
            " is unchanged)"
        )
    }
    # White background. ggsave() takes the background from the theme, and a
    # theme without plot.background gives a transparent PNG, which cannot be
    # read on a dark page. Set here, because every figure passes through this
    # function. A bg given by the caller is used.
    dots <- list(...)
    if (!"bg" %in% names(dots)) {
        dots$bg <- "white"
    }
    do.call(
        ggplot2::ggsave,
        c(
            list(
                filename = filename,
                plot = plot,
                width = width,
                height = height,
                dpi = dpi_use
            ),
            dots
        )
    )
    invisible(filename)
}

#' Rows a group comparison may use: real, QC-passing samples only
#'
#' @description
#' Drops unstained controls and staining-QC failures from a table before it
#' reaches a figure or a test.
#'
#' @details Both columns are needed. Population scoring runs for every gated
#' sample, and the tables keep controls and failed samples. A sample whose
#' staining failed has `is_control = FALSE` and `qc_status = "failed"`; without
#' the second check it would enter every figure and test. `--include-qc-failed`
#' sets the `qc_status` of such a sample to `"pass"`.
#'
#' @param d A table carrying `is_control` and/or `qc_status`, whichever are
#'   present. Tables that carry neither (for example derived population ratios,
#'   which are already built only from passing rows) are returned unchanged.
#' @return `d` with disqualified rows removed.
#' @keywords internal
qc_pass_rows <- function(d) {
    if ("is_control" %in% names(d)) {
        d <- d[!d$is_control, , drop = FALSE]
    }
    if ("qc_status" %in% names(d)) {
        d <- d[d$qc_status == "pass", , drop = FALSE]
    }
    d
}
