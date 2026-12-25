# Config output

#' Write the derived values out as an editable YAML config
#'
#' A run does not need this file; it derives every value itself. Values in it
#' override the derived ones.
#'
#' The cuts of this run are summarised under `thresholds_derived:` (median,
#' range, sources, number that need review), which no run reads, because they
#' differ between samples. To fix a cut for every sample, copy a value to
#' `thresholds:`. The transform is recorded as well, since every cut is on its
#' scale.
#' @param path File path.
#' @param derived Per-marker summary of the derived cuts, written under
#'   `thresholds_derived`.
#' @param transform_method The transform the cuts are on (`"arcsinh"`,
#'   `"logicle"`).
#' @param cofactors The cofactors.
#' @param spec Population specification mapping population name to marker
#'   directions. See [default_population_spec()]. Default
#'   `default_population_spec()`.
#' @param blocks Functional-marker blocks. See [default_functional_blocks()].
#'   Default `default_functional_blocks()`.
#' @param colmap The colmap. Default `default_column_map()`.
#' @param valmap The valmap. Default `default_value_map()`.
#' @param colors Named list of colours; defaults to the package palette. See
#'   [fcs_colors()]. Default `default_colors()`.
#' @return invisibly, the configuration as a list.
#' @keywords internal
write_config <- function(
    path,
    derived,
    cofactors,
    spec = default_population_spec(),
    blocks = default_functional_blocks(),
    colmap = default_column_map(),
    valmap = default_value_map(),
    colors = default_colors(),
    transform_method = "arcsinh"
) {
    cfg <- list(
        meta = list(
            written_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
            note = paste(
                "Auto-generated from a derivation run. All values are OPTIONAL",
                "overrides; the script derives them at runtime when absent.",
                "thresholds_derived summarises the per-sample cuts on the",
                transform_method,
                "scale and is not read; a cut copied into",
                "thresholds: is applied to every sample."
            )
        ),
        transform = list(
            method = transform_method,
            cofactor = list(
                mode = "auto",
                derived_from_batch = as.list(cofactors)
            )
        ),
        gating = list(
            scatter_gate = list(
                mode = "auto",
                note = "lower FSC bound = lowest qualifying log10 FSC-A density valley"
            ),
            singlet_band = list(
                mode = "auto",
                mad_k = 3,
                note = "FSC-H/FSC-A above median - k*MAD within the scatter gate"
            ),
            staining_qc = list(min_cd45_pct_of_live = 5)
        ),
        thresholds_derived = derived,
        populations = spec,
        functional_blocks = blocks,
        metadata = list(column_map = colmap, value_translations = valmap),
        colors = colors
    )
    yaml::write_yaml(cfg, path)
    log_msg("wrote config: ", path)
    invisible(cfg)
}

# Saving the session state

#' Save the complete analysis state to an .RData file
#'
#' Figures, thresholds and the embedding can then be redone without reading the
#' FCS files again. The raw expression matrices are left out by default because
#' they are large; `keep_exprs = TRUE` includes them. Masks, thresholds,
#' coordinates, tables and gates are always saved.
#' @param path File path.
#' @param state The state.
#' @param keep_exprs The keep exprs. Default `FALSE`.
#' @return invisibly, `path`.
#' @keywords internal
save_session <- function(path, state, keep_exprs = FALSE) {
    st <- state
    if (!keep_exprs && !is.null(st$reads)) {
        st$reads <- lapply(st$reads, function(r) {
            r$exprs <- NULL
            r
        })
    }
    st$saved_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S")
    st$session_info <- utils::capture.output(utils::sessionInfo())
    save(st, file = path, compress = "xz")
    log_msg(
        "saved session state: ",
        path,
        " (",
        round(file.size(path) / 1e6, 1),
        " MB",
        if (keep_exprs) {
            ", includes raw expression matrices"
        } else {
            ", derived state only, FCS re-read needed for raw events"
        },
        ")"
    )
    invisible(path)
}

#' Restore a saved session
#' Usage:  st <- load_session("results/session_state.RData")
#'         fig_umap_overview(st$embeddings$panel_1$cells, "new_plot.png")
#' @param path File path.
#' @return the saved state, a named list.
#' @keywords internal
load_session <- function(path) {
    e <- new.env(parent = emptyenv())
    load(path, envir = e)
    st <- get("st", envir = e)
    log_msg(
        "restored session from ",
        path,
        " (saved ",
        st$saved_at %||% "?",
        ")"
    )
    log_msg("  contents: ", paste(names(st), collapse = ", "))
    st
}

# =============================================================================
