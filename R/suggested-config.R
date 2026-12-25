# A draft of the next specification
#
# --maybe-learn reports which declared populations span several clusters and
# which clusters the specification does not cover (spec_gaps.csv). This file
# writes the declared specification with one draft entry per uncovered cluster,
# in the format that --config reads.
#
# The draft is not validated, and the run that writes it does not use it. An
# entry can be two populations, half of one, debris or doublets, and has no
# name. It needs to be checked and named before it is used, because a
# specification should be declared before the data are examined.

#' Render one population's marker requirements as config YAML lines
#' @param name Population name.
#' @param req Named list of marker -> direction.
#' @param comment Optional comment line placed above the entry.
#' @return a character vector of YAML lines, empty when `req` is empty.
#' @keywords internal
.pop_yaml_lines <- function(name, req, comment = NULL) {
    if (!length(req)) {
        return(character(0))
    }
    q <- function(x) {
        if (grepl("^[A-Za-z][A-Za-z0-9_]*$", x)) x else paste0('"', x, '"')
    }
    out <- character(0)
    if (!is.null(comment)) {
        out <- c(out, paste0("  # ", comment))
    }
    out <- c(out, paste0("  ", q(name), ":"))
    for (m in names(req)) {
        v <- req[[m]]
        if (is.list(v)) {
            # an any_of block, carried through unchanged
            out <- c(out, "    any_of:")
            for (mm in names(v)) {
                if (is.list(v[[mm]])) {
                    out <- c(out, sprintf("      %s:", q(mm)))
                    for (m3 in names(v[[mm]])) {
                        out <- c(
                            out,
                            sprintf(
                                "        %s: %s",
                                q(m3),
                                as.character(v[[mm]][[m3]])
                            )
                        )
                    }
                } else {
                    out <- c(
                        out,
                        sprintf("      %s: %s", q(mm), as.character(v[[mm]]))
                    )
                }
            }
        } else {
            out <- c(out, sprintf("    %s: %s", q(m), as.character(v)))
        }
    }
    out
}

#' Write the declared specification plus a draft entry per uncovered cluster
#'
#' @param cfg The parsed run config, whose `populations` block is copied
#'   through unchanged.
#' @param ex What `run_explore()` returned: `dir` and `gaps`.
#' @param outfile Destination YAML.
#' @return `list(n_declared, n_added, path)`, or NULL when there is nothing to
#'   add.
#' @examples
#' # what an explore run leaves behind: a table of gaps and a draft per cluster
#' dir <- file.path(tempfile("results"), "explore")
#' dir.create(dir, recursive = TRUE)
#' yaml::write_yaml(
#'     list(populations = list(k3 = list(CD3 = "below", CD56 = "above"))),
#'     file.path(dir, "explore_suggested_spec_panel_1.yaml")
#' )
#' gaps <- data.frame(
#'     issue = "cluster no declared population covers",
#'     panel = "panel_1",
#'     subject = "k3",
#'     detail = "12% of the cells"
#' )
#' cfg <- list(populations = list("T cells" = list(CD3 = "above")))
#' file <- tempfile(fileext = ".yaml")
#' r <- write_suggested_config(cfg, list(dir = dir, gaps = gaps), file)
#' r$n_added
#' @export
write_suggested_config <- function(cfg, ex, outfile) {
    declared <- cfg$populations %||% list()
    gaps <- ex$gaps
    if (is.null(gaps) || !nrow(gaps)) {
        return(NULL)
    }
    miss <- gaps[
        gaps$issue == "cluster no declared population covers",
        ,
        drop = FALSE
    ]
    if (!nrow(miss)) {
        return(NULL)
    }

    # The cluster definitions come from the files explore has already written,
    # rather than being recomputed here: one source for what a cluster is, so
    # the config cannot disagree with explore_suggested_spec_<panel>.yaml about
    # it.
    sugg <- list()
    for (f in output_path(
        dirname(ex$dir),
        file.path(
            basename(ex$dir),
            output_list(
                dirname(ex$dir),
                "^explore_suggested_spec.*[.]yaml$",
                dir = basename(ex$dir)
            )
        )
    )) {
        tag <- sub(
            "^explore_suggested_spec_?",
            "",
            sub("[.]yaml$", "", basename(f))
        )
        y <- try(yaml::yaml.load_file(f), silent = TRUE)
        if (inherits(y, "try-error") || is.null(y$populations)) {
            next
        }
        for (k in names(y$populations)) {
            sugg[[paste0(tag, "::", k)]] <- y$populations[[k]]
        }
    }

    added <- list()
    notes <- character(0)
    for (i in seq_len(nrow(miss))) {
        pan <- as.character(miss$panel[i])
        k <- as.character(miss$subject[i])
        key <- paste0(pan, "::", k)
        req <- sugg[[key]] %||% sugg[[paste0("::", k)]]
        if (is.null(req)) {
            next
        }
        # Qualified by panel: k9 in panel_1 and k9 in panel_2 are different
        # cells, and an unqualified name would silently merge them.
        nm <- if (nzchar(pan) && !is.na(pan)) {
            paste0("explore_", pan, "_", k)
        } else {
            paste0("explore_", k)
        }
        added[[nm]] <- req
        notes[nm] <- as.character(miss$detail[i])
    }
    if (!length(added)) {
        return(NULL)
    }

    lines <- c(
        "# DRAFT specification, assembled by cyRAVEN from --explore --maybe-learn.",
        "#",
        "# It is the declared specification this run used, unchanged, followed by",
        "# one entry per cluster that spec_gaps.csv reported nothing covered. The",
        "# run that wrote this file did NOT use it.",
        "#",
        "# Before running it:",
        "#   - a cluster is not a population. Merge entries that are one thing,",
        "#     drop the ones that are debris or doublets, and give the rest names.",
        "#   - the explore_* entries are unnamed by design; naming them is the",
        "#     judgement this file cannot make for you.",
        "#   - spec_gaps.csv also lists declared populations that span several",
        "#     clusters. Those are NOT split here, because splitting one declared",
        "#     population into several is a decision about what the populations",
        "#     are, not a gap to be filled mechanically.",
        "#",
        "# Then: --config suggested_config_next_run.yaml, after editing.",
        "",
        "populations:"
    )

    for (nm in names(declared)) {
        lines <- c(lines, .pop_yaml_lines(nm, declared[[nm]]), "")
    }
    lines <- c(
        lines,
        "  # ---- drafts, from clusters no declared population covered ----"
    )
    for (nm in names(added)) {
        lines <- c(
            lines,
            .pop_yaml_lines(nm, added[[nm]], comment = notes[[nm]]),
            ""
        )
    }

    # Everything else in the config travels with it: dropping functional_blocks
    # or ratios would silently shrink the next run's output relative to this
    # one.
    for (blk in setdiff(names(cfg), "populations")) {
        y <- try(
            yaml::as.yaml(stats::setNames(list(cfg[[blk]]), blk)),
            silent = TRUE
        )
        if (!inherits(y, "try-error")) {
            lines <- c(lines, "", strsplit(y, "\n", fixed = TRUE)[[1]])
        }
    }

    writeLines(lines, outfile)
    list(n_declared = length(declared), n_added = length(added), path = outfile)
}
