# A separate self-contained report for explore mode. --explore must not change
# the outputs of the declared analysis, and report.html is one of them, so
# explore/explore_report.html is a file of its own. It is built in the same way:
# figures and tables are embedded and nothing is loaded from a network.

#' Write the explore-mode report
#'
#' @param ex_dir The explore directory, `<outdir>/explore`.
#' @param opt Option list, for the invocation line.
#' @return Path to the report, invisibly, or NULL when there is nothing to show.
#' @keywords internal
write_explore_report <- function(ex_dir, opt = NULL) {
    # The explore files are looked up as flat names below ex_dir, wherever
    # organise_outputs() has put them, and the report is written beside
    # report.html, so its figure links are relative to the results folder.
    root <- dirname(ex_dir)
    ex_name <- basename(ex_dir)
    in_ex <- output_list(root, dir = ex_name)
    if (!length(output_list(root, dir = ex_name, recursive = TRUE))) {
        return(invisible(NULL))
    }
    px <- function(f) if (length(f)) file.path(ex_name, f) else character(0)
    path <- file.path(root, "explore_report.html")
    # --report-images reaches this report too, so the two files a run writes
    # are either both self-contained or both light.
    .op <- options(
        cyRAVEN.report_images = opt$report_images %||% report_image_mode(),
        cyRAVEN.separation = separation_word_of(root)
    )
    on.exit(options(.op), add = TRUE)

    has <- function(...) {
        f <- c(...)
        px(f[f %in% in_ex])
    }
    # The same lookup, also with a panel suffix. A run with several panels
    # writes explore_cluster_stats_panel_1.csv and not
    # explore_cluster_stats.csv.
    has_stem <- function(...) {
        all_f <- in_ex
        out <- character(0)
        for (s in c(...)) {
            stem <- sub("[.][^.]+$", "", s)
            ext <- sub("^.*[.]", "", s)
            out <- c(
                out,
                all_f[grepl(paste0("^", stem, "(_.*)?[.]", ext, "$"), all_f)]
            )
        }
        px(unique(out))
    }
    # Exactly stem.ext or stem_panel_N.ext. has_stem() is looser, any suffix,
    # which would let explore_cluster_mfi_heatmap.png also collect the by-group
    # variant that its own section names, embedding it twice.
    has_panels <- function(stem, ext = "png") {
        px(sort(in_ex[grepl(
            paste0("^", stem, "(_panel_[0-9]+)?[.]", ext, "$"),
            in_ex
        )]))
    }
    # Figures in the by-group subdirectory are referenced by relative path,
    # which report_section() resolves against the results folder like any
    # figure.
    bg <- output_list(
        root,
        "\\.png$",
        dir = file.path(ex_name, "explore_marker_umaps_by_group")
    )
    bg <- if (length(bg)) {
        px(file.path("explore_marker_umaps_by_group", bg))
    } else {
        character(0)
    }

    prov <- NULL
    pp <- output_path(root, file.path(ex_name, "explore_provenance.csv"))
    if (file.exists(pp)) {
        prov <- utils::read.csv(pp, stringsAsFactors = FALSE)
    }
    basis <- if (!is.null(prov)) {
        b <- prov$value[prov$item == "positivity_basis"]
        if (length(b)) b[1] else NA_character_
    } else {
        NA_character_
    }
    thr_based <- identical(basis, "per-sample thresholds")
    dens_based <- identical(basis, "per-sample density cuts")

    secs <- list()

    secs <- c(
        secs,
        list(report_section(
            root,
            "e1",
            "What this run found",
            c(
                paste(
                    "Cells were clustered on all suitable channels, without",
                    "the population definitions and without the parent gate.",
                    "Clusters that match no declared population can therefore",
                    "point to cell types that the definitions miss."
                ),
                if (thr_based) {
                    paste(
                        "Clusters are named by their positive and negative",
                        "markers. A marker is positive if the cells are above",
                        "the cut of their own sample."
                    )
                } else if (dens_based) {
                    paste(
                        "No results of a declared run were used. Each",
                        "sample's cuts were placed on its own cells, in the",
                        "valley or, without a valley, at the upper edge of",
                        "the main peak. Clusters are named by their positive",
                        "and negative markers. A cluster is called debris if",
                        "most of its cells are CD45-negative. Use",
                        "--maybe-learn to take the cuts, controls and",
                        "overrides of the declared run."
                    )
                } else {
                    paste(
                        "No declared run was available, so clusters are named",
                        "from median intensities of all samples together.",
                        "With a --config they are named from the cuts of each",
                        "sample."
                    )
                }
            ),
            figures = has(
                "explore_umap_clusters.png",
                "explore_cluster_heatmap.png"
            ),
            tables = has("explore_cluster_profile.csv", "explore_findings.csv"),
            open = TRUE
        ))
    )

    secs <- c(
        secs,
        list(report_section(
            root,
            "e1b",
            "Composition of the embedding",
            c(
                paste(
                    "The UMAP with one colour per cluster. The table beside",
                    "it gives the matching immune subset (if there is one),",
                    "the phenotype, and the share of the cells, for all",
                    "samples and per study group."
                ),
                paste(
                    "The phenotype is measured: it lists the markers for",
                    "which the cells of the cluster are above or below the",
                    "cut. The table file also gives the range of the shares",
                    "over the donors."
                )
            ),
            figures = has_panels("explore_umap_composition"),
            tables = has_panels("explore_cluster_composition", "csv")
        ))
    )

    secs <- c(
        secs,
        list(report_section(
            root,
            "e2",
            "Quality control by clustering",
            c(
                paste(
                    "Explore mode uses single cells from the scatter gate. It",
                    "has no CD45 or viability gate, so dead cells and other",
                    "non-leukocytes are still present at this point. They are",
                    "removed as whole clusters: the cells are clustered, and",
                    "each cluster is kept or removed according to its markers."
                ),
                paste(
                    "Check the columns call and basis first. If cells were",
                    "wrongly kept or removed here, all later results are",
                    "affected."
                )
            ),
            tables = has("explore_qc_clusters.csv")
        ))
    )

    if (length(has_stem("explore_cluster_median_heatmap.png"))) {
        secs <- c(
            secs,
            list(report_section(
                root,
                "e2b",
                "Scaled median intensity per cluster",
                c(
                    paste(
                        "The heatmap in the first section shows the percent",
                        "of cells above the cut. This one shows how bright",
                        "each cluster is compared with the other clusters,",
                        "and does not use cuts. If a cut is unreliable,",
                        "clusters can look alike in the first heatmap and",
                        "still differ here."
                    ),
                    "Similar clusters and markers are placed next to each other."
                ),
                figures = has_stem("explore_cluster_median_heatmap.png")
            ))
        )
    }

    secs <- c(
        secs,
        list(report_section(
            root,
            "e2c",
            "Marker intensity per cluster (MFI)",
            c(
                paste(
                    "Median fluorescence intensity (MFI) per cluster and",
                    "marker, in instrument units. The median is calculated",
                    "per sample first, and then over the samples, so every",
                    "sample has the same weight."
                ),
                paste(
                    "<b>Heatmap:</b> the number is the MFI, the colour is",
                    "scaled per marker, and the bar shows the share of the",
                    "cells. Dot plot: the size is the percent of positive",
                    "cells and the colour is the scaled intensity."
                )
            ),
            figures = c(
                has_panels("explore_cluster_mfi_heatmap"),
                has_panels("explore_cluster_mfi_dotplot"),
                has_panels("explore_cluster_mfi_heatmap_by_group")
            ),
            tables = has_panels("explore_cluster_mfi", "csv")
        ))
    )

    secs <- c(
        secs,
        list(report_section(
            root,
            "e3",
            "Abundance per donor",
            paste(
                "Each sample gives one value per cluster. The table includes",
                "the counting uncertainty and shows whether there are enough",
                "cells to detect (LOD) and to quantify (LOQ) the cluster."
            ),
            tables = has("explore_cluster_abundance.csv")
        ))
    )

    secs <- c(
        secs,
        list(report_section(
            root,
            "e4",
            "Between-group differences",
            c(
                paste(
                    "The share of each cluster is compared between the",
                    "groups, with one value per donor: Kruskal-Wallis test",
                    "over all groups and Wilcoxon test against the reference",
                    "group. The effect size is Cliff's delta. p-values are",
                    "adjusted over all clusters (Benjamini-Hochberg)."
                ),
                paste(
                    "The table also shows whether batch and group are",
                    "confounded. If the groups were measured on different",
                    "days, a difference can come from the day, whatever the",
                    "p-value."
                )
            ),
            tables = has("explore_cluster_stats.csv"),
            figures = has("explore_umap_by_group.png")
        ))
    )

    # Written only when --total-counts supplied one, so a run without it
    # produces the same report it always did.
    if (
        length(has_stem(
            "explore_cluster_stats_absolute.csv",
            "explore_absolute_vs_share.png",
            "explore_total_counts_qc.png"
        ))
    ) {
        secs <- c(
            secs,
            list(report_section(
                root,
                "e4b",
                "Absolute cell numbers",
                c(
                    paste(
                        "Shares add up to 100 percent. If one cluster grows,",
                        "the shares of the others fall even if their cell",
                        "numbers stay the same. Cell numbers do not have this",
                        "limit. Here, each share is multiplied by the total",
                        "cell count supplied for that sample."
                    ),
                    paste(
                        "Check the figure of the supplied counts first. A",
                        "wrong unit is easy to see there, but not in the",
                        "tables calculated from it."
                    ),
                    paste(
                        "explore_cluster_count_concordance.csv compares both",
                        "results. A change in cell number without a change in",
                        "share means that the cells increased or decreased",
                        "together with the others. A change in share without",
                        "a change in cell number means that the balance",
                        "between clusters changed."
                    ),
                    paste(
                        "The values combine two instruments, so their error",
                        "is larger than for counts from one instrument.",
                        "Published variation between laboratories is about 20",
                        "to 33 percent, compared with 10 to 16 percent for",
                        "bead counting on one instrument. Do not interpret",
                        "smaller differences."
                    )
                ),
                tables = c(
                    has_stem("explore_cluster_stats_absolute.csv"),
                    has_stem("explore_cluster_count_concordance.csv")
                ),
                figures = c(
                    has_stem("explore_total_counts_qc.png"),
                    has_stem("explore_absolute_vs_share.png")
                )
            ))
        )
    }

    if (length(bg)) {
        secs <- c(
            secs,
            list(report_section(
                root,
                "e5",
                "Each marker, split by group",
                c(
                    paste(
                        "The UMAP per marker and study group. The same number",
                        "of cells was taken from each sample, so cell density",
                        "can be compared between the panels."
                    ),
                    paste(
                        "Look at where on the map a marker is expressed in",
                        "each group, and how strongly."
                    )
                ),
                figures = bg
            ))
        )
    }

    secs <- c(
        secs,
        list(report_section(
            root,
            "e6",
            "Comparison with the declared populations",
            c(
                paste(
                    "The identity figure shows which declared population each",
                    "cluster matches best. The match is scored by F1. F1 is",
                    "high only if most cells of the cluster belong to the",
                    "population and most cells of the population are in the",
                    "cluster."
                ),
                paste(
                    "Undescribed clusters consist mostly of cells that match",
                    "no definition. A population that is spread over several",
                    "clusters probably contains several subsets. One subset",
                    "can change while the total stays the same."
                )
            ),
            figures = has_stem("explore_cluster_identity.png"),
            # explore_findings.csv is not named here, because section 2 names it
            # and a file named twice would be embedded twice.
            tables = c(
                has_stem("explore_cluster_identity.csv"),
                has(
                    "explore_vs_populations.csv",
                    "explore_population_split.csv"
                )
            )
        ))
    )

    secs <- c(
        secs,
        list(report_section(
            root,
            "e7",
            "Marker expression over the embedding",
            paste(
                "The UMAP coloured by each marker. Separate areas of the map",
                "should differ in their markers. If no marker shows a pattern,",
                "the clusters should not be trusted."
            ),
            figures = has("explore_umap_markers.png")
        ))
    )

    secs <- c(
        secs,
        list(report_section(
            root,
            "e8",
            "How this run was produced",
            paste(
                "The settings of explore mode and the reason for each. The",
                "table also says which values came from the declared run,",
                "such as the transformation and the cuts, and which were",
                "chosen without it."
            ),
            tables = has("explore_provenance.csv"),
            body = paste0(
                "<p><span class='mono'>explore_suggested_spec.yaml</span> is ",
                "a draft of population definitions made from the clusters. ",
                "Edit it before use: merge clusters that are the same ",
                "population, remove debris and doublets, and give the ",
                "populations names. Then run cyRAVEN with <span ",
                "class='mono'>--config</span>.</p>"
            )
        ))
    )

    secs <- report_number(secs)
    if (!length(secs)) {
        return(invisible(NULL))
    }

    nfig <- sum(vapply(secs, `[[`, integer(1), "n_fig"))
    ntab <- sum(vapply(secs, `[[`, integer(1), "n_tab"))

    masthead <- paste0(
        "<h1>cyRAVEN explore report</h1>",
        sprintf(
            "<p class='q'>%s &middot; cyRAVEN %s &middot; %d sections, %d figures, %d tables, %s</p>",
            html_escape(format(Sys.time(), tz = "UTC", usetz = TRUE)),
            html_escape(tryCatch(
                as.character(utils::packageVersion("cyRAVEN")),
                error = function(e) "unknown"
            )),
            length(secs),
            nfig,
            ntab,
            if (identical(report_image_mode(), "link")) {
                "figures linked from this directory"
            } else {
                "all embedded"
            }
        )
    )
    banner <- paste0(
        sprintf(
            "<div class='banner %s'>%s</div>",
            if (thr_based) "ok" else "warn",
            if (thr_based) {
                paste(
                    "Unsupervised clusters, named with the cuts of each",
                    "sample. The declared results in report.html do not use",
                    "them."
                )
            } else if (dens_based) {
                paste(
                    "Unsupervised clusters. No results of a declared run were",
                    "used; the cuts were placed on each sample's own cells."
                )
            } else {
                paste(
                    "Unsupervised clusters without a declared run. They are",
                    "named from the median intensities of all samples",
                    "together."
                )
            }
        ),
        "<div class='banner warn'>Clusters are suggestions, not results. ",
        "Declare a cluster as a population in the config and check its cuts ",
        "before you report it.</div>"
    )
    html <- report_page(secs, "cyRAVEN explore report", masthead, banner)

    writeLines(html, path, useBytes = TRUE)
    log_msg(
        "wrote ",
        path,
        " (",
        length(secs),
        " numbered sections, ",
        nfig,
        " figures, ",
        ntab,
        " tables, ",
        if (identical(report_image_mode(), "link")) {
            "figures linked from this directory"
        } else {
            "self-contained"
        },
        ")"
    )
    invisible(path)
}
