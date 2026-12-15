# =============================================================================
# Samples whose own compensation or unmixing looks wrong
#
# WHY. residual_spillover_pairs.csv judges a pair by its median over samples,
# which finds an error every sample shares (a bad reference control) and hides
# one that a single sample has (another matrix, unmixed against another day's
# controls, a staining fault). This reads the same per-sample table the other
# way round.
#
# RULE. A pair is sample-specific when it carries a residual in this sample
# (the same verdict residual_spillover_verdict() gives a pair) AND its slope
# among the source-positives lies more than 3.5 scaled MAD from the median
# slope of the panel's samples for that pair, in the residual's direction. 3.5
# is the usual limit of a modified z-score (Iglewicz and Hoaglin, 1993). The
# second condition removes what all samples share: a cell type with a lower
# background, or co-expression, deviates in every sample alike.
#
# With hundreds of pairs a few cross both limits by chance or because one cut
# is misplaced, so one pair does not condemn a sample. A sample is named only
# with at least `min_pairs` sample-specific pairs and more of them than 3.5
# scaled MAD above the median count of its panel.
#
# WHAT IT CANNOT SEE. An error in most samples moves the median with it and is
# the pair table's to find. Fewer than five samples give no usable spread.
# Below the median (over-compensation) cannot be expression; above it can be,
# so the two directions are counted and named apart.
# =============================================================================

#' Name the samples with sample-specific residual spillover
#'
#' @param per_sample the `per_sample` table of [run_residual_spillover_report()]
#' @param min_samples fewest samples of a panel with a measured slope for a
#'   pair to be compared between samples
#' @param z limit in scaled MAD, for a pair's slope and for a sample's count
#' @param min_pairs fewest sample-specific pairs that name a sample
#' @param dates optional named `Date` vector, sample id to acquisition date
#' @return list(samples, per_sample), or NULL. `samples` has one row per
#'   sample; `per_sample` is the input with `trend_z`, `verdict`,
#'   `slope_deviation` and `sample_specific` added
#' @export
sample_unmixing_verdict <- function(per_sample, min_samples = 5L, z = 3.5,
                                    min_pairs = 3L, dates = NULL) {
  if (is.null(per_sample) || !nrow(per_sample)) return(NULL)
  d <- per_sample
  d$panel[is.na(d$panel)] <- ""
  d$trend_z <- round(d$slope_within_positives / d$slope_within_positives_se, 2)
  d$verdict <- residual_spillover_verdict(d$ssi_last_segment, d$coverage, d$trend_z)
  key <- paste(d$panel, d$source, d$receiver, sep = "\r")
  d$slope_deviation <- stats::ave(d$slope_within_positives, key, FUN = function(v) {
    ok <- is.finite(v)
    if (sum(ok) < min_samples) return(rep(NA_real_, length(v)))
    s <- stats::mad(v[ok])
    if (!(s > 0)) return(rep(NA_real_, length(v)))
    (v - stats::median(v[ok])) / s
  })
  far <- is.finite(d$slope_deviation) & abs(d$slope_deviation) > z
  d$sample_specific <- ""
  d$sample_specific[far & d$slope_deviation < 0 & d$verdict == "over-compensated"] <- "over"
  d$sample_specific[far & d$slope_deviation > 0 &
                      d$verdict == "possible under-compensation or co-expression"] <- "under"
  d$slope_deviation <- round(d$slope_deviation, 2)

  worst <- function(x, what) {
    x <- x[x$sample_specific == what, , drop = FALSE]
    if (!nrow(x)) return("")
    x <- x[order(-abs(x$slope_deviation)), , drop = FALSE]
    paste(utils::head(paste(x$source, "->", x$receiver), 5L), collapse = "; ")
  }
  s <- do.call(rbind, lapply(split(d, d$sample_id), function(x) data.frame(
    sample_id = x$sample_id[1], panel = x$panel[1],
    n_pairs_measured = sum(is.finite(x$ssi_last_segment) | is.finite(x$slope_within_positives)),
    n_pairs_compared = sum(is.finite(x$slope_deviation)),
    n_over_compensated = sum(x$verdict == "over-compensated"),
    n_over_sample_specific = sum(x$sample_specific == "over"),
    n_under_sample_specific = sum(x$sample_specific == "under"),
    worst_over = worst(x, "over"), worst_under = worst(x, "under"),
    stringsAsFactors = FALSE)))
  rownames(s) <- NULL
  outlying <- function(n) stats::ave(as.numeric(n), s$panel, FUN = function(v)
    as.numeric(v >= min_pairs & v > stats::median(v) + z * stats::mad(v))) == 1
  over <- outlying(s$n_over_sample_specific)
  under <- outlying(s$n_under_sample_specific)
  s$verdict <- ifelse(s$n_pairs_compared == 0L, "not assessed: too few samples to compare",
               ifelse(over & under, "check unmixing: over- and under-compensated pairs",
               ifelse(over, "check unmixing: over-compensated pairs",
               ifelse(under, "check unmixing: under-compensated pairs, or co-expression",
                      "no sample-specific residual"))))
  if (!is.null(dates)) s$acquisition_date <- format(dates[s$sample_id])
  s <- s[order(!(over | under), -(s$n_over_sample_specific + s$n_under_sample_specific)), ,
         drop = FALSE]
  rownames(s) <- NULL
  list(samples = s, per_sample = d)
}

#' Heatmap of each sample's slopes against the panel's
#'
#' One row per sample, the most deviating first, and one column per marker pair
#' that is sample-specific somewhere. Colour is the slope's distance from the
#' pair's median in scaled MAD, clipped at 10; a dot marks the pairs that are
#' sample-specific by [sample_unmixing_verdict()].
#'
#' @param v result of [sample_unmixing_verdict()]
#' @param outfile PNG to write
#' @param max_pairs most pairs drawn, those deviating furthest
#' @param dpi resolution
#' @param colors palette from [fcs_colors()]
#' @return the plot, invisibly, or NULL when no pair is sample-specific
#' @export
fig_unmixing_qc <- function(v, outfile, max_pairs = 45L, dpi = 200,
                            colors = fcs_colors()) {
  if (is.null(v)) return(invisible(NULL))
  d <- v$per_sample
  d$pair <- paste(d$source, "->", d$receiver)
  hit <- d[nzchar(d$sample_specific), , drop = FALSE]
  if (!nrow(hit)) return(invisible(NULL))
  top <- sort(tapply(abs(hit$slope_deviation), hit$pair, max), decreasing = TRUE)
  n_all <- length(top)
  keep <- utils::head(names(top), max_pairs)
  d <- d[d$pair %in% keep & is.finite(d$slope_deviation), , drop = FALSE]
  d$x <- factor(d$pair, levels = sort(keep))
  d$y <- factor(d$sample_id, levels = rev(v$samples$sample_id))
  d$dev <- pmax(-10, pmin(10, d$slope_deviation))
  named <- v$samples$sample_id[grepl("^check", v$samples$verdict)]
  p <- ggplot(d, aes(x, y, fill = dev)) +
    geom_tile(colour = colors$tile_border, linewidth = 0.25) +
    geom_point(data = d[nzchar(d$sample_specific), , drop = FALSE], size = 0.9,
               colour = "black") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-10, 10), breaks = c(-10, 0, 10),
                         labels = c("below (over-compensated)", "cohort median", "above"),
                         name = "slope, scaled MAD") +
    scale_y_discrete(drop = FALSE) +
    labs(x = "source -> receiver", y = NULL,
         title = "Residual spillover of each sample against the cohort",
         subtitle = wrap_to(paste0(
           "Dots: residuals the other samples do not share. Grey: not measured. ",
           if (length(named)) paste0("To check: ", paste(named, collapse = ", "), ".")
           else "No sample stands out.",
           if (n_all > length(keep)) paste0(" The ", length(keep), " furthest of ", n_all,
                                            " pairs are drawn.")), 9)) +
    theme_cyto(colors = colors) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.background = element_rect(fill = "grey88", colour = NA),
          legend.position = "bottom", legend.key.height = grid::unit(0.35, "lines"),
          legend.key.width = grid::unit(3.4, "lines")) +
    legend_title_on_top()
  if (length(unique(v$samples$panel)) > 1L)
    p <- p + facet_grid(panel ~ ., scales = "free_y", space = "free_y")
  safe_ggsave(outfile, plot = p, width = max(8, 0.19 * length(keep) + 3),
              height = max(4.4, 0.17 * nlevels(d$y) + 3.4), dpi = dpi, limitsize = FALSE)
  log_msg("[fig] wrote ", outfile)
  invisible(p)
}
