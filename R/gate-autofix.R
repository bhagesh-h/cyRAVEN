# OBSERVATION-DRIVEN CORRECTION OF THE GATE HIERARCHY (--auto-fix-gates)
# =============================================================================
#
# THE OBSERVATION. resolve_threshold() places a cut at a density minimum. Where
# no minimum exists and no control is supplied, it falls back to a fixed
# quantile of the parent, `fallback_q = 0.90`. That number is not a measurement;
# it is an assumption that 10% of the parent is positive. Applied to the two
# gates in the hierarchy it produces a retention fixed by construction, and the
# direction of the comparison decides which artefact you get:
#
#   live_cells   live <- parent & x <  threshold     keeps exactly 90%
#   cd45_pos     cd45 <- live   & x >  threshold     keeps exactly 10%
#
# One constant, two opposite meanings, neither derived from the data. On the
# cohort that surfaced this, `live_cells` was 90.00% of its parent in 12 of 12
# samples -- range 90.00 to 90.00 -- and `cd45_pos` ranged from 10.0% to 98.6%
# depending on whether that sample happened to find a valley.
#
# WHY SKIPPING IS THE FIX, AND NOT A BETTER GUESS. A density minimum is absent
# when the data show one population, not two. In PBMC every cell is a leukocyte,
# so CD45 has no negative mode to separate; a viability dye on a healthy
# preparation has no bright dead mode. Choosing any quantile in that situation
# fabricates a boundary the data do not contain, and the fabricated boundary
# then defines the parent for every population downstream.
#
# Keeping the parent unchanged is the conservative direction for a hierarchy
# gate: it retains cells rather than discarding them, and the populations
# themselves are still discriminated by their own markers, which on this panel
# are valley-derived (CD3, CD4 and CD8 find a minimum in every sample). A gate
# that cannot discriminate should not pretend to.
#
# WHY IT IS OPT-IN. It changes every count in an affected file. That is the same
# rule --drop-unstable-events and --correct-batch follow: an analysis that
# changes a number the previous run reported is asked for, never assumed.
#
# POPULATION MARKERS ARE NOT SKIPPED, THEY BORROW. For a population marker a
# quantile fallback is a poor threshold, but skipping is not the alternative --
# "no threshold" for CD19 does not mean "every cell is a B cell". What the data
# do offer is the same marker in the other samples: every sample of a panel is on
# one pooled transform, so where most of them found a density minimum, the median
# of those minima is a measured cut on this sample's scale too. Under --peer-cuts
# (which --auto-fix-gates implies) peer_cut_replacements() below gives it to a
# sample whose own density showed no minimum; see that function for the rule
# when most samples show none. On 30 PBMC files, a side-scatter cut at the
# 90th percentile counted only the top tenth of the granulocytes in two samples.
# The replaced cut keeps its needs_review flag, its original value stays in
# derived_threshold, and each replacement is a row of gate_adjustments.csv.

#' Decide whether a hierarchy gate rests on evidence or on the fallback constant
#'
#' Separated from `apply_gate_hierarchy()` so the decision is testable on its
#' own and so the reason travels with it as text, rather than being implied by
#' a threshold silently becoming NA.
#'
#' @param source The `source` string `resolve_threshold()` returned.
#' @param enabled Whether `--auto-fix-gates` is set.
#' @return `list(skip, reason)`. `skip = TRUE` means apply no cut at this gate.
#' @keywords internal
gate_needs_autofix <- function(source, enabled = FALSE, kept = NA_real_,
                               parent = NA_real_, min_retention = 0.05) {
  # OBSERVATION 1: the threshold is the fallback constant, not a measurement.
  fabricated <- identical(source, "quantile_fallback")

  # OBSERVATION 2: the gate retains an implausible fraction of its parent,
  # WHATEVER its source said.
  #
  # A density minimum can be found in the wrong place. On the cohort that
  # surfaced this, one acquisition of 20 was the only one where a viability
  # valley was found at all, and that valley kept 140 of 79,000 cells -- 0.18%.
  # A viability gate discarding 99.8% of a PBMC preparation is not measuring
  # viability; it is a misplaced cut, and "valley" as a source does not make it
  # right. Trusting the source alone let it through.
  #
  # The damage is not confined to that sample either. The embedding equalises
  # cells per sample so panel density is comparable between groups, and that
  # equalisation is bounded by the SMALLEST sample -- so one gate collapsing to
  # 140 cells throttled all 20 samples to 140 and cost ~98% of the embedding.
  # A single bad gate is therefore a cohort-wide failure, which is the argument
  # for catching it on its result rather than only on its provenance.
  #
  # 5% is deliberately far below any plausible value rather than near it. PBMC
  # viability runs 80-99%, and a genuinely poor preparation might reach 20-30%;
  # nothing legitimate reaches 5%. The floor is there to catch a broken gate,
  # not to enforce an expectation.
  collapsed <- is.finite(kept) && is.finite(parent) && parent > 0 &&
    (kept / parent) < min_retention

  if (!fabricated && !collapsed)
    return(list(skip = FALSE, reason = NA_character_))

  why <- if (fabricated && collapsed)
    paste0("threshold is a quantile fallback AND the gate retains ",
           sprintf("%.2f%%", 100 * kept / parent), " of its parent")
  else if (fabricated)
    "threshold is a quantile fallback, so retention is fixed by the constant"
  else
    paste0("gate retains ", sprintf("%.2f%%", 100 * kept / parent),
           " of its parent, below the ", sprintf("%.0f%%", 100 * min_retention),
           " floor: the cut is misplaced whatever its source says")

  if (!enabled)
    return(list(skip = FALSE,
                reason = paste0(why, "; --auto-fix-gates would skip it")))
  list(skip = TRUE,
       reason = paste0(why, ". No cut is applied and the parent is carried ",
                       "through unchanged."))
}

#' Record one gate adjustment for gate_adjustments.csv
#' @param sample_id Sample identifier.
#' @param gate Gate name.
#' @param marker Marker the gate is placed on.
#' @param source Threshold source.
#' @param threshold The threshold that would have been applied.
#' @param action "skipped" or "kept".
#' @param reason Free text.
#' @param n_parent Events entering the gate.
#' @param n_kept Events the gate retained.
#' @return a data.frame with one row.
#' @keywords internal
gate_adjustment_row <- function(sample_id, gate, marker, source, threshold,
                                action, reason, n_parent, n_kept) {
  data.frame(sample_id = sample_id, gate = gate, marker = marker,
             threshold_source = source,
             threshold_not_applied = threshold,
             action = action,
             pct_of_parent_kept = if (is.finite(n_parent) && n_parent > 0)
               round(100 * n_kept / n_parent, 4) else NA_real_,
             reason = reason,
             stringsAsFactors = FALSE)
}

#' Population cuts to take from the other samples
#'
#' Two cases, decided per panel and marker by how many samples placed their cut
#' at a density minimum (`valley_*`, `otsu`):
#'
#' * At least `min_peers` and at least `min_peer_frac` of the samples did. The
#'   marker is then bimodal in this assay, and a sample without a minimum -- a
#'   `quantile_fallback` or a `tailgate*` cut -- takes the median of the minima.
#'   On the whole-blood cohort one sample's CD19 tail cut at 3.24, against minima
#'   between 2.28 and 2.50 elsewhere, counted 0.9% B cells where manual gating
#'   counted 5.7%.
#' * Fewer did. The other samples' cuts, fallbacks excluded, are the reference:
#'   a fallback takes their median, and a tail cut more than `z_max` robust SDs
#'   from them (MAD floored at 0.25, as for `scale_outlier`) does too.
#'
#' Cuts from a control, a config entry or a manual override are never touched.
#'
#' Peers are the samples of the same tissue when `thr` has a `group` column
#' (the run's `--tissue-column`), and across experimental groups and
#' conditions. Autofluorescence differs between tissues and cell types; lung
#' tissue and its immune cells are highly and unevenly autofluorescent (Chang
#' et al. 2023, doi:10.1152/ajplung.00317.2022; Baumann et al. 2024,
#' doi:10.1016/j.crmeth.2024.100885), so the upper limit of a negative
#' population differs too: in mouse brain, lung and spleen run together, the
#' four brains' CD11c tail cuts (0.76-0.77) were replaced by the lung and
#' spleen median (2.37) when all samples were peers, and eosinophils (CD11c
#' below) came to 0.6-2.6% of CD45+ cells instead of 0.004-0.02%. Samples that
#' are compared with each other, on the other hand, need the same cut, or the
#' cut absorbs or creates the difference being tested; OpenCyto pools the
#' stimulations and controls of one subject and visit for the cytokine gates
#' for this reason (Finak et al. 2014, doi:10.1371/journal.pcbi.1003806).
#' Samples without a tissue are peers of each other.
#'
#' Where the samples of a tissue cannot set a reference (fewer than
#' `min_peers` other cuts), the peers are all samples of the panel, and the
#' reason says so. An imperfect measured cut from other tissues is closer than
#' a tail rule on a marker that is mostly positive: in six mouse tissues with
#' one sample each, the thymus's CD4 tail cut (5.0, against 2.97 from the
#' other tissues) counted 1.3% of CD45+ cells as CD4+ CD8+ thymocytes instead
#' of 85.7%.
#'
#' @param thr Data frame with `sample_id`, `panel`, `marker`, `threshold`,
#'   `source`, one row per sample and marker, and optionally `group`, the
#'   sample's tissue.
#' @param z_max Robust z beyond which a tail cut is replaced when the marker has
#'   no majority of density minima.
#' @param min_peers Minimum number of reference cuts. Default 3, the smallest
#'   set whose median one wrong cut cannot move. On the open data, hiding a
#'   sample's own density minimum and predicting it from the median of k other
#'   samples' minima (2,578 cuts in 133 panel, marker and tissue groups) gave
#'   a median error of 0.298 asinh units for one peer, 0.262 for three and
#'   0.251-0.253 for four to six: three peers take most of the gain, and more
#'   would leave more small tissues without a reference.
#' @param min_peer_frac Minimum share of the panel's samples the reference must
#'   cover. Default 0.5: the minima are taken as the marker's shape only when
#'   at least half the samples found one. On the open data the share of
#'   samples with a minimum is U-shaped: of 179 panel and marker pairs with at
#'   least four samples, 107 lie below 0.1 or above 0.9 and 7 between 0.4 and
#'   0.6, so the limit sits where few markers are.
#' @return A data frame of replacements (`sample_id`, `panel`, `marker`,
#'   `old_threshold`, `old_source`, `threshold`, `n_peers`, `robust_z`,
#'   `reason`), or `NULL` when nothing is replaced.
#' @keywords internal
peer_cut_replacements <- function(thr, z_max = 3.5, min_peers = 3L,
                                  min_peer_frac = 0.5) {
  if (is.null(thr) || !nrow(thr)) return(NULL)
  ok <- is.finite(thr$threshold)
  measured <- (grepl("^valley", thr$source) | thr$source == "otsu") & ok
  fallback <- thr$source == "quantile_fallback"
  tail <- startsWith(thr$source, "tailgate")
  pm <- paste(thr$panel, thr$marker, sep = "\r")
  grp <- peer_group(thr)
  # NULL when the samples i cannot set a reference for sample j; otherwise a
  # list whose `row` is the replacement, or NULL when the cut is kept.
  decide <- function(j, i, across) {
    need <- max(min_peers, ceiling(min_peer_frac * length(i)))
    bimodal <- sum(measured[i]) >= need
    others <- setdiff(i, j)
    ref <- if (bimodal) thr$threshold[i][measured[i]]
           else thr$threshold[others][ok[others] & !fallback[others]]
    if (length(ref) < max(min_peers, ceiling(min_peer_frac * length(others)))) return(NULL)
    med <- stats::median(ref)
    z <- if (ok[j]) abs(thr$threshold[j] - med) / max(stats::mad(ref), 0.25) else NA_real_
    if (!bimodal && tail[j] && !(is.finite(z) && z > z_max)) return(list(row = NULL))
    reason <- if (bimodal)
      sprintf(paste("%d of %d samples found a density minimum for this marker and",
                    "this one did not (%s); replaced by the median of those minima"),
              sum(measured[i]), length(i), thr$source[j])
    else if (fallback[j])
      sprintf(paste("no density minimum, so the cut was the fallback quantile;",
                    "replaced by the median of the other %d samples' cuts"), length(ref))
    else
      sprintf(paste("tail-rule cut %.2f robust SDs from the other %d samples' cuts;",
                    "replaced by their median"), z, length(ref))
    if (across) reason <- paste0(reason, "; too few samples of its tissue (", grp[j],
                                 ") to set the cut, so the peers are the panel's samples")
    list(row = data.frame(
      sample_id = thr$sample_id[j], panel = thr$panel[j], marker = thr$marker[j],
      old_threshold = thr$threshold[j], old_source = thr$source[j], threshold = med,
      n_peers = length(ref), robust_z = round(z, 2), reason = reason,
      stringsAsFactors = FALSE))
  }
  out <- list()
  for (j in which(fallback | tail)) {
    d <- decide(j, which(pm == pm[j] & grp == grp[j]), FALSE)
    if (is.null(d) && nzchar(grp[j])) d <- decide(j, which(pm == pm[j]), TRUE)
    if (!is.null(d$row)) out[[length(out) + 1L]] <- d$row
  }
  if (length(out)) do.call(rbind, out) else NULL
}

#' Cuts within a parent to take from the other samples
#'
#' The within-parent counterpart of [peer_cut_replacements()], for the first
#' case only. Per panel, parent and marker, where at least `min_peers` and at
#' least `min_peer_frac` of the samples placed the cut at a density minimum
#' (`valley*`, `otsu`), a sample whose cut has none takes the median of those
#' minima: a tail gate or quantile (no minimum at all), or a fallback to the
#' CD45+ cut flagged for review because that cut leaves 99% of the parent on
#' one side. On open bone-marrow organoid data, CD41 within lineage-negative
#' CD235a-negative cells had a minimum in 3 of 6 samples (3.86-4.06) and a
#' tail gate at 0.56-0.73 in the others, so megakaryocytes were 1,700-2,800
#' or 44,000-54,000 per 350,000 events depending on the sample; in mouse lung
#' T cells CD4 had a minimum in 2 of 4 lungs and in every spleen, and CD4 T
#' cells were 0% in the other two lungs.
#'
#' Pair and contour channels, cuts from a background well, a control or the
#' configuration are not touched.
#' Peers are the samples of the same tissue, as for [peer_cut_replacements()],
#' and all samples of the panel where too few of them have a minimum: that
#' lung example is one tissue, where 2 of 4 minima are too few.
#' @param sr Data frame of within-parent cuts with `sample_id`, `panel`,
#'   `marker`, `within`, `threshold`, `source`, `needs_review`, and
#'   optionally `group`, the sample's tissue.
#' @inheritParams peer_cut_replacements
#' @return A data frame (`sample_id`, `panel`, `marker`, `within`,
#'   `old_threshold`, `old_source`, `threshold`, `n_peers`, `reason`), or NULL.
#' @keywords internal
peer_scoped_replacements <- function(sr, min_peers = 3L, min_peer_frac = 0.5) {
  if (is.null(sr) || !nrow(sr)) return(NULL)
  src <- as.character(sr$source)
  ok <- is.finite(sr$threshold)
  keep <- !is_pair_key(sr$marker) & !is_contour_key(sr$marker) & !is_derived_key(sr$marker)
  measured <- (grepl("^valley", src) | src == "otsu") & ok
  unsupported <- no_minimum(src) |
    (src %in% c("cd45_valley_fallback", "cd45_cut_fallback") & sr$needs_review %in% TRUE)
  pm <- paste(sr$panel, sr$within, sr$marker, sep = "\r")
  grp <- peer_group(sr)
  out <- list()
  for (j in which(keep & unsupported)) {
    across <- FALSE
    i <- which(pm == pm[j] & grp == grp[j])
    if (sum(measured[i]) < max(min_peers, ceiling(min_peer_frac * length(i))) &&
        nzchar(grp[j])) {
      i <- which(pm == pm[j]); across <- TRUE
    }
    if (sum(measured[i]) < max(min_peers, ceiling(min_peer_frac * length(i)))) next
    out[[length(out) + 1L]] <- data.frame(
      sample_id = sr$sample_id[j], panel = sr$panel[j], marker = sr$marker[j],
      within = sr$within[j], old_threshold = sr$threshold[j], old_source = src[j],
      threshold = stats::median(sr$threshold[i][measured[i]]), n_peers = sum(measured[i]),
      reason = paste0(sprintf(paste("%d of %d samples found a density minimum for this marker",
                                    "within %s and this one did not (%s); replaced by the",
                                    "median of those minima"),
                              sum(measured[i]), length(i), sr$within[j], src[j]),
                      if (across) paste0("; too few of them in its tissue (", grp[j],
                                         "), so the peers are the panel's samples")),
      stringsAsFactors = FALSE)
  }
  if (length(out)) do.call(rbind, out) else NULL
}

#' The tissue of each sample, from the sample sheet
#' @param smap sample sheet, or NULL.
#' @param column name of the tissue column.
#' @return named character vector (sample_id -> tissue) over the samples that
#'   have one, or NULL where the column is missing or empty.
#' @keywords internal
sample_tissues <- function(smap, column = "tissue") {
  if (is.null(smap) || !all(c("sample_id", column) %in% names(smap))) return(NULL)
  g <- as.character(smap[[column]]); k <- !is.na(g) & nzchar(g)
  if (any(k)) stats::setNames(g[k], as.character(smap$sample_id[k]))
}

#' The tissue a sample's peers are taken from
#' @param d data frame, with or without a `group` column.
#' @return character vector, "" where there is no group.
#' @keywords internal
peer_group <- function(d) {
  g <- if ("group" %in% names(d)) as.character(d$group) else rep("", nrow(d))
  g[is.na(g)] <- ""
  g
}

#' Position of each sample and marker in the per-sample threshold rows
#'
#' @param thr_rows list of one-row data frames carrying `sample_id` and
#'   `marker`, as the pipeline collects them.
#' @return integer positions named "<sample_id>\\r<marker>".
#' @keywords internal
thr_row_index <- function(thr_rows) {
  if (!length(thr_rows)) return(integer(0))
  setNames(seq_along(thr_rows), vapply(thr_rows, function(r)
    paste(r$sample_id[1], r$marker[1], sep = "\r"), character(1)))
}
