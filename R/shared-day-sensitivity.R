# SECTION 10f -- SHARED-DAY SENSITIVITY TEST
# =============================================================================
#
# WHAT IT ASKS. How much of a group difference survives when each sample is
# compared only with reference samples acquired on the same day? Where batch and
# group are confounded the main tests compare samples acquired months apart,
# and a difference between them is partly the instrument's. Restricting to days
# that hold both groups removes the day from the comparison at the price of
# samples (Leek et al. 2010, Nat Rev Genet: a batch effect correlated with the
# outcome leads to wrong conclusions).
#
# WHY VAN ELTEREN. It is the Wilcoxon rank-sum test stratified by a blocking
# factor: ranks are taken within each day, and each day's rank sum is weighted
# by 1/(n_day + 1), so a day with many samples does not dominate. Its p-value is
# taken by permuting group labels within days, exactly when the arrangements are
# few enough to enumerate, by a seeded Monte Carlo otherwise: days hold two to
# four samples, where the normal approximation is poor.
#
# WHY IT SAYS "NOT SEPARABLE". A group that shares no day with the reference
# has no stratum at all. That is a finding about the
# design, stated as such, not a missing value.
#
# WHAT IT IS NOT. A sensitivity analysis beside the main tests, never a
# replacement: it discards every sample on a day without the other group. On a
# repeated-measures design samples within a day are not independent, so it is
# not run there.

#' Stratified rank-sum statistic (van Elteren)
#'
#' @param y values
#' @param is_g logical, TRUE for the tested group
#' @param stratum stratum label per value
#' @return the weighted sum over strata of (rank sum of the group - its expectation)
#' @keywords internal
van_elteren_stat <- function(y, is_g, stratum) {
  tot <- 0
  for (s in unique(stratum)) {
    i <- stratum == s
    n <- sum(i); n1 <- sum(is_g[i])
    if (n1 == 0L || n1 == n) next
    r <- rank(y[i])
    tot <- tot + (sum(r[is_g[i]]) - n1 * (n + 1) / 2) / (n + 1)
  }
  tot
}

#' Van Elteren test with a within-stratum permutation p-value
#'
#' @param y,is_g,stratum see [van_elteren_stat()]
#' @param n_perm Monte Carlo permutations when exact enumeration exceeds
#'   `max_exact` arrangements
#' @param max_exact the most arrangements enumerated exactly
#' @return list(stat, p, method, min_p); `min_p` is the smallest p any
#'   arrangement of these strata can give
#' @keywords internal
van_elteren_test <- function(y, is_g, stratum, n_perm = 9999L, max_exact = 20000L) {
  obs <- van_elteren_stat(y, is_g, stratum)
  st <- unique(stratum)
  idx <- lapply(st, function(s) which(stratum == s))
  n1 <- vapply(idx, function(i) sum(is_g[i]), integer(1))
  n_arr <- prod(vapply(seq_along(idx), function(k) choose(length(idx[[k]]), n1[k]), numeric(1)))
  draw_stat <- function(assign) {
    g <- rep(FALSE, length(y))
    for (k in seq_along(idx)) g[idx[[k]][assign[[k]]]] <- TRUE
    van_elteren_stat(y, g, stratum)
  }
  tol <- 1e-9 * max(1, abs(obs))
  if (n_arr <= max_exact) {
    combs <- lapply(seq_along(idx), function(k)
      utils::combn(length(idx[[k]]), n1[k], simplify = FALSE))
    grid <- expand.grid(lapply(combs, seq_along))
    null <- apply(grid, 1L, function(row)
      draw_stat(lapply(seq_along(combs), function(k) combs[[k]][[row[k]]])))
    mx <- max(abs(null))
    return(list(stat = obs, p = mean(abs(null) >= abs(obs) - tol), method = "exact",
                min_p = mean(abs(null) >= mx - 1e-9 * max(1, mx))))
  }
  null <- vapply(seq_len(n_perm), function(b)
    draw_stat(lapply(seq_along(idx), function(k) sample.int(length(idx[[k]]), n1[k]))),
    numeric(1))
  list(stat = obs, p = (1 + sum(abs(null) >= abs(obs) - tol)) / (n_perm + 1),
       method = paste0("monte_carlo_", n_perm), min_p = 1 / (n_perm + 1))
}

#' Group differences restricted to acquisition days that hold both groups
#'
#' For each group against the reference and each population: the van Elteren
#' test over the days holding both, the median of within-day differences
#' (group minus reference), the median of all differences without
#' stratification for comparison, and the smallest p the days' arrangements can
#' give at all (with three days of one control each, 0.125). BH across populations within a comparison. A
#' group sharing no day with the reference gets one row saying so.
#'
#' @param freq population frequency table
#' @param day_of named vector, sample id to acquisition day
#' @param group_of named vector, sample id to group
#' @param reference reference group
#' @param n_perm,max_exact see [van_elteren_test()]
#' @param seed RNG seed; the global stream is restored on exit
#' @return data frame, or NULL when there is nothing to compare
#' @export
stats_shared_day_sensitivity <- function(freq, day_of, group_of, reference,
                                         n_perm = 9999L, max_exact = 20000L,
                                         seed = 42L) {
  if (is.null(freq) || !nrow(freq) || is.null(group_of) || is.null(reference))
    return(NULL)
  am <- abundance_measure(freq)
  d <- qc_pass_rows(freq)
  d <- d[is.finite(d[[am$col]]), , drop = FALSE]
  d$group <- unname(group_of[d$sample_id])
  d$day <- unname(day_of[d$sample_id])
  d <- d[!is.na(d$group) & !is.na(d$day), , drop = FALSE]
  if (!reference %in% d$group) return(NULL)
  others <- setdiff(sort(unique(d$group)), reference)
  if (!length(others)) return(NULL)

  had <- exists(".Random.seed", .GlobalEnv)
  old <- if (had) get(".Random.seed", .GlobalEnv) else NULL
  on.exit({
    if (had) assign(".Random.seed", old, .GlobalEnv)
    else if (exists(".Random.seed", .GlobalEnv)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)

  pair_diffs <- function(a, b) as.vector(outer(a, b, "-"))
  out <- list()
  for (g in others) {
    dg <- d[d$group %in% c(g, reference), , drop = FALSE]
    smp <- unique(dg[, c("sample_id", "group", "day")])
    shared <- intersect(smp$day[smp$group == g], smp$day[smp$group == reference])
    n_g_all <- sum(smp$group == g); n_r_all <- sum(smp$group == reference)
    if (!length(shared)) {
      out[[length(out) + 1L]] <- data.frame(
        comparison = paste(g, "vs", reference), population = NA_character_,
        measure = am$label, n_days = 0L, n_group = 0L, n_reference = 0L,
        n_group_all = n_g_all, n_reference_all = n_r_all,
        diff_shared_days = NA_real_, diff_all_samples = NA_real_,
        p_shared_days = NA_real_, p_adj = NA_real_, min_attainable_p = NA_real_,
        method = NA_character_,
        note = sprintf("not separable from acquisition date: %s shares no day with %s",
                       g, reference), stringsAsFactors = FALSE)
      next
    }
    rows <- lapply(sort(unique(dg$population)), function(p) {
      x <- dg[dg$population == p, , drop = FALSE]
      xs <- x[x$day %in% shared, , drop = FALSE]
      is_g <- xs$group == g
      if (sum(is_g) < 1L || sum(!is_g) < 1L) return(NULL)
      within <- unlist(lapply(shared, function(s)
        pair_diffs(xs[[am$col]][is_g & xs$day == s], xs[[am$col]][!is_g & xs$day == s])))
      tt <- van_elteren_test(xs[[am$col]], is_g, xs$day, n_perm = n_perm,
                             max_exact = max_exact)
      data.frame(comparison = paste(g, "vs", reference), population = p,
                 measure = am$label, n_days = length(shared),
                 n_group = sum(is_g), n_reference = sum(!is_g),
                 n_group_all = sum(x$group == g), n_reference_all = sum(x$group == reference),
                 diff_shared_days = signif(stats::median(within), 4),
                 diff_all_samples = signif(stats::median(pair_diffs(
                   x[[am$col]][x$group == g], x[[am$col]][x$group == reference])), 4),
                 p_shared_days = signif(tt$p, 4), p_adj = NA_real_,
                 min_attainable_p = signif(tt$min_p, 3), method = tt$method,
                 note = if (tt$min_p > 0.05)
                   sprintf("no arrangement of these days can give p below %.3g", tt$min_p)
                   else "", stringsAsFactors = FALSE)
    })
    r <- do.call(rbind, Filter(Negate(is.null), rows))
    if (!is.null(r) && nrow(r)) {
      r$p_adj <- signif(stats::p.adjust(r$p_shared_days, "BH"), 4)
      out[[length(out) + 1L]] <- r
    }
  }
  if (!length(out)) return(NULL)
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}
