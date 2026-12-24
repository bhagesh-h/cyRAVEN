# SECTION 9f -- MIXED-EFFECTS ABUNDANCE MODEL FOR REPEATED MEASURES
# =============================================================================
#
# WHY. The paired tests drop donors with missing visits: the Friedman omnibus
# needs every visit, so on a longitudinal cohort with incomplete donors about half
# the samples enter it, and each pairwise signed-rank test only the donors with
# both visits. The edgeR donor block (`~ donor + group`) keeps every sample but
# cannot fit a group that is constant within a donor, and no test asked whether
# trajectories differ between groups. A generalised linear mixed model with a
# random intercept per donor uses every sample, tests time, group and their
# interaction in one model, and can take acquisition day as a second, crossed
# random effect. The form is diffcyt's GLMM (Weber et al. 2019, Commun Biol):
# binomial counts with an observation-level random intercept.
#
# THE MODEL. Per population, exclusive-label counts out of the CD45+ parent:
#
#   cbind(count, parent - count) ~ time [+ group [+ time:group]]
#                                  + (1 | donor) [+ (1 | day)] + (1 | obs)
#
# binomial, logit link. The observation-level intercept absorbs overdispersion,
# which cell counts always carry and which a plain binomial would turn into
# false positives. Each term is tested by a likelihood-ratio test against the
# model without it; BH across populations, within each term.
#
# SMALL SAMPLES. With a dozen donors the chi-squared reference for the
# likelihood ratio is anti-conservative. Simulated on a longitudinal layout (a dozen
# donors, few samples per acquisition day; 1000 null data sets per cell, three
# base frequencies, donor SD 0.6 and observation SD 0.25 on the logit), the
# share of p < 0.05 was 0.07-0.08 for the visit with a donor intercept,
# 0.09-0.11 once acquisition day was a crossed intercept, and up to 0.18 for
# the visit-by-group interaction with day. `p_bootstrap` therefore replaces
# it: the reduced and full models refitted on data simulated from the reduced
# fit (parametric bootstrap), and BH uses that p whenever it was computed.
# On the same layout with acquisition day crossed (250 null data sets, 99
# draws each) the bootstrap p rejected at 0.024-0.052 where the chi-squared p
# rejected at 0.048-0.208 on the same data. Its smallest value is
# 1 / (n_boot + 1), 0.005 at the default 199, which BH across a panel's
# populations must clear; raise --mixed-bootstrap for a finer p.

#' Fit one population's mixed model and test its terms
#'
#' @param d data frame with count, n_parent_events, time, donor, and optionally
#'   group and day
#' @param terms character, the fixed terms to test, in order
#' @param random character, random-effect columns besides `obs`
#' @param n_boot parametric-bootstrap replicates; 0 for the chi-squared p only
#' @return data frame, one row per coefficient and per tested term
#' @keywords internal
mixed_abundance_one <- function(d, terms, random = "donor", n_boot = 0L) {
  d$obs <- factor(seq_len(nrow(d)))
  form <- function(tt) stats::as.formula(paste(
    "cbind(count, n_parent_events - count) ~",
    if (length(tt)) paste(tt, collapse = " + ") else "1", "+",
    paste(sprintf("(1 | %s)", c(random, "obs")), collapse = " + ")))
  ctrl <- lme4::glmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
  warn <- character(0)
  fit <- function(tt) withCallingHandlers(
    tryCatch(lme4::glmer(form(tt), data = d, family = stats::binomial, control = ctrl),
             error = function(e) { warn <<- c(warn, conditionMessage(e)); NULL }),
    warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") })
  full <- fit(terms)
  if (is.null(full)) return(NULL)
  # A crossed intercept with about one sample per level (acquisition days,
  # mostly) cannot be told from the observation-level one. The optimiser then
  # gives one of them all the overdispersion; when it is the observation level
  # that goes to zero the Wald intervals shrink several-fold (a real subset, classical
  # monocytes: SE 0.23 -> 0.033). Such a term is dropped and the model refitted.
  obs_sd <- function(m) {
    vc <- as.data.frame(lme4::VarCorr(m))
    vc$sdcor[vc$grp == "obs"][1]
  }
  note <- character(0)
  for (extra in setdiff(random, "donor")) {
    if (!isTRUE(obs_sd(full) < 1e-4)) break
    random <- setdiff(random, extra)
    note <- c(note, sprintf(paste("%s dropped: with it the observation-level",
                                  "variance was estimated at zero, the two not separable"), extra))
    warn <- character(0)
    full <- fit(terms)
    if (is.null(full)) return(NULL)
  }
  sing <- lme4::isSingular(full)
  fe <- lme4::fixef(full)
  se <- sqrt(diag(as.matrix(stats::vcov(full))))
  coefs <- data.frame(row = "coefficient", term = names(fe), estimate = unname(fe),
                      ci_low = unname(fe - 1.96 * se), ci_high = unname(fe + 1.96 * se),
                      lrt_chisq = NA_real_, df = NA_integer_, p_lrt = NA_real_,
                      p_bootstrap = NA_real_, stringsAsFactors = FALSE)
  coefs <- coefs[coefs$term != "(Intercept)", , drop = FALSE]
  tests <- lapply(terms, function(tt) {
    # Drop the term and every interaction containing it: a main effect is
    # tested in the model without its interactions, as anova() would.
    keep <- terms[!vapply(terms, function(x) identical(x, tt) ||
                            (grepl(":", x, fixed = TRUE) &&
                             tt %in% strsplit(x, ":", fixed = TRUE)[[1]] &&
                             !grepl(":", tt, fixed = TRUE)), logical(1))]
    big <- if (grepl(":", tt, fixed = TRUE)) full else fit(c(keep, tt))
    red <- fit(keep)
    if (is.null(big) || is.null(red)) return(NULL)
    lr <- 2 * (as.numeric(stats::logLik(big)) - as.numeric(stats::logLik(red)))
    dfd <- length(lme4::fixef(big)) - length(lme4::fixef(red))
    pb <- NA_real_
    if (n_boot > 0L) {
      sims <- stats::simulate(red, nsim = n_boot)
      lrs <- vapply(sims, function(y) {
        dd <- d; dd$count <- y[, 1]
        f1 <- tryCatch(suppressWarnings(stats::update(big, data = dd)), error = function(e) NULL)
        f0 <- tryCatch(suppressWarnings(stats::update(red, data = dd)), error = function(e) NULL)
        if (is.null(f1) || is.null(f0)) NA_real_
        else 2 * (as.numeric(stats::logLik(f1)) - as.numeric(stats::logLik(f0)))
      }, numeric(1))
      lrs <- lrs[is.finite(lrs)]
      if (length(lrs)) pb <- (1 + sum(lrs >= lr)) / (length(lrs) + 1)
    }
    data.frame(row = "term", term = tt, estimate = NA_real_, ci_low = NA_real_,
               ci_high = NA_real_, lrt_chisq = round(lr, 3), df = dfd,
               p_lrt = stats::pchisq(max(lr, 0), dfd, lower.tail = FALSE),
               p_bootstrap = pb, stringsAsFactors = FALSE)
  })
  out <- rbind(coefs, do.call(rbind, Filter(Negate(is.null), tests)))
  out$n_samples <- nrow(d)
  out$n_donors <- length(unique(d$donor))
  out$random <- paste(c(random, "obs"), collapse = " + ")
  out$singular <- sing
  out$warnings <- paste(unique(c(note, warn)), collapse = "; ")
  out
}

#' Mixed-effects abundance model for repeated measures
#'
#' Per population, a binomial GLMM of exclusive-label counts out of the CD45+
#' parent with a random intercept per donor, an observation-level random
#' intercept for overdispersion and, optionally, acquisition day as a crossed
#' random effect. Tests time, a between-donor group and their interaction by
#' likelihood ratio. Uses every sample, incomplete donors included.
#'
#' @param counts output of [exclusive_label_frequencies()]
#' @param donor_of named vector, sample id to donor
#' @param time_of named vector, sample id to timepoint (the within-donor factor)
#' @param group_of named vector, sample id to a between-donor group, or NULL
#' @param day_of named vector, sample id to acquisition day, or NULL
#' @param reference_time reference level of time, or NULL for the first sorted
#' @param reference_group reference level of group, or NULL
#' @param min_cells,min_samples a population is fitted only when at least
#'   `min_samples` samples hold `min_cells` cells or more
#' @param n_boot parametric-bootstrap replicates per tested term; 0 keeps the
#'   chi-squared p only, which is anti-conservative at a dozen donors
#' @param seed RNG seed for the bootstrap; the global stream is restored
#' @return data frame, or NULL
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' # read the eight samples as four donors, each sampled on two days
#' ids <- x$samples$sample_id
#' counts <- x$freq[x$freq$population == "CD4 T cells", c("sample_id", "population", "count")]
#' counts$n_parent_events <- vapply(x$gates[counts$sample_id],
#'                                  function(g) sum(g$masks$cd45_pos), 1)
#' if (requireNamespace("lme4", quietly = TRUE)) {
#'   stats_mixed_abundance(counts,
#'                         donor_of = setNames(rep(c("P1", "P2", "P3", "P4"), each = 2), ids),
#'                         time_of = setNames(rep(c("d0", "d7"), 4), ids),
#'                         reference_time = "d0", n_boot = 19)
#' }
#' @export
stats_mixed_abundance <- function(counts, donor_of, time_of, group_of = NULL,
                                  day_of = NULL, reference_time = NULL,
                                  reference_group = NULL, min_cells = 3L,
                                  min_samples = 6L, n_boot = 199L, seed = 42L) {
  if (!requireNamespace("lme4", quietly = TRUE))
    stop("--mixed-model needs the package lme4", call. = FALSE)
  d <- qc_pass_rows(counts)
  if (is.null(d) || !nrow(d)) return(NULL)
  d$donor <- unname(donor_of[d$sample_id])
  d$time <- unname(time_of[d$sample_id])
  d <- d[!is.na(d$donor) & !is.na(d$time) & d$n_parent_events > 0, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  tl <- sort(unique(d$time))
  if (!is.null(reference_time) && reference_time %in% tl) tl <- c(reference_time, setdiff(tl, reference_time))
  if (length(tl) < 2L) return(NULL)
  d$time <- factor(d$time, levels = tl)
  terms <- "time"
  if (!is.null(group_of)) {
    d$group <- unname(group_of[d$sample_id])
    d <- d[!is.na(d$group), , drop = FALSE]
    gl <- sort(unique(d$group))
    if (!is.null(reference_group) && reference_group %in% gl) gl <- c(reference_group, setdiff(gl, reference_group))
    if (length(gl) >= 2L) {
      d$group <- factor(d$group, levels = gl)
      terms <- c("time", "group", "time:group")
    }
  }
  random <- "donor"
  if (!is.null(day_of)) {
    d$day <- unname(day_of[d$sample_id])
    if (!anyNA(d$day) && length(unique(d$day)) > 1L) random <- c("donor", "day")
  }
  d$donor <- factor(d$donor)
  if (!is.null(d$day)) d$day <- factor(d$day)

  local_draws(seed)

  res <- list()
  for (p in sort(unique(d$population))) {
    dp <- d[d$population == p, , drop = FALSE]
    if (sum(dp$count >= min_cells) < min_samples) next
    r <- mixed_abundance_one(dp, terms, random = random, n_boot = n_boot)
    if (is.null(r)) next
    r$population <- p
    res[[p]] <- r
  }
  if (!length(res)) return(NULL)
  out <- do.call(rbind, res)
  out$p_adj <- NA_real_
  pc <- if (n_boot > 0L) "p_bootstrap" else "p_lrt"
  for (tt in unique(out$term[out$row == "term"])) {
    i <- out$row == "term" & out$term == tt
    out$p_adj[i] <- stats::p.adjust(out[[pc]][i], "BH")
  }
  num <- c("estimate", "ci_low", "ci_high")
  out[num] <- lapply(out[num], function(v) signif(v, 4))
  out$p_lrt <- signif(out$p_lrt, 4); out$p_adj <- signif(out$p_adj, 4)
  rownames(out) <- NULL
  out[, c("population", "row", "term", "estimate", "ci_low", "ci_high",
          "lrt_chisq", "df", "p_lrt", "p_bootstrap", "p_adj", "n_samples",
          "n_donors", "random", "singular", "warnings")]
}
