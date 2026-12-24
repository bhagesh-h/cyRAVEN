# 1. FEATURE SELECTION
# =============================================================================

#' Choose the markers that define the embedding space
#'
#' WHAT: returns the subset of available markers to use as UMAP input features.
#' WHY:  the embedding must be driven by lineage/phenotype identity, not by
#'       (a) scatter channels, which encode size/granularity and are already
#'       used for gating, (b) the viability dye, whose variation is technical,
#'       (c) height/width channels, which are redundant duplicates of area and
#'       would double-weight every marker, or (d) time. The original template
#'       selected features by channel-name regex and so retained 26 redundant
#'       height channels -- the single largest cause of its uninformative UMAP.
#'
#' @param marker_cols named integer vector: marker symbol -> column index
#'   (AREA channels only, as produced by the reading module).
#' @param prefer character vector of preferred lineage markers; those present
#'   are used. If none of them are present, falls back to all eligible markers.
#' @param exclude character vector of marker symbols to drop unconditionally
#'   (e.g. the detected viability marker).
#' @param lineage_only logical; if FALSE, every eligible marker is used.
#' @return character vector of marker symbols, in stable sorted order.
#' @examples
#' select_umap_features(c(CD3 = 1, CD4 = 2, CD8 = 3, Viability = 4),
#'                      prefer = c("CD3", "CD4", "CD8"), exclude = "Viability")
#' @export
select_umap_features <- function(marker_cols, prefer = NULL, exclude = NULL,
                                 lineage_only = TRUE) {
  avail <- names(marker_cols)
  # structural / technical channels are never features
  drop_pat <- "^FSC|^SSC|^Time|Time Stamp|^Event|Width$|Height$|-H$|-W$"
  eligible <- avail[!grepl(drop_pat, avail, ignore.case = TRUE)]
  if (length(exclude)) eligible <- setdiff(eligible, exclude)

  if (lineage_only && length(prefer)) {
    feats <- intersect(prefer, eligible)
    missing <- setdiff(prefer, eligible)
    if (length(missing))
      message("[features] requested lineage markers absent from this panel: ",
              paste(missing, collapse = ", "))
    if (length(feats) < 2L) {
      warning("[features] fewer than 2 preferred lineage markers present; ",
              "falling back to all ", length(eligible), " eligible markers")
      feats <- eligible
    }
  } else {
    feats <- eligible
  }
  sort(unique(feats))
}

# =============================================================================
# 2. BALANCED SUBSAMPLING
# =============================================================================

#' Draw a size-balanced subsample of gated cells across samples
#'
#' WHAT: returns row indices, per sample, capped so no sample dominates.
#' WHY:  event counts differ by orders of magnitude between files. Embedding all
#'       cells lets the largest file dictate the manifold and makes "sample"
#'       structure indistinguishable from acquisition depth. Drawing about the
#'       same number from each sample makes the shared embedding comparable
#'       between samples.
#'
#' WHY THE LOWER QUARTILE AND NOT THE SMALLEST SAMPLE. The level used to be the
#' smallest sample's count, so one sample with few cells shrank every other
#' sample to its size. On one cohort a sample with 393 CD45+ cells cut a map that
#' could have held 59,000 cells down to 5,895, and the populations on it broke
#' into sparse specks. The level is now the lower quartile of the counts: no
#' sample contributes more than it, so none dominates, and the quarter of samples
#' below it contribute every cell they have.
#'
#' @param n_per_sample named integer vector: sample_id -> number of gated cells.
#' @param cap maximum cells to take from any one sample.
#' @param equalise if TRUE, take min(cap, lower quartile of N) from every sample,
#'   or all of a sample's cells where it has fewer; if FALSE, take min(cap, N)
#'   per sample.
#' @param total_cap optional overall ceiling on embedded cells; the per-sample
#'   allowance is reduced proportionally if the total would exceed it.
#' @return named integer vector: sample_id -> number of cells to draw.
#' @examples
#' set.seed(1)
#' plan_subsample(c(S01 = 5000, S02 = 800, S03 = 12000), cap = 2000)
#' @export
plan_subsample <- function(n_per_sample, cap = 20000L, equalise = TRUE,
                           total_cap = NULL) {
  n_per_sample <- n_per_sample[n_per_sample > 0]
  if (!length(n_per_sample)) stop("no sample has any gated cells to embed")
  take <- if (equalise) {
    level <- min(cap, floor(stats::quantile(n_per_sample, 0.25, names = FALSE)))
    pmin(level, n_per_sample)
  } else {
    pmin(cap, n_per_sample)
  }
  names(take) <- names(n_per_sample)
  if (!is.null(total_cap) && sum(take) > total_cap) {
    # The scaled counts FIRST: pmax() takes its attributes from its first
    # argument, and with the bare 1L first every sample name was dropped. Each
    # caller then looks its sample up by name, so whenever the total cap applied
    # -- 35 demo samples at explore's default 6,000 cells each against its
    # 150,000 cap -- every lookup failed and explore mode stopped with
    # "subscript out of bounds".
    # WATER-FILLING, not proportional scaling. Scaling every sample by the same
    # factor also cut the samples below the equalising level, so a sample with
    # fewer cells than the others got proportionally fewer than the new level
    # (14,058 CD45+ cells -> 4,957 embedded while the rest got 7,052). The level L
    # is the largest with sum(min(take, L)) <= total_cap; every sample takes
    # min(its share, L), so equal numbers stay equal and smaller ones are kept.
    lv <- sort(unique(c(0, take)))
    tot <- vapply(lv, function(L) sum(pmin(take, L)), numeric(1))
    k <- max(which(tot <= total_cap))
    L <- if (k < length(lv)) {
      rest <- take > lv[k]
      lv[k] + floor((total_cap - tot[k]) / sum(rest))
    } else lv[k]
    take <- pmax(pmin(take, L), 1L)
    message("[subsample] total cap ", total_cap, " applied -> at most ",
            max(take), " cells/sample")
  }
  as.integer(take) -> v; names(v) <- names(take); v
}

#' Sample row indices reproducibly
#' @param gated_idx Integer indices of gated cells.
#' @param n_take Number of cells to draw.
#' @param seed Random seed. The RNG stream is restored afterwards, so this cannot perturb later sampling. Default `1L`.
#' @return integer vector of selected indices into the per-sample gated index set
#' @keywords internal
draw_subsample <- function(gated_idx, n_take, seed = 1L) {
  local_draws(seed)
  if (length(gated_idx) <= n_take) return(gated_idx)
  sort(sample(gated_idx, n_take))
}

# =============================================================================
# 2b. DENSITY-AWARE SUBSAMPLING
# =============================================================================
#
# WHY AN ALTERNATIVE TO UNIFORM DRAWING EXISTS. The uniform draw above is correct
# for the question "what does this sample look like": it reproduces the
# composition, so the embedding shows the cohort in the proportions it actually
# has. It is the wrong draw for the question `--cluster` asks.
#
# A population at 0.3% contributes about 60 cells out of 20,000. That is enough
# to be a smudge and not enough to be a cluster, so the unsupervised cross-check
# cannot recover it, and `cluster_gate_agreement()` cannot report a population
# the specification missed. README section 4.6 names finding exactly that as the
# purpose of the check, which makes the sampling the binding constraint on the
# package's own falsification claim for rare populations.
#
# WHAT THIS DOES INSTEAD. Each cell is weighted by the inverse of the local
# density of the cells around it in marker space, so cells in sparse regions are
# more likely to be drawn. This is the principle behind geometric sketching (Hie
# et al. 2019, Cell Syst 8:483) and density-dependent downsampling as SPADE uses
# it, implemented here by a distance-to-k-th-neighbour estimate rather than by
# adding a dependency.
#
# WHAT IT COSTS, AND WHY IT IS OPT-IN. The embedded set is no longer a random
# sample of the sample, so any quantity computed from `cells_umap.csv` without
# reweighting is biased toward rare populations. The frequencies, the MFI tables
# and every test are unaffected, because none of them read the embedded subset:
# they are computed per sample from all gated events. What changes is which cells
# appear in the UMAP, and therefore every embedding figure. `sampling_weight` is
# written alongside so anything derived from the embedded cells can be weighted
# back to the true composition.

#' Inverse-density sampling weights in marker space
#'
#' The k-nearest-neighbour density estimate in d dimensions is
#' f = k / (n V_d r_k^d), with r_k the distance to the k-th neighbour, so the
#' inverse density is proportional to r_k^d. That, not r_k, is the weight:
#' r_k alone is the d-th root of the inverse density, which with 13 markers
#' would draw a population 100 times sparser only 1.4 times more often. The
#' estimate's relative error is about 1/sqrt(k) whatever d is, because r_k^d is
#' a volume. Weights are returned scaled so their largest is 1.
#' Distances are computed on a bounded random reference subset rather than
#' between all pairs, which makes the cost linear in cells rather than quadratic.
#'
#' @param X numeric matrix of features, one row per cell
#' @param k neighbour rank used for the density estimate
#' @param n_ref reference cells the distances are measured against
#' @param seed seed for the local RNG stream, which is restored on exit
#' @return numeric vector of non-negative weights, one per row of `X`
#' @examples
#' set.seed(1)
#' # 1000 common and 20 rare cells: the rare ones get larger weights
#' X <- rbind(matrix(rnorm(2000), ncol = 2), matrix(rnorm(40, 8), ncol = 2))
#' w <- density_weights(X)
#' tapply(w, rep(c("common", "rare"), c(1000, 20)), median)
#' @export
density_weights <- function(X, k = 20L, n_ref = 2000L, seed = 1L) {
  if (is.null(X) || !nrow(X)) return(numeric(0))
  n <- nrow(X)
  if (n <= k + 1L) return(rep(1, n))

  local_draws(seed)

  # Scale each feature to unit MAD so one wide channel does not define the
  # geometry on its own, which is the same reason the embedding standardises.
  X <- as.matrix(X)
  s <- apply(X, 2, function(v) max(stats::mad(v, na.rm = TRUE), 1e-6))
  X <- sweep(X, 2, s, "/")
  X[!is.finite(X)] <- 0

  ref <- X[sample.int(n, min(n, as.integer(n_ref))), , drop = FALSE]
  kk <- min(as.integer(k), nrow(ref))

  # Blocked, because an n x n_ref distance matrix at 200,000 cells is 3 GB.
  w <- numeric(n)
  step <- max(1L, floor(2e6 / max(1L, nrow(ref))))
  # Only the block-to-reference distances are needed; dist() of the stacked
  # rows also computed block-to-block and reference-to-reference ones and threw
  # them away. |x - r|^2 = |x|^2 + |r|^2 - 2 x.r, clamped at 0 against rounding.
  rsq <- rowSums(ref^2)
  for (from in seq(1L, n, by = step)) {
    to <- min(n, from + step - 1L)
    xb <- X[from:to, , drop = FALSE]
    d <- sqrt(pmax(outer(rowSums(xb^2), rsq, "+") - 2 * (xb %*% t(ref)), 0))
    w[from:to] <- apply(d, 1, function(r) sort(r, partial = kk)[kk])
  }
  w[!is.finite(w) | w < 0] <- 0
  # r_k^d on the log scale, normalised, so 13 dimensions cannot overflow
  pos <- w > 0
  if (any(pos)) {
    lw <- ncol(X) * log(w[pos])
    w[pos] <- exp(lw - max(lw))
  }
  w
}

#' Inclusion probabilities proportional to a weight, for a fixed sample size
#'
#' pi_i = min(1, c w_i), with c chosen so the pi sum to `n` (cells whose
#' weight would exceed 1 are taken with certainty and c is re-solved on the
#' rest). The design of probability-proportional-to-size sampling.
#' @param w non-negative weights.
#' @param n sample size.
#' @return inclusion probabilities, summing to `n`.
#' @keywords internal
pps_inclusion <- function(w, n) {
  pi <- numeric(length(w)); free <- w > 0
  repeat {
    m <- n - sum(pi == 1)
    c <- m / sum(w[free & pi < 1])
    new1 <- free & pi < 1 & c * w >= 1
    if (!any(new1)) break
    pi[new1] <- 1
  }
  pi[free & pi < 1] <- c * w[free & pi < 1]
  pmin(pi, 1)
}

#' Draw a subsample that preserves sparse regions of marker space
#'
#' @param gated_idx Integer indices of gated cells.
#' @param X feature matrix for those cells, in the same row order
#' @param n_take Number of cells to draw.
#' @param seed Random seed. The stream is restored afterwards.
#' @param k neighbour rank for [density_weights()]
#' @return list(idx = drawn indices, weight = sampling weight per drawn cell)
#' @examples
#' set.seed(1)
#' X <- rbind(matrix(rnorm(2000), ncol = 2), matrix(rnorm(40, 8), ncol = 2))
#' d <- draw_subsample_rare(seq_len(nrow(X)), X, n_take = 200)
#' sum(d$idx > 1000)  # rare cells among the 200 drawn, of 20
#' @export
draw_subsample_rare <- function(gated_idx, X, n_take, seed = 1L, k = 20L) {
  if (length(gated_idx) <= n_take)
    return(list(idx = gated_idx, weight = rep(1, length(gated_idx))))

  local_draws(seed)

  w <- density_weights(X, k = k, seed = seed)
  if (!length(w) || all(w <= 0)) {
    idx <- sort(sample(gated_idx, n_take))
    return(list(idx = idx, weight = rep(1, length(idx))))
  }
  # A floor on the weight, so no cell is unreachable and the draw remains a
  # sample of the whole gate rather than of its outskirts only.
  p <- w + stats::quantile(w[w > 0], 0.05, names = FALSE)
  # FIXED-SIZE SAMPLING WITH KNOWN INCLUSION PROBABILITIES. sample(prob =)
  # without replacement draws successively, and its inclusion probability is not
  # n p_i / sum(p) once that approaches 1, which the sparse cells' do; the
  # Horvitz-Thompson weights computed from it were then wrong exactly where the
  # draw is meant to work. Instead: pi_i = min(1, c p_i) summing to n_take, and
  # randomised systematic sampling (Madow 1949; Hartley and Rao 1962), which
  # takes exactly n_take cells with inclusion probabilities exactly pi_i. This is
  # density-dependent downsampling as SPADE does it (Qiu et al. 2011), with the
  # sample size fixed.
  pi <- pps_inclusion(p, n_take)
  ord <- sample.int(length(pi))
  cum <- cumsum(pi[ord])
  u <- stats::runif(1)
  pts <- pmin(u + seq(0, n_take - 1), cum[length(cum)])
  pick <- ord[findInterval(pts, c(0, cum), left.open = TRUE)]
  pick <- sort(unique(pick))
  # The weight to reweight BY is the reciprocal of the inclusion probability,
  # normalised so an unbiased draw would give 1 throughout.
  wt <- 1 / pi[pick]; wt <- wt / stats::median(wt)
  list(idx = gated_idx[pick], weight = wt)
}

# =============================================================================
