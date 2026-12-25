# Population cuts to take from the other samples

Two cases, decided per panel and marker by how many samples placed their
cut at a density minimum (`valley_*`, `otsu`):

## Usage

``` r
peer_cut_replacements(thr, z_max = 3.5, min_peers = 3L, min_peer_frac = 0.5)
```

## Arguments

- thr:

  Data frame with `sample_id`, `panel`, `marker`, `threshold`, `source`,
  one row per sample and marker, and optionally `group`, the sample's
  tissue.

- z_max:

  Robust z beyond which a tail cut is replaced when the marker has no
  majority of density minima.

- min_peers:

  Minimum number of reference cuts. Default 3, the smallest set whose
  median one wrong cut cannot move. On the open data, hiding a sample's
  own density minimum and predicting it from the median of k other
  samples' minima (2,578 cuts in 133 panel, marker and tissue groups)
  gave a median error of 0.298 asinh units for one peer, 0.262 for three
  and 0.251-0.253 for four to six: three peers take most of the gain,
  and more would leave more small tissues without a reference.

- min_peer_frac:

  Minimum share of the panel's samples the reference must cover. Default
  0.5: the minima are taken as the marker's shape only when at least
  half the samples found one. On the open data the share of samples with
  a minimum is U-shaped: of 179 panel and marker pairs with at least
  four samples, 107 lie below 0.1 or above 0.9 and 7 between 0.4 and
  0.6, so the limit sits where few markers are.

## Value

A data frame of replacements (`sample_id`, `panel`, `marker`,
`old_threshold`, `old_source`, `threshold`, `n_peers`, `robust_z`,
`reason`), or `NULL` when nothing is replaced.

## Details

- At least `min_peers` and at least `min_peer_frac` of the samples did.
  The marker is then bimodal in this assay, and a sample without a
  minimum, a `quantile_fallback` or a `tailgate*` cut, takes the median
  of the minima. On the whole-blood cohort one sample's CD19 tail cut at
  3.24, against minima between 2.28 and 2.50 elsewhere, counted 0.9% B
  cells where manual gating counted 5.7%.

- Fewer did. The other samples' cuts, fallbacks excluded, are the
  reference: a fallback takes their median, and a tail cut more than
  `z_max` robust SDs from them (MAD floored at 0.25, as for
  `scale_outlier`) does too.

Cuts from a control, a config entry or a manual override are never
touched.

Peers are the samples of the same tissue when `thr` has a `group` column
(the run's `--tissue-column`), and across experimental groups and
conditions. Autofluorescence differs between tissues and cell types;
lung tissue and its immune cells are highly and unevenly autofluorescent
(Chang et al. 2023, doi:10.1152/ajplung.00317.2022; Baumann et al. 2024,
doi:10.1016/j.crmeth.2024.100885), so the upper limit of a negative
population differs too: in mouse brain, lung and spleen run together,
the four brains' CD11c tail cuts (0.76-0.77) were replaced by the lung
and spleen median (2.37) when all samples were peers, and eosinophils
(CD11c below) came to 0.6-2.6% of CD45+ cells instead of 0.004-0.02%.
Samples that are compared with each other, on the other hand, need the
same cut, or the cut absorbs or creates the difference being tested;
OpenCyto pools the stimulations and controls of one subject and visit
for the cytokine gates for this reason (Finak et al. 2014,
doi:10.1371/journal.pcbi.1003806). Samples without a tissue are peers of
each other.

Where the samples of a tissue cannot set a reference (fewer than
`min_peers` other cuts), the peers are all samples of the panel, and the
reason says so. An imperfect measured cut from other tissues is closer
than a tail rule on a marker that is mostly positive: in six mouse
tissues with one sample each, the thymus's CD4 tail cut (5.0, against
2.97 from the other tissues) counted 1.3% of CD45+ cells as CD4+ CD8+
thymocytes instead of 85.7%.
