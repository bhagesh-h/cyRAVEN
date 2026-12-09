# Flow cytometry terms

The terms the rest of the documentation uses. Nothing here is specific
to cyRAVEN.

## Events and markers

| Term | Meaning |
|----|----|
| Event | one crossing of the laser beam: one row of numbers in an FCS file. Usually one cell; can be a clump (doublet) or debris |
| Marker | a protein detected by a fluorescent antibody; one channel per marker |
| Channel | one measured value per event: a marker, scatter, or Time |
| `$PnN`, `$PnS` | FCS keywords: detector name (`FITC-A`) and stain description (`CD3`). cyRAVEN names markers from `$PnS` |
| Panel | the set of markers stained together |
| Compensation | removing one dye’s signal from other dyes’ detectors, using the spillover matrix (`$SPILLOVER`) |
| Unmixing | the spectral-cytometer equivalent; unmixed files carry no spillover matrix |
| FMO | fluorescence-minus-one: the panel without one antibody, showing where that channel’s negatives end |

![Cells queueing single file through a stream, one crossing the laser at
a time, each crossing producing one row of
numbers](images/fluidics-single-file.png)

![A single cell, a doublet and a fragment of debris all cross the beam
and all produce one identical-looking row](images/event-vs-cell.png)

## Cuts and directions

A marker’s brightness usually shows two peaks: cells without it
(negative) and with it (positive). The cut goes in the dip between them.

![A bimodal brightness distribution with the cut placed in the dip
between the negative and positive
humps](images/two-humps-and-the-cut.png)

| In the config  | Meaning                                  | Written as    |
|----------------|------------------------------------------|---------------|
| `above`        | brighter than the cut                    | CD15+         |
| `below`        | dimmer than the cut                      | CD15-         |
| `intermediate` | between the cut and a second, higher dip | CD14 dim, mid |

All conditions of a population must hold together. Staining strength
varies between tubes, so the dip moves; cyRAVEN finds it in each sample
(`thresholds_used.csv`). Where there is no dip it uses a tail gate,
drawn red in `gating_qc.png`.

![One fixed cut applied to two samples lands inside a population in the
second; a per-sample cut sits in each sample's own
dip](images/valley-vs-fixed-cut.png)

## Scatter

| Channel | Measures | Used for |
|----|----|----|
| FSC (forward scatter) | size | debris removal (dip in log10 FSC-A) |
| SSC (side scatter) | internal granularity | a population condition, e.g. `SSC-A: above` for granulocytes |

Scatter is not used in the UMAP: its range would arrange cells by size
rather than by marker.

![Scatter of FSC against SSC with debris, lymphocytes, monocytes and
granulocytes occupying separate regions](images/fsc-ssc-populations.png)

## Pulse suffixes

| Suffix | Pulse value |
|--------|-------------|
| `-A`   | area        |
| `-H`   | height      |
| `-W`   | width       |

A doublet’s pulse is longer: area about doubles while height barely
changes. cyRAVEN keeps events whose FSC-H:FSC-A ratio is above the
sample’s median minus 3 MAD. A doublet of a T cell and a B cell would
otherwise read as one CD3+ CD19+ cell.

![One pulse annotated with its area, its height and its
width](images/pulse-a-h-w.png)

![One cell gives a narrow pulse; two cells stuck together give a wider
one, which is how a doublet is caught](images/doublet-vs-singlet.png)

## Gating hierarchy

All events → scatter gate (no debris) → singlets → live cells → CD45+ →
populations. A wrong cut early is wrong in everything below it, so check
the broad lineages (T cells, B cells, monocytes, granulocytes) before
subsets.

![A funnel narrowing from all events through single cells and live cells
to CD45 positive and then to individual
lineages](images/gating-hierarchy.png)

## Statistics terms

| Term | Meaning |
|----|----|
| Frequency | a population as a percent of CD45+ cells |
| Absolute count | cells per microlitre of blood, measured with beads or a blood count |
| Cliff’s delta | effect size from -1 to 1: 0.5 means one group was higher in three quarters of sample pairs |
| BH | Benjamini-Hochberg adjustment for testing many populations |
| LOD, LOQ | limits of detection (20 events) and quantification (50 events) |
| MFI | median fluorescence intensity |
