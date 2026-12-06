# Step 5. Which datasets and enrichment classes drive the network

This folder checks how much single PRIDE projects, and projects with enrichment, contribute to the
PTM events and the Leiden clusters of the MoDPA network. It answers reviewer 2's concern that a
handful of enrichment or affinity-proteomics datasets dominate the clusters.

## Current analysis: `cluster-dataset-shares.ipynb`

Runs on the network used in the manuscript: input `2-VAE-code/2026-11-27-noffpe2/original.pkl.gz`
(7,398 PTM events x 1,924 runs), clusters
`2-VAE-code/2026-11-27-noffpe2/64d-REF/20261127-1955-s546501087-wonderful_greider/20261127-cosine-Leiden-clusters.csv`.
Enrichment classes come from the `Enrichment_broad_category` column of
`SuppData1-Reprocessed-projects-20261202.csv` (repository root); the project of a run is the part of the
run name before `_`.

Open the notebook in the `MoDPA-env` environment, with this folder as working directory, and run
the cells in order (about one minute). It uses polars; pandas is used only to read the pickled
input matrix. Parameters at the top: `MIN_SIZE` (smallest cluster reported, 20 PTM events),
`N_RANDOM` (random node sets per cluster size, 1,000) and `SEED` (42).

A PTM event is *detected* in a run when its occupancy is not missing. All shares are shares of
detections.

Outputs, in `results-noffpe/`:

| File | Content |
| --- | --- |
| `input-composition.csv` | per enrichment class: projects and runs in the input, detections and their share, and projects of that class in SuppData1 |
| `cluster-class-shares.csv` | per cluster (and for all network and all input PTM events): share of detections from each enrichment class, pooled over the cluster (`pooled_*`) and median over its PTM events (`median_*`) |
| `cluster-dominance.csv` | per cluster: largest and second project with their shares, the largest project's class, the number of projects needed for half of the detections, the number of projects with any detection, the median over PTM events of their own largest-project share, the largest-project share of random sets of network PTM events of the same size (mean, 95th percentile) and the fraction of random sets at least as concentrated (`p_top_share`, add-one correction), and the five most frequent genes |
| `cluster-project-shares.csv` | long table: share of each project in each reported cluster |

## Enriched and non-enriched datasets: `enriched-vs-nonenriched.ipynb`

Answers reviewer 1, comment 3, on the same input. A run is *enriched* when the
`Enrichment_broad_category` of its project is in `ENRICHED` (peptide-level or protein-level
enrichment); all other runs count as non-enriched. The class is assigned per project, so every run
of a project gets the same class. Since the revision of Supplementary Data 1 on 2026-12-01, every
project is non-enriched, peptide-level enriched or protein-level enriched; earlier versions also
had a class Other (no enrichment method recorded), which this notebook counted as non-enriched.
The outputs in `results-noffpe/` were last made after that revision.
The notebook counts, for every PTM event, the enriched and non-enriched runs in which it is
detected, groups the PTM events into enriched only, both and non-enriched only, repeats this for
the PTM events and edges of the network, draws the figure of the reply, and compares detections
per run (Mann-Whitney U) and the occupancy of PTM events detected in both kinds of run (paired
Wilcoxon). Outputs, in `results-noffpe/`: `ptm-events-enriched-groups.csv` (one row per PTM
event), `ptm-events-enriched-groups-by-modification.csv`, `ptm-events-enriched-vs-nonenriched.png`
and `.svg` (the figure), and `enriched-vs-nonenriched-tests.csv`.

## Earlier analysis (kept unchanged)

`enriched-samples-id-shares.ipynb` did the same for seven clusters of the earlier network built
with FFPE projects (`2026-11-17-CombinedFractions2`, model agitated_ramanujan). It showed that
clusters 3, 9, 14 and 25 of that network were driven by the FFPE project PXD009868, which led to
the removal of the ten FFPE projects listed in `FFPE-projects-to-exclude.csv`. Its outputs are
`CombinedFractions2-occupancy.parquet`, `mean-`/`median-enriched-share.csv` and
`mean-`/`median-PXD-share.csv`. The SDRF files are the community annotations used to check two of
the FFPE projects. Its path to Supplementary Data 1 now points to
`SuppData1-Reprocessed-projects-20261202.csv`, but its stored outputs were made with the version
before the revision of 2026-12-01.

## FFPE projects

`FFPE-projects-to-exclude.csv` lists the ten projects with formalin-fixed, paraffin-embedded
samples that were removed from the input of the published network, with the tissue, their runs
and detections in the earlier input, the share of methylation among their detections and the
reason for exclusion. `FFPE-projects.txt` holds the same ten accessions, one per line.
