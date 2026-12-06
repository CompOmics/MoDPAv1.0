# Step 4. Reactome pathway over-representation analysis

Tests the proteins carrying the PTM events of each network cluster for over-representation of
Reactome pathways.

## `20260901-reactome-enrichment.ipynb`

The pipeline is:

1. download the human Reactome pathway hierarchy once and cache it as
   `ReactomePathwaysHierarchyHuman-v<version>.csv`;
2. load the clustered PTM events and summarise their composition per cluster;
3. run an over-representation analysis (ORA) per cluster through the Reactome Analysis Service,
   caching the full result of every cluster in `per-cluster/`;
4. remove redundant pathways using the hierarchy, in both a keep-specific and a keep-general
   variant;
5. plot the results as `-log10(FDR)` heatmaps, optionally with the rows ordered by hierarchy
   distance.

Only the `CONFIG` cell needs editing to rerun the analysis on a new clustering. The notebook queries
the live Reactome service, which serves only the current release; the published results were made
with `run_reactome_enrichment.py` on the pinned release 97 instead (see below).

| Parameter | Default | Meaning |
| --- | --- | --- |
| `NODES_PATH` | the Leiden cluster CSV of model agitated_ramanujan, an earlier network | clustered PTM events, one row per event |
| `CLUSTER_COL` | `LeidenCluster` | cluster membership column |
| `REACTOME_VERSION` | `97` | Reactome release used for the hierarchy |
| `MIN_PROTEINS` | `20` | clusters with fewer distinct proteins are not tested |
| `FDR_CUTOFF` | `0.01` | significance threshold |
| `MIN_ENTITIES` | `5` | minimum number of pathway entities found, passed to Reactome |
| `OUT_DIR` | `<today>-agitated_ramanujan-Reactome` | output directory |

The ORA queries Reactome with `p_value="1"`, so every tested pathway is returned and cached, not
only the significant ones. Filtering to `FDR < FDR_CUTOFF` happens afterwards, before the
redundancy step, so the cached results hold the full per-cluster candidate set that the
Benjamini–Hochberg correction covers.

Outputs, written to `OUT_DIR`:

| File | Content |
| --- | --- |
| `nicely-formatted-nodes.csv` | the clustered PTM events with readable modification names |
| `cluster-sizes.csv` | events and distinct proteins per cluster |
| `cluster-composition-counts.csv`, `cluster-composition-percent.csv` | modification composition per cluster |
| `cluster-summary.csv` | per cluster, the number of pathways tested and kept by each redundancy rule |
| `enrichment-all-clusters.csv` | every tested pathway of every cluster, with both redundancy flags. Delivered as `SuppData5-enrichment-all-clusters.csv` |
| `per-cluster/cluster<N>.csv` | the PTM events submitted for cluster N |
| `per-cluster/cluster<N>-reac.csv` | every pathway Reactome tested for cluster N. Delete to force a rerun of that cluster |
| `ptms-per-cluster.png`, `.svg` | modification composition figure |
| `reactome-clustermap-*.png`, `.svg` | the `-log10(FDR)` heatmaps |

## `reactome_local_ora.py`

Offline Reactome ORA on the flat files of a pinned release, because the Analysis Service only
serves the current release. `LocalReactome(97).run_ora(accessions)` returns the same columns as the
notebook's `run_ora`. Its calls agree with the live service's v98 results with a Jaccard index of
0.88 (details in the module docstring). Folders named `*-Reactome-local-v<N>` were made with it.

`run_ora(accessions, background=detected)` tests against a background of detected proteins
instead of the whole Reactome proteome, as asked in the second review round. It calls
`run_ora_background`, a one-tailed hypergeometric test in which every count is a number of
distinct proteins, and only proteins with at least one Reactome annotation in the release are
counted:

| Count | Meaning |
| --- | --- |
| N | background proteins annotated in Reactome |
| n | cluster proteins annotated in Reactome |
| K | background proteins annotated to the pathway |
| k | cluster proteins annotated to the pathway |

The tested pathways are those with k ≥ 1, and the p-values are Benjamini–Hochberg corrected over
them. `matrix_proteins(path)` returns the detected proteins of an input matrix: every protein with
at least one PTM event. For the current input matrix (`2-VAE-code/2026-11-27-noffpe2/original.pkl.gz`)
that is 2,071 proteins, of which 1,460 are annotated in Reactome v97. (The earlier fractions-combined
matrix with FFPE projects gave 2,533 and 1,808.)

N and n leave out proteins with no Reactome annotation, as the Analysis Service does.

An earlier script, `reactome_network_background_ora.py`, re-tested only the pathways of a
whole-proteome run against a restricted background. It was used for the first resubmission, is
not part of the current analysis, and was removed on 2026-12-06.

## `run_reactome_enrichment.py`

Runs the notebook's code cells from the command line on any clustering, with an optional pinned
Reactome release (`python run_reactome_enrichment.py <nodes csv> <out dir> 97`). With a release, the
ORA uses `reactome_local_ora.py` instead of the live service. A fourth argument, an input matrix,
runs the ORA against the proteins detected in that matrix (see above). See its docstring for the
exact commands that made the result folders below. Run it in the `MoDPA-env` conda environment,
which has `reactome2py`.

## `cluster_dataset_shares.py`

Asks which projects (PXD datasets) supply the detections of each tested cluster, as Reviewer 2
asked. For every cluster with at least 20 proteins it reports the largest project and its share,
the number of projects covering 50% and 80% of the detections, the effective number of projects
(inverse Simpson index) and the share of each enrichment class of Supplementary Data 1 (column
`Enrichment_broad_category`). Each cluster is compared with 1,000 random sets of network PTM events
of the same size and the same composition by modification type and detection-frequency tertile,
because detections are concentrated in a few large projects across the whole network.

```bash
python cluster_dataset_shares.py <Leiden clusters csv> <input matrix .pkl.gz> <ORA result folder>
```

Writes `cluster-dataset-shares.csv` and `cluster-top-projects.csv` (the five largest projects per
cluster) into the ORA result folder.

## `make_suppdata4_cytoscape.py`

Builds `SuppData4-Clustered-network-min-cosine-0.6-noffpe.cys`, the Cytoscape session of
Supplementary Data 4 for the current network (model wonderful_greider), through CyREST. Cytoscape
3.10 or later must be running with CyREST on port 1234; the script starts a new session, so it
closes whatever is open without saving it. It takes about one minute.

```bash
python make_suppdata4_cytoscape.py [output .cys]
```

The session holds:
- the whole network (`Cosine >= 0.6`: 5,138 nodes, 20,843 edges), with every column of
  `20261127-cosine-filtered-distances.csv` on the edges and of `20261127-cosine-Leiden-clusters.csv`
  on the nodes, plus `PTM_name` (from the Unimod accession);
- one subnetwork per cluster with an enriched pathway in the detected-background ORA (clusters 2,
  10, 12, 13, 16, 17, 18, 19 and 21). A star marks the clusters interpreted in the Results text
  (2, 10, 12, 17 and 21, set in `DISCUSSED`); the other four draw about half or more of their
  detections from one project.

Style: nodes coloured by `PTM_name`, labelled with the PTM event name, 100 × 35 ellipses; edge width
scaled to `Score` (cosine) from 1 to 10. Layouts are Prefuse force-directed.

## Drafts

`20261128-pathway-results-draft.md` is the draft of the Methods, Results, Discussion and Abstract
text on the pathway analysis and the data sources of the clusters, with the replies to Reviewer 2
on the background and on the datasets driving the clusters. It is not the manuscript.

## Current analysis: how to rerun

The network is that of model wonderful_greider of the grid trained without the ten projects with
FFPE samples (`2-VAE-code/2026-11-27-noffpe2`); see `3-PTM-pairs-annotation/work_noffpe/README.md`
for the steps up to the network. From this folder, in the `MoDPA-env` environment:

```bash
M=../2-VAE-code/2026-11-27-noffpe2/64d-REF/20261127-1955-s546501087-wonderful_greider
OUT=2026-11-28-wonderful_greider-noffpe-Reactome-local-v97-detected-background
# 1. Reactome ORA on Reactome v97 against the 2,071 proteins detected in the input (under a minute)
mkdir -p $OUT
python run_reactome_enrichment.py $M/20261127-cosine-Leiden-clusters.csv $OUT 97 ../2-VAE-code/2026-11-27-noffpe2/original.pkl.gz > $OUT/ora-run.log
# 2. data sources of the tested clusters (seconds)
python cluster_dataset_shares.py $M/20261127-cosine-Leiden-clusters.csv ../2-VAE-code/2026-11-27-noffpe2/original.pkl.gz $OUT > $OUT/cluster-dataset-shares.log
# 3. Figure 4: panel a (ptms-per-cluster) above panel b (reactome-clustermap-all), as SVG and PNG (seconds)
python make_figure4.py $OUT
```

`make_figure4.py` stacks the two panels at their original size, so their font sizes match, adds the
letters a and b, and writes `$OUT/figure4.svg` (vector; the ids of each panel are prefixed so that
they stay unique) and `$OUT/figure4.png` (300 dpi, assembled from the two panel PNGs). Panel b
uses a colour scale capped at a −log10 FDR of 6 (`vmax=6` in the notebook cell that draws
`reactome-clustermap-all`); the arrow on the colour bar marks values above the cap.

Step 1 needs the Reactome v97 flat files in `reactome-files/v97/` (downloaded on first use) and
`ReactomePathwaysHierarchyHuman-v97.csv`. Delete `$OUT/per-cluster/cluster<N>-reac.csv` to force
the ORA of a cluster to be recomputed. Step 2 reads the enrichment classes from
`SuppData1-Reprocessed-projects-20261202.csv` in the repository root; its outputs were last made on
2026-12-01, after the revision of that file.

Both steps are deterministic. A rerun into an empty folder on 2026-12-01 reproduced every CSV and
log file of the result folder byte for byte (apart from the folder path printed on the last line
of `ora-run.log`) and every PNG; only `ptms-per-cluster.svg` differs, in its embedded metadata.

## Result folders

| Folder | Content |
| --- | --- |
| `2026-11-28-wonderful_greider-noffpe-Reactome-local-v97-detected-background/` | the current network, offline on Reactome v97 against the proteins detected in the input (2,071, of which 1,460 annotated). Notebook outputs (see the table at the top), plus `ora-run.log` (printed output of step 1), `cluster-dataset-shares.csv`, `cluster-top-projects.csv` and `cluster-dataset-shares.log`, and `figure4.svg`, `figure4.png` (Figure 4, from `make_figure4.py`). `enrichment-all-clusters.csv` is Supplementary Data 5 |

The result folders of earlier networks (keen_raman, the cosine networks of November 2026 and
agitated_ramanujan with FFPE projects) were removed from this folder in November 2026 and are kept
on the server backup only, as is the Cytoscape session of the agitated_ramanujan network
(superseded by `SuppData4-Clustered-network-min-cosine-0.6-noffpe.cys`).
