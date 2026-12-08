# Step 3. PTM pair annotation and literature triage

Annotates the MoDPA association list against UniProt and the literature, and relates the edges of
the network to the protein they sit on and to the cluster they fall in.

## `MoDPA-UniProt-literature-search.ipynb` and `uniprot_literature_search.py`

Runs the UniProt literature search on any number of networks and compares them. The analysis is in
`uniprot_literature_search.py`, one call of `run_network()` per network, also usable from the
command line (`python uniprot_literature_search.py --help`). The notebook lists the networks, runs
them, and shows one comparison table and two figures. To test a new grid search, set `GRID`, `TAG`
and `KINDS` in the configuration cell: `uls.find_networks` then pairs every network built in the
grid folder with its association list and clusters, and the comparison and figures are written as
`work/comparison-<TAG>.csv` and `work/*-<TAG>.png`.

Each PTM event pair of a network's full association list gets an evidence tier from Swiss-Prot
2026_03 annotation alone (the same tiers 1 to 5 as the report below). The support rate of the
network edges, of each |score| stratum and of each cluster is compared with a matched permutation
null. Inputs per network are the association list (SDC `.csv.gz` from `calculate_sdcorr.py`, or
cosine `.parquet` from `calculate_cosine_null.py` with `score_col="cosine"`), the
`-filtered-distances.csv` and `-Leiden-clusters.csv` written by `build_modpa_network.py`, and the
input matrix (`original.pkl.gz`) or `N-runs-per-ptm.csv.gz` for the detection frequency used by the
null. Each run writes `summary.json`, `tiers.csv`, `strata.csv`, `clusters.csv` and
`network_edges.csv` to `work/<name>/`.

Two differences from the scripts below. Pairs are keyed independently of orientation: `s13_tiers.py`
joins the Tier 1, Tier 2 and co-peptide tables on (nodeA, nodeB) as stored, but about a quarter of
the pairs in the association lists are stored with nodeA > nodeB, so those pairs could not receive
Tier 1, Tier 2 or the co-peptide flag. And the |score| strata are built from every tested pair by
default rather than the significant ones, because the cosine q-values keep only the pairs above
about 0.6. Numbers from this notebook are therefore not expected to match the report exactly.

## `work_noffpe/`: literature search on the networks of the manuscript

The literature search on the network chosen for the manuscript and on its two reference networks
without the VAE. `work_noffpe/README.md` documents
every step from the input matrix to the tables, with the exact commands, and
`work_noffpe/20261128-literature-results-draft.md` is a draft of the Results subsection and of the
replies to the reviewers.

The folder also holds two validations added in the revision, each separate from the UniProt
tiers (steps 10 and 11 of `work_noffpe/README.md`):
- a shared-kinase benchmark from PhosphoSitePlus (`psp_shared_kinase.py`; Tables 4 and 5 of the
  manuscript; draft in `work_noffpe/20261207-phosphositeplus-results-draft.md`);
- the comparison of co-detection with cosine similarity (`jaccard-vs-cosine.ipynb`; Supplementary
  Methods, Section 5).

| Network | What it is |
| --- | --- |
| reference (MoDPA) | cosine between the VAE latent vectors of model wonderful_greider (`2-VAE-code/2026-11-27-noffpe2/64d-REF/`) |
| baseline | cosine between the rows of the input matrix itself, no VAE |
| detection-only | cosine on the binary detection matrix (1 = measured), no VAE |

Support means tiers 1 to 4. The code still assigns tier 5 (both sites annotated, no other
relation), but the draft counts tier 5 pairs as unsupported and reports no result on them. Because
tier 3 (two annotated sites on the same protein) turned out to follow detection rather than the
network (same-protein edges are annotated as often as same-protein pairs of the same detection
frequency), the conclusions rest on tiers 1, 2 and 4, and tier 4 is tested separately against
co-detection and against protein-level enrichment projects.

### Reproducing the analysis

What you need:
- the `MoDPA-env` conda environment (Python with pandas, numpy, scipy, duckdb and pyarrow; no
  TensorFlow needed from step 5 on);
- Swiss-Prot release 2026_03, `uniprot_2026_03_sprot.dat.gz` (a public UniProt release), in the
  repository root;
- `SuppData1-Reprocessed-projects-20261202.csv` in the repository root (project enrichment classes);
- the association lists and networks of `2-VAE-code`. They are not tracked in git; build them with
  steps 1 to 6 of `work_noffpe/README.md`;
- for the PhosphoSitePlus benchmark only, the PhosphoSitePlus `Kinase_Substrate_Dataset` (release
  05/2024). Neither this dataset nor the results derived from it are part of the repository:
  download it from PhosphoSitePlus under its own licence (CC BY-NC-SA 3.0).

Paths are set at the top of `work_noffpe/run_literature.py` (`VAE`, `GRID`, `REF`, `DET`,
`SPROT`), relative to the repository root. Edit them there if Swiss-Prot or the model folders are
elsewhere; every other script of the folder imports them from that file.

Commands, from `work_noffpe/`, one at a time (two in parallel run out of memory):

```
conda activate MoDPA-env
cd 3-PTM-pairs-annotation/work_noffpe

python run_literature.py reference      > run_literature-reference.log        # ~10 min each
python run_literature.py baseline       > run_literature-baseline.log
python run_literature.py detection-only > run_literature-detection-only.log

python reference_extras.py reference      > extras-reference.log              # ~5 min each
python reference_extras.py baseline       > extras-baseline.log
python reference_extras.py detection-only > extras-detection-only.log

python codetection.py > codetection.log                                       # ~10 min

python ../make_table1.py                                                      # seconds
python ../make_table2.py > table2.log                                         # ~5-10 min
python ../make_table_reviewer.py                                              # seconds, after codetection.py

python psp_shared_kinase.py > psp-shared-kinase.log                           # ~10 min; set PSP in the script first
jupyter nbconvert --to notebook --execute --inplace jaccard-vs-cosine.ipynb   # ~6 min, ~15 GB of memory
```

`make_table1.py` (in this folder, not in `work_noffpe/`) builds Table 1 of the manuscript from the
three `tiers-by-group.csv` files of `reference_extras.py`: network edges per tier for MoDPA, the
baseline and the detection-only network, all annotated pairs per tier, and the enrichment of MoDPA
relative to each reference network (proportion of MoDPA edges in a tier divided by the proportion
of the reference network's edges in that tier). It writes `work_noffpe/table1.csv` and prints it.

`make_table2.py` builds Table 2 of the manuscript for the MoDPA network (pass `baseline` or
`detection-only` for the other two). It uses coarser cosine strata than `run_literature.py`
(0–0.6, 0.6–0.7, 0.7–0.8, 0.8–0.9, 0.9–1.0, positive pairs only), because no positive pair below
a cosine of about 0.67 reaches q < 0.05. The table covers only the network edges (positive
associations with q < 0.05). For each stratum it counts the edges in tiers 1 to 4, and compares
the support rate (tiers 1–4, and tiers 1, 2 and 4) with the matched null of `run_literature.py`
(1,000 permutations, at most 200,000 pairs, seed 42; two-sided p as in `strata.csv`, smallest
0.002). It writes `work_noffpe/table2.csv` (the manuscript table, rounded, also printed) and
`work_noffpe/table2-details.csv` (unrounded, with the null rates and the number of pairs tested).

`make_table_reviewer.py` builds the table for the first major comment of reviewer 2 from the
outputs of `reference_extras.py` and `codetection.py`: tier 1 edges on the same tryptic peptide,
and the ratio (two-sided p) of tier 2, tier 3 and tier 4 edges to random tested pairs of the same kind
(same protein or different proteins) and the same co-detection cell, also without pairs whose
shared runs come mostly from protein-level enrichment projects. It writes
`work_noffpe/table-reviewer.csv`.

`run_literature.py` skips a network whose `summary.json` already exists; delete that file (and
`pairs.parquet`, `nodes.parquet` if the association list changed) to force a rerun. Those two
caches are about 150 MB each, over the GitHub file size limit, so they are not tracked in git and the
first run on a fresh copy rebuilds them. The other two
scripts always rerun and overwrite their outputs. All random steps use seed 42, so a rerun on the
same inputs gives the same numbers.

### Where each result of the draft comes from

| Draft | File (in `work_noffpe/`) |
| --- | --- |
| Table 1 of the manuscript (edges per tier for the three networks, enrichment of MoDPA) | `table1.csv` (from `../make_table1.py`) |
| Table 2 of the manuscript (tiers by cosine stratum 0–0.6, then steps of 0.1; matched null) | `table2.csv`, `table2-details.csv`, `table2.log` (from `../make_table2.py`) |
| Tier counts, support of significant and non-significant pairs, network edges (Table 1 of the draft) | `extras/tiers-by-group.csv` |
| Fold over the matched null, whole network and tiers 1 and 2 | `20261127_noffpe_wonderful_greider_cosine/summary.json` |
| Support by cosine stratum (Table 2) | `20261127_noffpe_wonderful_greider_cosine/strata.csv` (tiers 1–4), `extras/strata-without-tier3.csv` (tiers 1, 2, 4) |
| Same-protein annotation ratio (0.97) | `extras-reference.log`, line "same-protein edges: observed T<=3 …" |
| Same- and different-protein edges, same-peptide pairs removed | `extras/same-vs-different-protein.csv` |
| Tier 1 and tier 2 examples | `extras/tier1-2-edges.csv` |
| Comparison with baseline and detection-only (Table 3) | the same files in `20261128_noffpe_baseline_cosine/`, `20261128_noffpe_detection-only_cosine/`, `extras-baseline/`, `extras-detection-only/` and their logs |
| Support by co-detection (Table 4) | `codetection.csv` |
| Tier 2 against co-detection (edges between sites with a shared enzyme) | `codetection-tier2.csv` |
| Tier 3 against co-detection (same-protein edges, both sites annotated) | `codetection-tier3.csv` |
| Table for reviewer 2, first comment (tiers 1, 3, 4 against detection and co-detection) | `table-reviewer.csv` (from `../make_table_reviewer.py`) |
| Tier 4 against co-detection and protein-level enrichment projects (Table 5) | `codetection-tier4.csv`, `codetection-tier4-by-bin.csv`, `codetection-tier4-projects.csv`, `codetection-tier4-top-projects.csv`, `codetection-tier4-no-protein-level.csv` |
| Cluster capture and enriched clusters | `extras/cluster-capture-by-tier.csv`, `20261127_noffpe_wonderful_greider_cosine/clusters.csv` |
| Modification types | `extras-reference.log` |
| Tables 4 and 5 of the manuscript (shared-kinase edges from PhosphoSitePlus) | `psp-shared-kinase-table-networks.csv`, `psp-shared-kinase-table-codetection.csv` from `psp_shared_kinase.py`; not in the repository, because they are derived from PhosphoSitePlus (see step 10 of `work_noffpe/README.md`) |
| Supplementary Methods, Section 5 (Supplementary Table 10, Supplementary Fig. 10) | `jaccard-vs-cosine-summary.csv`, `shared-projects-measures-summary.csv`, `codetection-vs-cosine-supp.svg` |

The methods of each test (null models, strata, thresholds) are described in the docstrings of
`run_literature.py`, `reference_extras.py`, `codetection.py` and `uniprot_literature_search.py`,
and step by step in `work_noffpe/README.md`.

Earlier literature searches (the input versions of November 2026) were removed from this folder on
2026-11-28 and are kept on the server backup only.

## `MoDPA-UniProt-literature-search-BACKUP.ipynb`

Reproduces every number, table and stated result of the literature triage report
(`20260911-modpa-literature-triage-report.md`). It is written to be run top to bottom without
editing, and it is kept unchanged as the record of the published analysis.

The notebook does not reimplement the analysis. It runs the scripts in `scripts/` in dependency
order, then loads the resulting tables from `work/` and renders each section of the report from
them. A step is skipped only when it previously exited 0 and all of its declared outputs are still
on disk, so a script that failed halfway is rerun rather than assumed complete. The full output of
every step is kept in `work/nb_logs/`, and `work/runlog.md` holds the same output interleaved in
run order.

Inputs are the study's own files plus Swiss-Prot release 2026_03. The release matters, because
tiers are assigned by site-level matching against it, so the notebook verifies the file by SHA-256
rather than by its name and downloads it from the UniProt archive if it is absent. The checksums of
all five inputs are recorded in the notebook. Set `VERIFY_INPUT_CHECKSUMS = True` to check the
local copies, which is worth doing once on a fresh copy of the data.

`scripts/README.md` documents the individual scripts, their order and their runtimes, and states
the principles the code follows: no filtering beyond q < 0.05, tiers assigned before any score is
read, type (a) and type (b) evidence never merged, nothing large loaded into memory whole, and
every PubMed identifier taken verbatim from a UniProt evidence string rather than from a web
search.

This analysis belongs to the first submission: it scores the signed distance correlation list of
model keen_raman, not the cosine network of the manuscript. Its inputs (listed in
`scripts/_common.py`), the `work/` folder and the report itself are not part of the repository, so
the notebook does not run here; it is kept for the record. `scripts/s01_inventory.py`,
`scripts/s01b_discrep.py` and `scripts/s22_cluster_compare.py` read a withdrawn unweighted partition
and have been removed, although the last cell of the notebook still mentions them.

`scripts/s10_tryptic.py` holds the co-quantification test: it digests each protein sequence with
trypsin at up to two missed cleavages and asks whether one peptide can cover both sites, in a
standard variant and in an upper-bound variant that treats a modified lysine or arginine as
non-cleavable. This supersedes the `shared_peptide` and `potential_artefact` columns of
`parse_network`, which use a fixed `position_gap <= 5` proximity rule. The script also reports how
far the two rules disagree. The flag is carried and reported throughout this stage but is never used
to remove a pair, because 61 of the 85 pairs UniProt documents as explicit crosstalk fall on one
peptide.

## `intra-protein-intra-cluster.ipynb`

Asks whether the clusters recover protein-level structure: are two PTM events on the same protein
more likely to end up in the same cluster than two events on different proteins?

It joins the cluster membership onto the filtered edge list, flags each edge as `same_cluster`, and
crosses that against the `same_protein` flag that `parse_network` already carries. The 2x2 table is
tested with a two-sided Fisher exact test. On the stored run the association is strong: an odds
ratio of 10.7 at p = 7.7e-76, with 27 of 1,935 same-protein edges crossing a cluster boundary
against 2,493 of 18,908 edges between proteins.

The notebook reads the network of the manuscript, model wonderful_greider, from
`../2-VAE-code/2026-11-27-noffpe2/64d-REF/20261127-1955-s546501087-wonderful_greider/`:

| File | Role |
| --- | --- |
| `20261127-cosine-filtered-distances.csv` | the filtered, annotated edge list (20,843 edges) |
| `20261127-cosine-Leiden-unweighted-clusters.csv` | cluster membership, one row per PTM event |

Both are written by `../2-VAE-code/build_modpa_network.py` and are not tracked in git (see
[Data](#data)). The partition is the unweighted one (`--unweighted` option of
`build_modpa_network.py`), not the weighted partition of the published clusters, because the score
comparison by `same_cluster` is only meaningful when the score did not build the partition. The
enrichment test itself reads no score and holds either way.

The notebook then compares the cosine similarity of the edges within a cluster with that of the
edges crossing clusters, with a one-sided Wilcoxon rank-sum test (`mannwhitneyu`, alternative
"greater"). On the stored run, the 18,323 edges within a cluster have a median cosine of 0.724
and the 2,520 edges crossing clusters 0.693 (p = 6.7e-214). It writes the box plot as
`intra-cluster-edges.svg` in this folder (Figure 2 of the manuscript). A second box plot, of the
edges within a protein against those between proteins, is only displayed.

The last cells, which write the boundary nodes (the endpoints of every inter-cluster edge) and the
cluster core (the edges with neither endpoint on the boundary), are raw cells that do not run.
Their output paths still point to a model folder of an earlier analysis.

The notebook imports `parse_network`, `build_graph`, `run_leiden`, `build_clusters_df`,
`add_protein_annotations`, `count_edges` and `count_nodes` from `modpa_network_utilities.py` in the
repository root, which it adds to `sys.path`, so it must be started from within this directory.

## Data

No archive belongs to this stage. The outputs of `work_noffpe/` are tracked in git, except the
`pairs.parquet` and `nodes.parquet` caches described above. Swiss-Prot 2026_03 is a public UniProt
release; see the data availability section of the root README.
