# Step 4. PTM pair annotation and literature triage

Annotates the MoDPA association list against UniProt and the literature, and relates the edges of
the network to the protein they sit on and to the cluster they fall in.

## `MoDPA-UniProt-literature-search.ipynb`

Reproduces every number, table and stated result of the literature triage report
(`20260911-modpa-literature-triage-report.md`). It is written to be run top to bottom without
editing.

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

`scripts/s10_tryptic.py` holds the co-quantification test: it digests each protein sequence with
trypsin at up to two missed cleavages and asks whether one peptide can cover both sites, in a
standard variant and in an upper-bound variant that treats a modified lysine or arginine as
non-cleavable. This supersedes the `shared_peptide` and `potential_artefact` columns of
`parse_network`, which use a fixed `position_gap <= 5` proximity rule. The script also reports how
far the two rules disagree. The flag is carried and reported throughout stage 4 but is never used
to remove a pair, because 61 of the 85 pairs UniProt documents as explicit crosstalk fall on one
peptide.

## `intra-protein-intra-cluster.ipynb`

Asks whether the clusters recover protein-level structure: are two PTM events on the same protein
more likely to end up in the same cluster than two events on different proteins?

It joins the cluster membership onto the filtered edge list, flags each edge as `same_cluster`, and
crosses that against the `same_protein` flag that `parse_network` already carries. The 2x2 table is
tested with a two-sided Fisher exact test. On the stored run the association is strong: an
odds ratio of 8.3 at p = 4.4e-64, with 42 of 3,041 same-protein edges crossing a cluster boundary
against 470 of 4,497 edges between proteins.

It then splits the network by that boundary. The endpoints of every inter-cluster edge form the
boundary node set, 657 nodes on the stored run, and the edges with neither endpoint in that set
form the cluster core.

Two figures are written by hand from the notebook:

| Figure | Content |
| --- | --- |
| `Intra-cluster-edges.svg` | `Score` distribution of the edges within a cluster against those crossing clusters |
| `Intra-protein-edges.svg` | `Score` distribution of the edges within a protein against those between proteins |

The notebook imports `parse_network`, `build_graph`, `run_leiden`, `build_clusters_df`,
`add_protein_annotations`, `count_edges` and `count_nodes` from `modpa_network_utilities.py` in the
repository root, which it adds to `sys.path`, so it must be started from within this directory.

Inputs and outputs both live in a model run directory, `20260819-1231-s140206771-funny_keller/` in
the committed version, which is not tracked in git. Both inputs are produced by
`../2-VAE-code/build_modpa_network.py`:

| File | Role |
| --- | --- |
| `True-data-filtered-distances-v2.csv` | input: the filtered, annotated edge list |
| `True-data-Leiden-clusters-v2.csv` | input: cluster membership, one row per PTM event |
| `True-data-edges-w-clusters.csv` | output: the edge list with the cluster of each endpoint and `same_cluster` |
| `Boundary-nodes.csv` | output: the endpoints of the inter-cluster edges, split into accession, position, residue and modification |
| `Cluster-core-nodes.csv` | output: the edges with neither endpoint on the boundary. Despite the name this is an edge table, not a node table |

The score comparison by `same_cluster` is only meaningful against an unweighted partition, since a
partition built with the absolute SDCor as the edge weight has the score distribution designed into
it. Use the `--unweighted` option of `build_modpa_network.py` to produce that input; it writes
`<prefix>-Leiden-unweighted-clusters.csv` rather than `<prefix>-Leiden-clusters.csv`, so point the
notebook at that file. The enrichment test itself reads no score and holds either way.

## Data

`input_and_expected_ouput.tar.gz` holds the inputs and the expected outputs of this step. It is not
tracked in git and is part of the Zenodo release. See the data availability section of the root
README.
