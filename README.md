![MoDPA logo](modpa-logo.png)

# MoDPA: Modification-Dependent Protein Associations

[![tests](https://github.com/EnriMassi/MoDPAv1.0/actions/workflows/tests.yml/badge.svg)](https://github.com/EnriMassi/MoDPAv1.0/actions/workflows/tests.yml)

Post-translational modifications (PTMs) are key regulators of protein function and cellular
processes. The overall principles of PTM co-regulation and crosstalk, however, remain to be fully
understood.

PTM calls across public experiments are extremely sparse and heterogeneous. To handle this, MoDPA
uses a variational autoencoder (VAE) to embed per-site detection profiles into a low-dimensional
latent space that preserves covariation while denoising missing data. A PTM association network is
then built from the similarity of the latent representations of PTM events, and annotated against
UniProt, the literature and Reactome.

## Workflow

Each numbered folder is one stage of the analysis and has its own README with the commands, the
inputs and the outputs.

| Stage | Folder | What it does | Main output |
| --- | --- | --- | --- |
| 1 | [`1-quant-pipeline-latest`](1-quant-pipeline-latest) | map peptidoforms to proteins, merge the fractions of one sample, compute relative PTM counts, build the PTM-by-MS-run matrix | `<prefix>-PTMs-thresh<t>r<t>c-std<s>.pkl.gz` |
| 2 | [`2-VAE-code`](2-VAE-code) | train a VAE grid with a train / validation / test split, select a model, encode the matrix, score every PTM pair, build and cluster the network | association list, `<prefix>-filtered-distances.csv`, `<prefix>-Leiden-clusters.csv` |
| 3 | [`3-PTM-pairs-annotation`](3-PTM-pairs-annotation) | literature support of the network edges from Swiss-Prot annotation, against a matched null and against co-detection | Tables 1 and 2, table for the reviewers |
| 4 | [`4-pathway-ORA`](4-pathway-ORA) | Reactome over-representation analysis per network cluster, data sources and stability of the clusters | Supplementary Data 4 and 5, Figure 4 |
| 5 | [`5-check-enrichment`](5-check-enrichment) | how much single PRIDE projects and enrichment protocols contribute to the PTM events and clusters | dataset and enrichment-class shares per cluster |

`2-VAE-code/Sensitivity-analysis` quantifies how much the network depends on the latent
dimensionality, and has its own README.

### The published network

The network of the manuscript is that of model `wonderful_greider` (cos+KL loss, hidden layers
1,024 and 256, latent dimension 64) of the grid `2026-11-27-noffpe2`. Its input matrix has 7,398
PTM events and 1,924 MS runs: the fractions of one sample are merged into one run, and every PTM event and run has
at least 10 observations. The network keeps every positive association with q < 0.05: 20,843
edges between 5,138 PTM events on 1,731 proteins, in 624 Leiden clusters, of which 27 hold at least
20 distinct proteins and are tested for pathway over-representation.

`generate-files-for-tabloid.ipynb`, in the repository root, exports this network as two Parquet
files, `2026-12-06-MoDPA-nodes.parquet` (5,138 nodes: the Leiden cluster table with a `PTM_name`
column added from `UnimodDB.csv`) and `2026-12-06-MoDPA-edges.parquet` (20,843 edges: the filtered
association list, with `Score` the cosine and the modification columns renamed `unimodA` and
`unimodB`). It reads the two network files of wonderful_greider in
`2-VAE-code/2026-11-27-noffpe2/64d-REF/`, so the models archive must be unpacked first (see
[Data availability](#data-availability)), and it names the files after the day it is run.

## What each stage contains

### 1. Quantification (`1-quant-pipeline-latest`)

| File | Purpose |
| --- | --- |
| `quant_pipeline_executable.py` | runs all steps in order; fraction grouping runs only with `-g/--groups` |
| `psm_counts/Map_and_count_peptides.py` | map peptidoforms to proteins and join their PSM counts |
| `psm_counts/Group_fractions.py` | replace each MS run with the group of fractions it belongs to, so that one sample counts as one run |
| `psm_counts/Relative_counts.py` | PSM count of each modified site relative to all counts at that site in the same run |
| `psm_counts/Generate_PTM_matrices.py`, `psm_counts/Combine_PTM_matrices.py`, `MoDPA.py` | one matrix per modification, then the combined, filtered and normalised MoDPA matrix |
| `n_runs_per_ptm.py` | number of runs in which each PTM event is detected (`N-runs-per-ptm.csv.gz`) |
| `psm_counts/Protein_abundance_from_counts.py`, `psm_counts/Protein_MoDPA_matrix.py` | protein-level abundance from the same counts |

Every step script exposes one function that `quant_pipeline_executable.py` calls, so the steps can
also be imported in a notebook.

### 2. VAE, association scores and network (`2-VAE-code`)

| File | Purpose |
| --- | --- |
| `vae.py` | the `VAE_bilayer` model and the per-sample reconstruction metrics shared by training and selection |
| `VAE_gridsearch_train_test_val.py` | grid search, one subprocess per combination, on a protein-grouped 80 / 10 / 10 split written to `split.csv`; early stopping on the validation rows |
| `VAE_validation.py` | ranks the models of a grid on the validation rows, with collapse statistics per latent dimension |
| `VAE_encode.py` | latent space of a model (`Latent-space.pkl.gz`) |
| `calculate_cosine_null.py` | cosine between the centred, informative latent dimensions of every PTM pair, with a Gaussian null and Benjamini-Hochberg q-values; this is the association list of the published network |
| `calculate_cosine_null_baseline.py`, `make_detection_matrix.py` | the two reference networks without the VAE: cosine on the input matrix, and cosine on the binary detection matrix |
| `build_modpa_network.py` | filters an association list, builds the network and clusters it with Leiden (see below) |
| `calculate_sdcorr.py`, `calculate_sdcorr_baseline.py` | signed distance correlation, the score of the first submission |
| `VAE_collapse_survey.py`, `VAE_inspect_kl_per_dimension.py`, `modpa_matrix_sparsity.py` | diagnostics |

### 3. Literature support (`3-PTM-pairs-annotation`)

`uniprot_literature_search.py` assigns every tested PTM pair an evidence tier from Swiss-Prot
2026_03 alone: tier 1, both sites cited together in one PTM comment of the protein; tier 2, both
sites modified by the same enzyme; tier 3, both sites annotated on the same protein; tier 4, sites
on two proteins that interact or share a complex. It then compares the support of the network
edges with a null matched on detection frequency. `work_noffpe/` runs it on the published network and on the two reference networks:

| File | Purpose |
| --- | --- |
| `work_noffpe/run_literature.py` | the literature search on one of the three networks |
| `work_noffpe/reference_extras.py` | tiers among significant and non-significant pairs, same- and different-protein edges, cluster capture |
| `work_noffpe/codetection.py` | support by co-detection: each edge against random pairs measured in the same runs, and the share of shared runs from protein-level enrichment projects |
| `make_table1.py`, `make_table2.py`, `make_table_reviewer.py` | Tables 1 and 2 of the manuscript and the table for reviewer 2 |
| `work_noffpe/psp_shared_kinase.py` | shared-kinase benchmark from PhosphoSitePlus, separate from the UniProt tiers (Tables 4 and 5 of the manuscript). The PhosphoSitePlus dataset and the results derived from it are not in the repository; see step 10 of `work_noffpe/README.md` |
| `work_noffpe/jaccard-vs-cosine.ipynb` | co-detection against cosine similarity (Supplementary Methods, Section 5) |
| `intra-protein-intra-cluster.ipynb` | same-protein edges against same-cluster edges, and the cosine of edges within and across clusters (Figure 2) |

`work_noffpe/README.md` documents every step from the input matrix to the tables, with the exact
commands. The numbered scripts in `scripts/` and `MoDPA-UniProt-literature-search-BACKUP.ipynb` are
the literature triage of the first submission, kept as its record.

### 4. Pathway analysis (`4-pathway-ORA`)

| File | Purpose |
| --- | --- |
| `20260901-reactome-enrichment.ipynb` | ORA per cluster, redundancy removal with the Reactome hierarchy, heatmaps |
| `run_reactome_enrichment.py` | runs the notebook from the command line on any clustering |
| `reactome_local_ora.py` | offline ORA on the flat files of Reactome release 97, against the proteins detected in the input matrix |
| `cluster_dataset_shares.py` | which projects supply the detections of each tested cluster, against random sets of PTM events of the same composition |
| `make_figure4.py` | assembles Figure 4 |
| `make_suppdata4_cytoscape.py` | builds the Cytoscape session of Supplementary Data 4 through CyREST |

The result folder `2026-11-28-wonderful_greider-noffpe-Reactome-local-v97-detected-background/`
holds the outputs of the published network; `enrichment-all-clusters.csv` is Supplementary Data 5.

### 5. Datasets and enrichment protocols (`5-check-enrichment`)

This folder answers the reviewers' concern that a handful of enrichment or affinity-proteomics
datasets drive the network. A PTM event is detected in a run when its value in the input matrix is
not missing; the project of a run is the PRIDE accession at the start of its name, and its
enrichment class (non-enriched, peptide-level enrichment or protein-level enrichment) is the
`Enrichment_broad_category` column of Supplementary Data 1.

| File | Purpose |
| --- | --- |
| `cluster-dataset-shares.ipynb` | per cluster: share of detections from each enrichment class, largest and second project, number of projects covering half of the detections, and how concentrated random sets of network PTM events of the same size are |
| `enriched-vs-nonenriched.ipynb` | PTM events and edges detected only in enriched runs, only in non-enriched runs, or in both, with the figure of the reply to reviewer 1 and tests on detections per run and on occupancy |
| `results-noffpe/` | the tables and the figure written by the two notebooks for the published network |
| `enriched-samples-id-shares.ipynb` | the same question on an earlier network |
| `PXD008713_community_annotated.sdrf.tsv`, `PXD010372_community_annotated.sdrf.tsv` | community sample annotations of two projects |
| `CombinedFractions2-occupancy.parquet`, `mean-*-share.csv`, `median-*-share.csv` | inputs and outputs of `enriched-samples-id-shares.ipynb` |

Run the notebooks in the `MoDPA-env` environment with the folder as working directory. They need
`SuppData1-Reprocessed-projects-20261202.csv` in the repository root.

## Building and clustering the network

`2-VAE-code/build_modpa_network.py` turns an association list into the two files that stages 3, 4
and 5 read, `<prefix>-filtered-distances.csv` and `<prefix>-Leiden-clusters.csv`. For the published
network:

```bash
python 2-VAE-code/build_modpa_network.py <model folder>/<datetime>-<model>-cosine-gaussian-snr1.parquet \
    --score-col cosine --prefix 20261127-cosine
```

The association list of `calculate_cosine_null.py` has one row per PTM pair, with the columns
`nodeA`, `nodeB`, `cosine`, `pval` and `qvalue`. Nodes are PTM events identified as
`UniProtAccession|Position|Residue|UnimodID`, for example `P04637|15|S|21`.

An edge is kept when its score is at least `--min-score` (0 by default) and its q-value is below
`--qvalue` (0.05). The test uses the signed score, so the network holds positive associations only.
Leiden runs on the RBConfiguration objective with the absolute score as the edge weight,
`--resolution` 2, `--n-iterations` 2 and `--seed` 42. `--unweighted` gives every retained edge the
same weight; every published result uses the weighted partition.

The script is a driver over `modpa_network_utilities.py`, in the repository root, which stages 3 and
4 and the sensitivity analysis also use:

| Function | Purpose |
| --- | --- |
| `discover_runs` | locate the association list of every model run under a directory |
| `parse_network` | lazily scan, filter and annotate an association list (CSV or Parquet) |
| `build_graph` | build a NetworkX graph, collapsing duplicate and reversed edges |
| `run_leiden`, `run_leiden_unweighted` | Leiden clustering, weighted by the absolute score or unweighted |
| `build_clusters_df`, `add_protein_annotations` | assemble the annotated cluster table |
| `jaccard`, `count_edges`, `count_nodes`, `edge_set`, `node_set` | set comparisons between runs |

Nodes carry the Unimod accession of their modification, not its name. `--ptm-names
1-quant-pipeline-latest/PTMs-of-interest-submission.csv`, the PTM list the published matrix was
built with, adds a `PTM_name` column to the cluster table.

`parse_network` also annotates each edge with `same_protein`, `position_gap`, `same_site`,
`same_mod`, `shared_peptide` and `potential_artefact`. These edges are annotated, not removed.

> **`shared_peptide` and `potential_artefact` are rough approximations.** Both rest on a fixed
> proximity rule, `same_protein` and `position_gap <= 5`, which is not a statement about what was
> measured together. Whether two sites can fall on one tryptic peptide depends on where the cleavage
> sites are, not on how far apart the sites are. `uniprot_literature_search.py` (stage 3) digests
> the protein sequence with trypsin at up to two missed cleavages instead. Do not read either column
> as evidence of co-quantification.

## Installation

The pipeline was run on Python 3.10.19. `PTMmap-0.1.3-py3-none-any.whl` is a local dependency and
is installed by both environment files, so create the environment from the repository root.

CPU environment:

```bash
conda env create -f env.yml
conda activate MoDPA-env
```

GPU environment, for training on WSL with TensorFlow 2.21 and the bundled CUDA and cuDNN:

```bash
bash setup-wsl-gpu.sh setup
bash setup-wsl-gpu.sh check
```

`setup` creates the environment from `env-wsl-gpu.yml` and installs PTMmap; `check` verifies that
TensorFlow sees the GPU.

`env.yml` covers every stage except VAE training, encoding and cosine scoring, which need
TensorFlow and therefore the GPU environment. Everything downstream of the association list,
including the sensitivity analysis, runs in the CPU environment. Training the VAE grid needs a GPU
and a large amount of RAM.

## Tests

The pure functions that carry a reported number are covered by a pytest suite in `tests/`.

```bash
pip install -r requirements-test.txt
python -m pytest
```

`requirements-test.txt` is a small subset of `env.yml`; it omits TensorFlow and the rest of the
training stack, which the tests do not need. Configuration is in `pyproject.toml`, which declares no
`[project]` table because this repository is a collection of analysis scripts rather than an
installable package. `tests/conftest.py` puts every script directory on `sys.path` and provides
`load_functions()`, which extracts named functions from the numbered scripts of
`3-PTM-pairs-annotation/scripts/` without executing their module-level queries.

| File | Covers |
| --- | --- |
| `tests/test_parse_network.py` | `parse_network` in `modpa_network_utilities.py`, the score and q-value filters, the artefact annotation and the malformed-node check |
| `tests/test_tryptic.py` | `cuts_of` and `shares` in `3-PTM-pairs-annotation/scripts/s10_tryptic.py`, the tryptic co-peptide flags |
| `tests/test_pair_packing.py` | `pack`, `packp`, `isin_sorted`, `dec` and `tier_of` in `3-PTM-pairs-annotation/scripts/s15_background.py` |
| `tests/test_bh_adjust.py` | `bh_adjust` in `4-pathway-ORA/reactome_local_ora.py`, against `scipy.stats.false_discovery_control` |
| `tests/test_topology_compare.py` | `2-VAE-code/Sensitivity-analysis/topology_compare.py`, converted from its `_self_test()` block |

`tests/test_topology_compare.py` and `tests/test_parse_network.py` skip as a whole when igraph,
leidenalg, networkx or scikit-learn are absent, so a partial environment reports a skip rather than
an error.

`.github/workflows/tests.yml` runs the suite on every push to `main` and on every pull request,
against Python 3.10 and 3.11. A second job byte-compiles every tracked `.py` file with
`py_compile`, which catches a syntax error in the scripts that have no tests without needing their
dependencies or their input files.

## Reproducing the published results

To reproduce the results you need a peptidoform identifications file, a peptidoform counts file and
a FASTA file to map peptidoforms to proteins. Start from the README of
[`1-quant-pipeline-latest`](1-quant-pipeline-latest) and work through the stages in order.
`3-PTM-pairs-annotation/work_noffpe/README.md` lists every command from the input matrix to the
network of the manuscript and its two reference networks.

## Data availability

The repository is distributed in two forms.

**GitHub** holds the code, the FASTA files, the PTM lists, and the small result tables and figures
of the reported runs. The data archives, the model folder `2-VAE-code/2026-11-27-noffpe2/` once
unpacked, and every other compressed file are excluded by `.gitignore`, so nothing large is tracked
in git.

**Zenodo** ([doi:10.5281/zenodo.24904319](https://doi.org/10.5281/zenodo.24904319)) holds the files of the repository root as they are (`README.md`, `LICENSE`,
`modpa_network_utilities.py`, `SuppData1-Reprocessed-projects-20261202.csv`, the environment and
setup files, the PTMmap wheel, `generate-files-for-tabloid.ipynb` with `UnimodDB.csv` and the two
network Parquet files it writes), one archive per stage folder, and two data archives too large for
GitHub, so the pipeline can be rerun without regenerating its inputs.

| Archive | Size | Contents |
| --- | --- | --- |
| `1-quant-pipeline-latest.tar.gz` | 8 MB | stage 1 |
| `2-VAE-code.tar.gz` | 66 MB | stage 2, with the sensitivity analysis |
| `3-PTM-pairs-annotation.tar.gz` | 20 MB | stage 3, with every output of `work_noffpe/` except the `pairs.parquet` caches (about 155 MB each), which `run_literature.py` rebuilds, and the outputs of `psp_shared_kinase.py`, which are derived from PhosphoSitePlus |
| `4-pathway-ORA.tar.gz` | 5.9 MB | stage 4, with the Reactome v97 flat files in `reactome-files/v97/` |
| `5-check-enrichment.tar.gz` | 1.2 MB | stage 5 |
| `MoDPA-unprocessed.tar.gz` | 2.0 GB | input of stage 1, unpacked into `1-quant-pipeline-latest/`: `unprocessed/20260220_Peptidoforms_IDs_v0113.csv` and `unprocessed/20260220_Peptidoforms_counts_v0113_noFFPE.csv` (the v0113 counts used for the published network), and `N-runs-per-ptm.csv`, the detection frequency per PTM event from `n_runs_per_ptm.py` |
| `20261127-MoDPA-models.tar.gz` | 3.9 GB (4.0 GB unpacked) | models of stage 2, unpacked into `2-VAE-code/`, where it makes `2026-11-27-noffpe2/`: the grid of the published network: its input matrix (`original.pkl.gz`), split (`split.csv`, `split-params.json`), grid (`grid-search-params.json`) and model selection tables (`models_*_v3.csv`); for each of its 10 models (latent dimension 16, 32, 96, 128 and 192 in the top folder, the four d = 64 replicates in `64d/`, the reference wonderful_greider in `64d-REF/`) `config.json`, `vae.weights.h5`, `provenance.json`, `history.csv`, `split.csv`, `Latent-space.pkl.gz`, the cosine association list (`-cosine-gaussian-snr1.parquet`, with its `-params.json` and `-thresholds.csv`) and the network (`20261127-cosine-filtered-distances.csv`, `20261127-cosine-Leiden-clusters.csv`); and the plain-cosine baseline association list and network. The signed distance correlation lists were left out (2.0 GB to 2.4 GB each) |

Download every file of the record into one folder and unpack the stage archives there, then the
two data archives into their stage folders:

```bash
cd MoDPAv1.0                    # the folder holding the downloaded files
for d in 1-quant-pipeline-latest 2-VAE-code 3-PTM-pairs-annotation 4-pathway-ORA 5-check-enrichment; do
    tar -xzf "$d.tar.gz"
done
tar -xzf MoDPA-unprocessed.tar.gz -C 1-quant-pipeline-latest
tar -xzf 20261127-MoDPA-models.tar.gz -C 2-VAE-code
```

The test suite (`tests/`) and the GitHub Actions workflow are on GitHub only. To add them, unpack
the archives into a clone of the GitHub repository instead
(`git clone https://github.com/EnriMassi/MoDPAv1.0.git`); the files the archives share with the
clone are the same.

The v0113 peptidoform dataset is available on Zenodo as a separate record:
https://zenodo.org/records/18310674

Swiss-Prot release 2026_03, used by stage 3, is a public archived UniProt release
(`uniprot_2026_03_sprot.dat.gz`); place it in the repository root. Reactome release 97, used by stage 4, is downloaded into
`4-pathway-ORA/reactome-files/v97/` on first use.

## License

Licensed under the Apache License, Version 2.0. See [LICENSE](LICENSE).
