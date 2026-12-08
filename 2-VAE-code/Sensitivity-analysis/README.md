# Latent-space sensitivity analysis of the PTM association network

`MoDPA-sensisitivity-analysis-20261125.ipynb` quantifies how the PTM association network changes
with the latent dimensionality of the VAE. Every network is compared with the network of the
reference model, the one used in the manuscript (`wonderful_greider`, latent dimension 64). Four
replicate models at that same dimensionality are carried through every comparison, so the effect of
the latent dimensionality can be read against ordinary run-to-run variation. The plain-cosine
network built without the VAE (`BL`) is compared in the same way.

## Contents

| File | Description |
| --- | --- |
| `MoDPA-sensisitivity-analysis-20261125.ipynb` | the analysis notebook |
| `topology_compare.py` | helper module with the topology comparison functions |
| `2026-11-28_sensitivity_output_cosine/` | figures and tables of the run of 2026-11-28 on the cosine scores, the score of the published network |
| `2026-11-28_sensitivity_output_SDCor/`, `2026-11-28_sensitivity_output_PCC/` | the same run on the signed distance correlation and on the Pearson correlation of the latent vectors, for comparison |
| `compare-sdcor-cosine-metrics.ipynb` | plots the three runs above side by side |
| `compare-metrics/` | the figures written by `compare-sdcor-cosine-metrics.ipynb` |

The three output folders were made by an earlier version of the notebook, before the scan over
Leiden resolutions and seeds was added, so they hold neither the `partition_stability_*` tables nor
the `AMI_*` figures, and `topology_comparison.csv` has one row per run. The cosine folder also holds
`topology_comparison_different_resolutions.csv` (2026-12-02), made with the Leiden resolution scan:
the same columns plus `leiden_resolution`, one row per run and resolution (0.5, 1, 2, 3 and 4), 50
rows. Only the partition agreement columns (`ARI_common_subgraph`, `NMI_common_subgraph`,
`AMI_common_subgraph`) change with the resolution.

## Dependencies outside this directory

The notebook imports `discover_runs`, `parse_network`, `build_graph` and `jaccard` from
`modpa_network_utilities.py` in the repository root, which the first cell adds to `sys.path`, so the
notebook must be started from within this directory. `topology_compare.py` provides
`compare_sets`, `threshold_proximity`, `indirectness_report`, `common_neighbor_enrichment`,
`partition_stability` and `plot_cn_comparison`. No FASTA file and no protein annotation are needed;
the notebook works on node identifiers only.

## Input data

The notebook reads the grid `2-VAE-code/2026-11-27-noffpe2` (`MODEL_ROOT = "../2026-11-27-noffpe2"`):

```
2026-11-27-noffpe2/
├── <run>/                                           # one model per latent dimension: 16, 32, 96, 128, 192
│   ├── config.json                                  # contains "latent_dim"
│   └── ...-cosine-gaussian-snr1.parquet
├── 64d/                                             # the four replicate models at latent dimension 64
│   └── <run>/ ...
├── 64d-REF/                                         # exactly one model: the reference, wonderful_greider
│   └── 20261127-1955-s546501087-wonderful_greider/ ...
└── 20261128-1043-baseline-original-cosine-zero-gaussian.parquet   # BASELINE_EDGES, the network without the VAE
```

`discover_runs` scans `MODEL_ROOT` itself (where `EXCLUDED_DIMS` applies), `MODEL_ROOT /
REPLICATE_SUBDIR` and `MODEL_ROOT / REFERENCE_SUBDIR`, which must hold exactly one run. A run
directory holds a `config.json` with a `latent_dim` field and one file ending in `TARGET_FILES`;
a directory without them is skipped, and more than one matching file raises a `ValueError`.

The association lists are those of `calculate_cosine_null.py` (columns `nodeA`, `nodeB`, `cosine`,
`pval`, `qvalue`) and, for the baseline, of `calculate_cosine_null_baseline.py`. They are in the
grid folder of the Zenodo release; to remake them from the trained models:

```bash
python ../calculate_cosine_null.py <model folder> ../2026-11-27-noffpe2/original.pkl.gz
python ../calculate_cosine_null_baseline.py ../2026-11-27-noffpe2/original.pkl.gz --out-dir ../2026-11-27-noffpe2
```

To repeat the analysis on the signed distance correlation or on the Pearson correlation, switch to
the commented `TARGET_FILES`, `SCORE_COL` and `BASELINE_EDGES` lines of the configuration cell; those
runs read the `-signed-distances.csv.gz` files of `calculate_sdcorr.py` and
`calculate_sdcorr_baseline.py`, which are not in the grid folder because of their size (2.0 GB to
2.4 GB each), so make them first.

## Running

1. Make the association lists (see above) and check `MODEL_ROOT`, `REFERENCE_SUBDIR`,
   `REPLICATE_SUBDIR` and `BASELINE_EDGES` in the configuration cell.
2. Restart the kernel and run all cells, in the `MoDPA-env` environment.

`OUTPUT_DIR` defaults to `./{today}_sensitivity_output`, so a run never writes into the output of an
earlier run.

## Run labels

Every run is labelled `{latent_dim:03d}_rep{n}`, with replicate numbers assigned in order of
directory name; the reference is `064_ref` and the baseline `BL`.

| Variable | Contents |
| --- | --- |
| `REFERENCE_RUN` | `064_ref` |
| `REPLICATE_RUNS` | the four replicates at latent dimension 64, `064_rep1` to `064_rep4` |
| `COMPARISON_RUNS` | `016_rep1`, `032_rep1`, `096_rep1`, `128_rep1`, `192_rep1` and `BL` |

`REPLICATE_RUNS` and `COMPARISON_RUNS` are selected by the label prefix `064_`; change those two
lines if the reference dimensionality changes. Most sections iterate over
`REPLICATE_RUNS + COMPARISON_RUNS`, so the replicates appear in every figure and table as the
within-dimensionality baseline.

## Filtering

Each association list is parsed once with `parse_network`, which keeps an edge when its score is at
least `MIN_SCORE` (0) and its q-value is below `MAX_QVALUE` (0.05), the same filter as the published
network. The score test uses the signed score, so only positive associations are kept.

## Analyses

| Section | Measure | Compared with |
| --- | --- | --- |
| Score distribution | score of the edges of each run, split by whether the edge is in the reference network | replicates |
| Retained edge and node fraction | fraction of the edges and nodes of a run that the reference network also holds | replicates |
| Node sets | Jaccard index between the node sets of every pair of runs | all pairs |
| Node degree distribution | degree of the nodes of each run, split by presence in the reference network | replicates |
| Topology of differing edges | shortest-path distance and common neighbours of the reference edges missing from a run | random non-adjacent node pairs |
| Partition stability | ARI, NMI and AMI of the Leiden partitions on the common subgraph, at resolutions 0.5, 1, 2, 3 and 4 and with the seeds in `LEIDEN_SEEDS` | replicates |
| Edge weight correlation | Pearson r between the scores of the edges shared by a run and the reference | replicates |
| Node degree correlation | Spearman rho between the degrees of the nodes shared by a run and the reference | replicates |

The topology measures characterise the edges present in the reference network and absent from a
comparison network, evaluated inside the network that lacks them, against random non-adjacent
node pairs. `indirectness_report` gives the shortest-path distance between the endpoints (2 closes
a triangle, 3 a square); `common_neighbor_enrichment` counts their shared neighbours, with
`prob_superiority` the probability that a differing edge has more common neighbours than a random
non-edge (0.5 means no effect); `partition_stability` restricts both networks to their shared
nodes, runs Leiden on each and compares the two partitions.

On the stored cosine run, 59% to 62% of the edges of each d = 64 replicate are also in the reference
network, and the weights of their shared edges correlate with the reference at r = 0.85. For the
baseline without the VAE the values are 20% and r = 0.40. `016_rep1` shares only about half of its
nodes with the reference, so its partition agreement is computed on a much smaller subgraph; it is
left out of the AMI figure.

## Outputs

Written to `OUTPUT_DIR`:

| File | Content |
| --- | --- |
| `retained-discarded-edges-scores.svg`, `retained_edge_fraction.csv` | score distribution and edge counts per run, split by presence in the reference network |
| `retained-discarded-nodes-degree.svg`, `retained_node_fraction.csv` | the same for nodes and their degree |
| `topology_comparison.csv` | all topology metrics, one row per run and Leiden resolution |
| `common_neighbour_enrichment_{run}_vs_064_ref.png` | common neighbours of the differing edges against random non-edges |
| `differing_vs_random_triangle_fraction.svg` | fraction of differing edges at distance 2 and 3, against the random baseline |
| `NMI_common_subgraph_across_runs.svg`, `AMI_common_subgraph_across_runs.svg` | partition agreement per run |
| `partition_stability_resolution_seed.csv`, `partition_stability_resolution_summary.csv`, `partition_stability_resolution_groups.csv` | partition agreement per run, resolution and seed; median and range over seeds; pooled into d64 replicates, other dimensions, d16 and the baseline |
| `AMI_common_subgraph_by_resolution.svg`, `.png` | AMI against the Leiden resolution |
| `edge_weight_correlation_{run}_vs_064_ref.png`, `edge_weight_correlation_across_runs.svg` | shared edge weights |
| `node_degree_correlation_{run}_vs_064_ref.png`, `node_degree_correlation_across_runs.svg` | shared node degrees |
| `edge_weight_node_degree_correlation.csv` | both correlations, their p-values and the shared counts, one row per run |

## Configuration

| Parameter | Default | Meaning |
| --- | --- | --- |
| `MODEL_ROOT` | `"../2026-11-27-noffpe2"` | grid folder, one subdirectory per model run |
| `REFERENCE_SUBDIR`, `REPLICATE_SUBDIR` | `"64d-REF"`, `"64d"` | the reference run and the replicates |
| `TARGET_FILES` | `"-cosine-gaussian-snr1.parquet"` | suffix of the association list in each run directory |
| `SCORE_COL`, `QVALUE_COL` | `"cosine"`, `"qvalue"` | score and q-value columns |
| `MIN_SCORE`, `MAX_QVALUE` | `0.0`, `0.05` | edge filter |
| `BASELINE_EDGES` | the plain-cosine association list of the grid | the network without the VAE (`BL`) |
| `EXCLUDED_DIMS` | `{}` | latent dimensionalities skipped when scanning `MODEL_ROOT` |
| `LEIDEN_RESOLUTION`, `LEIDEN_N_ITERATIONS`, `LEIDEN_SEED` | `2`, `2`, `42` | Leiden settings of the manuscript partition |
| `LEIDEN_SEEDS` | `(42, 43, 44, 45, 46)` | seeds of the partition-stability scan |
| `N_TOPOLOGY_BASELINE`, `TOPOLOGY_SEED` | `100000`, `0` | random non-edges drawn as the null of the topology section |
| `FIG_DPI` | `300` | resolution of the PNG figures |
| `OUTPUT_DIR` | `./{today}_sensitivity_output` | output directory |

`N_PERMUTATIONS` and `PERMUTATION_SEED` are defined but no current section reads them.

## `compare-sdcor-cosine-metrics.ipynb`

Reads the tables of the three `2026-11-28_sensitivity_output_*` folders and plots, per run, the
retained edge and node fractions, the edge weight and node degree correlations, the partition
agreement and the fractions of differing edges in triangles and squares, one line per score, into
`compare-metrics/`. Set `FIGURES_DIR` in the first cell before running it; it holds an absolute
path of the machine the figures were made on. The last cell compares two earlier cosine runs
(`2026-11-09_sensitivity_output_snr0`, `_snr1`) with the first SDCor run
(`2026-09-15_sensitivity_output`); those folders are not part of the repository, so that cell
does not run here, and its figures (`*_snr_comparison.png`) are kept as made.

## Memory and runtime

The notebook holds the graphs of all eleven networks at the same time, and the score distribution
cell concatenates their edge tables into one DataFrame. With the cosine scores at q < 0.05 the
networks are small: from about 6,000 edges (latent dimension 16) to 22,000 (latent dimension 128)
for the VAE models, and 53,000 for the baseline. The SDCor and PCC variants read association lists
of 2.0 GB to 2.4 GB each and need far more memory and time.

## Self test of `topology_compare.py`

`topology_compare.py` can be checked on its own without the model outputs:

```bash
python topology_compare.py
```

This runs an end-to-end test on two synthetic planted-partition graphs, asserting the property each
step is meant to hold, and ends with `self test passed`. It takes a few seconds. Run it with a plain
`python`; under `python -O` the assertions are stripped. `tests/test_topology_compare.py` runs the
same checks under pytest.

## License

Licensed under the Apache License, Version 2.0. See the LICENSE file in the repository root.
