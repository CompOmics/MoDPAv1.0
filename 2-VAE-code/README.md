# Step 2. VAE training and PTM association scoring

This folder embeds the MoDPA matrix into a latent space with a variational autoencoder, selects a
model, scores every PTM pair by the cosine similarity of their latent representations, and builds
and clusters the network.

A GPU is recommended for training. See `../env-wsl-gpu.yml` and `../setup-wsl-gpu.sh`.

## The model

`vae.py` defines `VAE_bilayer`, a two-layer VAE. The relevant hyperparameters are the two hidden
layer widths, the latent dimensionality, the loss type
(`mean_squared_error`, `cosine_similarity`, `MSE+KL` or `cos+KL`), `rec_weight`, `free_bits` and
`dropout_rate`.

The objective is `rec_weight * L_rec + KL`. There is no separate KL weight, because only the ratio
of the two terms moves the optimum, so `rec_weight` carries the whole reconstruction and
regularisation balance on its own. One consequence is that the total loss moves by orders of
magnitude across a `rec_weight` sweep, so any early stopping criterion with an absolute threshold
is not comparable between grid cells. `free_bits` sets the nats per latent dimension below which a
dimension is not penalised, which prevents posterior collapse once `rec_weight` is small enough for
collapse to be possible.

A saved model is a folder holding `config.json` and `vae.weights.h5`, which is what
`VAE_bilayer.load_vae()` reads.

## Steps

### 1. Grid search

```bash
python VAE_gridsearch_train_test_val.py <MoDPA matrix .pkl.gz> -f <output folder> [-p <grid JSON>]
```

Trains every hyperparameter combination. The grid is either the one written in `build_param_grid`
or a JSON file passed with `-p`. Either way the grid that was run is written to
`<output folder>/grid-search-params.json`.

Each combination is trained in its own subprocess. TensorFlow and CUDA do not return memory to the
operating system within a long-running process, so training the whole grid in one process
accumulates memory until the machine fails. A subprocess returns all of its memory when it exits.
The same file is both the driver and the worker; the driver never imports TensorFlow.

The rows (PTM events) are split 80 / 10 / 10 into training, validation and test sets, grouped by
protein so that sites of one protein never sit on both sides, and stratified by modification type
and detection frequency. Early stopping monitors the validation loss (`--monitor`). The split is
written once to `<output folder>/split.csv` (with `split-params.json`) and reused by every model of
the grid and by step 2. `--split-file` reuses an existing split, `--split-seed`, `--val-frac`,
`--test-frac` and `--max-holdout-share` control a new one.

Progress is checkpointed to `<output folder>/.checkpoint.json` by parameter tuple, so rerunning the
same command resumes rather than restarting. `--restart-from <n>` reruns from a given iteration
onwards.

Useful options: `-e` early stopping patience, `--max-epochs`, `-b` batch size, `-l` learning rate,
`--free-bits`, `--gpu`, and `--nondeterministic-ops` to trade bitwise reproducibility for speed.

Each trained model is written to `<output folder>/<timestamp>-s<seed>-<name>/`. The seed is derived
from the parameter tuple, so the folder name identifies the run rather than decorating it, and a
name collision is suffixed instead of merged. Alongside `config.json` and `vae.weights.h5` the
folder holds `provenance.json`, which records the seed, the parameter tuple, the git state, the
GPU, the determinism setting and a fingerprint of the weights. The training matrix is copied once
to `<output folder>/original.pkl.gz`.

### 2. Select a model

```bash
python VAE_validation.py <output folder> [--data <matrix .pkl.gz>] [--split <split.csv>]
```

Evaluates every model in the folder and ranks them on the validation rows. The grid must have been
trained with `VAE_gridsearch_train_test_val.py`, which writes `<output folder>/split.csv`; models
whose `provenance.json` records no split, or a different split, are skipped.

Distortion is measured per sample and only over observed entries, because a single cosine over all
observed entries at once is norm weighted and can rank models in the opposite order. It is reported
separately for the train, validation and test rows (`train_*`, `val_*`, `test_*`), with the
train - validation gap. Rank on `val_*` only; read `test_*` for the chosen model. `n_active`,
`n_informative` and `kl_total` are reported next to it: a model that has collapsed onto a few
latent dimensions can reconstruct well while carrying a latent code that is useless for distances,
so reconstruction alone must not decide the ranking.

Writes `models_summary_v3.csv`, `models_per_dimension_v3.csv` and, when replicates are present,
`models_summary_by_cell_v3.csv`.

### 3. Encode

```bash
python VAE_encode.py <model folder> <matrix .pkl.gz>
```

Writes `Latent-space.pkl.gz` and `Reconstruction.pkl.gz` into the model folder. The bracketed
modification name is stripped from the index here, so a row identified as
`P04637|15|S|[21]Phospho` in the matrix becomes the node `P04637|15|S|21`. That is the node format
used by every downstream step. Step 4 encodes the matrix itself, so this step is needed only for
the latent space as a file and for `calculate_sdcorr.py`.

### 4. Score PTM pairs

```bash
python calculate_cosine_null.py <model folder> <matrix .pkl.gz>
```

Encodes the matrix with the model (mu, dropout off), keeps the informative latent dimensions
(`snr = var(mu) / mean(exp(logvar))` above `--snr-threshold`, 1 by default), centres each kept
dimension, and computes the cosine for every pair of PTM events. The null is the cosine between
every real PTM event and fake latent vectors drawn from a multivariate normal with the covariance
of the real latent space (`--null-mode gaussian`, the default), so it asks how similar two PTM
events drawn independently from this population are. Each real pair gets an empirical p-value
against the pooled null scores, and Benjamini-Hochberg q-values over all pairs.

Writes, into the model folder or `--out-dir`:

| File | Contents |
| --- | --- |
| `<datetime>-<model>-cosine-gaussian-snr1.parquet` | the association list: `nodeA`, `nodeB`, `cosine`, `pval`, `qvalue` |
| `...-thresholds.csv` | real and null pair counts and the estimated FDR at a grid of cosine thresholds |
| `...-params.json` | settings, kept dimensions and null quantiles |

This file is the MoDPA association list of the published network, and the input of step 5.

`calculate_sdcorr.py <model folder>` computes the score of the first submission instead, the signed
distance correlation (SDCor) between the rows of `Latent-space.pkl.gz` (distance correlation with
the sign of the Pearson correlation, t-test p-values, Benjamini-Hochberg q-values). It writes
`<datetime>-<run name>-signed-distances.csv.gz` with the columns `nodeA`, `nodeB`, `Score`, `pval`,
`distance`, `PCC` and `qvalue`, 2.0 GB to 2.4 GB per model of the grid `2026-11-27-noffpe2`. The sensitivity analysis uses it for
comparison only.

### 5. Build and cluster the network

```bash
python build_modpa_network.py <model folder>/<datetime>-<model>-cosine-gaussian-snr1.parquet --score-col cosine --prefix <prefix>
```

The published network was built with `--prefix 20261127-cosine`. `--score-col` names the score
column of the association list (`Score`, the default, for a `-signed-distances.csv.gz` file).

Filters the association list, builds the network, partitions it with Leiden, annotates the
partition with protein-level information from a FASTA file, and writes two CSV files into the
directory of the association list:

| File | Contents |
| --- | --- |
| `<prefix>-filtered-distances.csv` | one row per retained edge, with the annotation columns added by `parse_network` |
| `<prefix>-Leiden-clusters.csv` | one row per node, with its cluster and the protein annotations |

The prefix defaults to `<today>`. An edge is kept when its score is at least `--min-score` (0 by
default, so every positive association) and its q-value is below `--qvalue` (0.05 by default).
Until 2026-11-28 the default was 0.6; with the cosine null that threshold removes no significant
positive pair, only the significant negative ones, which a threshold of 0 also removes. Edges
flagged as a potential artefact are annotated, not removed. Leiden runs on the RBConfiguration objective
with `--resolution` 2, `--n-iterations` 2 and `--seed` 42.

`--unweighted` clusters the network without edge weights, so every retained edge counts equally and
the partition depends on the topology alone rather than on the association scores. The default is
the weighted partition, using the absolute score as the edge weight, which is the one used
throughout the published analysis. The unweighted partition is written to
`<prefix>-Leiden-unweighted-clusters.csv`, so the two never overwrite each other. Existing output is
not overwritten unless `--overwrite` is given.

Protein annotations are read from `--fasta`, which defaults to the canonical human FASTA of step 1.
The script fails if an accession in the network has no annotation, so the FASTA file must be the
one the matrix was built against.

Nodes carry the Unimod accession of their modification, not its name. `--ptm-names` adds a
`PTM_name` column to the cluster table from a PTM list of step 1, for example

```bash
python build_modpa_network.py <association list> --ptm-names ../1-quant-pipeline-latest/PTMs-of-interest-submission.csv
```

which is the list the published run was built with. The list has to be that same list, because
`Generate_PTM_matrices.py` selects PTM events on the accession and the residue together, so the
join is on both and an unnamed PTM event is an error rather than a blank. Without `--ptm-names` the
cluster table carries the accession alone, which is what every downstream step reads.

These two files are the network input of stages 3, 4 and 5 of the repository.

## Reference networks without the VAE

| Script | Purpose |
| --- | --- |
| `calculate_cosine_null_baseline.py` | plain-cosine baseline: cosine between the rows of the input matrix itself, with the same Gaussian null as `calculate_cosine_null.py` |
| `calculate_sdcorr_baseline.py` | plain signed-distance-correlation baseline: the columns of `calculate_sdcorr.py`, computed on the rows of the input matrix |
| `make_detection_matrix.py` | detection-only reference of one grid search: writes the binary detection matrix (1 = measured, NaN = not) to `<grid>-detection-only/detection.pkl.gz` and runs `calculate_cosine_null_baseline.py` and `calculate_sdcorr_baseline.py` on it with their defaults (`--skip-sdcorr` leaves the slow second one out). It shows how much co-detection alone explains. Usage: `python make_detection_matrix.py <grid folder>`. Build the network with `build_modpa_network.py` (step 5); the literature search is in `3-PTM-pairs-annotation/work_noffpe/` |

For the manuscript, the two reference networks were built from the input of the grid
`2026-11-27-noffpe2`:

```bash
python calculate_cosine_null_baseline.py 2026-11-27-noffpe2/original.pkl.gz --out-dir 2026-11-27-noffpe2
python make_detection_matrix.py 2026-11-27-noffpe2 --skip-sdcorr
```

## Diagnostics

| Script | Purpose |
| --- | --- |
| `VAE_collapse_survey.py` | KL, posterior width and signal-to-noise ratio of every latent dimension, for every model under one or more folders |
| `VAE_inspect_kl_per_dimension.py` | raw KL in nats carried by each latent dimension, written to CSV. Not floored by `free_bits`, so it shows whether a `free_bits` threshold is sensible |
| `modpa_matrix_sparsity.py` | sparsity of a MoDPA matrix, with observation histograms per PTM event and per MS run |

## Model outputs

`20261127-MoDPA-models.tar.gz` (3.9 GB), a separate file of the Zenodo record, unpacks to
`2026-11-27-noffpe2/` (4.0 GB) when extracted in this folder
(`tar -xzf 20261127-MoDPA-models.tar.gz -C 2-VAE-code` from the repository root). It is the grid of
the published network: its input
matrix (`original.pkl.gz`), split, grid and model selection tables, and the 10 models (latent
dimension 16, 32, 96, 128 and 192 in the top folder, four replicates at d = 64 in `64d/`, the
reference wonderful_greider in `64d-REF/`). Each model folder holds `config.json`,
`vae.weights.h5`, `provenance.json`, `history.csv`, `split.csv`, `Latent-space.pkl.gz`, the cosine
association list of step 4 and the network of step 5. The plain-cosine baseline association list
and its network (`From-baseline-cosine-*.csv`) are in the top folder. The signed distance
correlation lists (`-signed-distances.csv.gz`, 2.0 GB to 2.4 GB each) were left out; rerun
`calculate_sdcorr.py` to make them.

The archive and the unpacked folder are excluded from git by `.gitignore`. See the data
availability section of the root README.

## `Sensitivity-analysis/`

Quantifies how much the network changes with the latent dimensionality, against the run-to-run
variation at a fixed dimensionality. It has its own README.
