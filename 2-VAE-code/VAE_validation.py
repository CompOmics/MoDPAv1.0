#!/usr/bin/env python
# coding: utf-8
"""
Evaluate every VAE in a grid folder trained with a train / validation / test split, and rank them.

Companion to VAE_gridsearch_train_test_val.py. Computing every metric on all
rows is in-sample for models trained on the full matrix. This script reads the
split the grid was trained with (<folder>/split.csv) and reports the distortion
metrics separately for each set:

* val_*   used for ranking and for the per-cell aggregate. These rows were used
          for early stopping, so they are not perfectly untouched, but they
          never produced a gradient update.
* train_* in-sample, for the generalisation gap.
* test_*  reported for the final choice only. Never rank or select on them;
          once a model is chosen on validation metrics, its test metrics are
          the honest estimate of how it generalises.

gap_cos_observed = train_cos_observed - val_cos_observed. A large gap means
the model memorises its training rows.

The collapse statistics (KL per dimension, SNR, n_informative) are computed on
all rows, because that is the population calculate_cosine_null.py encodes and
filters dimensions on. They are also computed on the training rows alone
(n_informative_train) as a check that the held-out rows do not change which
dimensions count as informative.

Distortion is measured per sample and restricted to observed entries. Indexing
a 2D array with a 2D boolean mask flattens it, so computing one cosine over all
observed entries at once gives a norm-weighted global statistic rather than the
mean per-sample cosine. The two disagree whenever sample norms are
heterogeneous, and can rank models in opposite order. Reconstruction uses mu
decoded, with no sampling and dropout off.

Rate is measured alongside it. A model that has collapsed to a handful of active
latent dimensions can reconstruct well while carrying a latent code that is
useless for downstream distances, so reconstruction alone applies a selection
pressure toward the least regularised model in the grid. KL > threshold is a
weak collapse test: a dimension whose posterior stays near the prior still pays
a small KL and passes it. Collapse is therefore also measured per dimension with
the signal-to-noise ratio snr = var(mu) / mean(exp(logvar)), i.e. the spread of
the rows along the axis relative to their own posterior width.

Models whose provenance.json records no split, or a split with a different
SHA-256 from <folder>/split.csv, are skipped with a warning, so models trained
without a hold-out cannot be ranked against models trained with one.

dropout_rate is a grid parameter: it is part of the grid cell, so models that
differ only in dropout are not pooled as replicates.

Outputs, in the grid folder:
  models_summary_v3.csv          one row per model, sorted by val_cos_observed
  models_per_dimension_v3.csv    per-dimension KL, SNR and flags (all rows)
  models_summary_by_cell_v3.csv  mean, sd and n over replicates per grid cell
"""
import argparse
import gc
import hashlib
import json
import os
import warnings

import numpy as np
import pandas as pd
import tensorflow as tf
from tqdm import tqdm

from vae import VAE_bilayer, _reconstruction_metrics

SPLITS = ('train', 'val', 'test')
DISTORTION = ('cos_observed', 'pearson_observed', 'cos_unmasked', 'mse_observed', 'rmse_observed',
              'mae_observed', 'mse_unmasked')

# Config keys that should be numeric. from_dict(...).T yields object columns,
# which sort and group lexicographically ("100" before "16").
_NUMERIC_CFG = ("original_dim", "hidden_dim1", "hidden_dim2", "latent_dim",
                "rec_weight", "beta", "free_bits", "dropout_rate")

# Columns identifying one grid cell, for aggregating over replicates.
# dropout_rate is included because VAE_gridsearch_train_test_val.py searches it.
# Without it, models that differ only in dropout would be pooled as replicates
# of one cell.
GROUP_COLS = ("loss_type", "hidden_dim1", "hidden_dim2", "latent_dim",
              "rec_weight", "beta", "free_bits", "dropout_rate")


def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument('folder', type=str, help="Path to the grid folder")
    p.add_argument('--data', type=str, default=None,
                   help="Path to original matrix .pkl(.gz). If omitted, uses <folder>/original.pkl.gz")
    p.add_argument('--split', type=str, default=None,
                   help="Path to split.csv. If omitted, uses <folder>/split.csv")
    p.add_argument('--batch-size', dest='batch_size', type=int, default=512,
                   help="Batch size for encoding and decoding (default: 512)")
    p.add_argument('--active-threshold', dest='active_threshold', type=float, default=0.01,
                   help="Nats above which a latent dimension counts as active (default: 0.01)")
    p.add_argument('--au-threshold', dest='au_threshold', type=float, default=0.01,
                   help="var(mu) above which a dimension counts as an active unit (default: 0.01)")
    p.add_argument('--snr-threshold', dest='snr_threshold', type=float, default=1.0,
                   help="var(mu) / mean posterior variance above which a dimension counts "
                        "as informative (default: 1)")
    p.add_argument('--low-sd', dest='low_sd', type=float, default=0.2,
                   help="mu SD below which a dimension is flagged as low-scale (default: 0.2)")
    p.add_argument('--gap-warning', dest='gap_warning', type=float, default=0.02,
                   help="Warn about models whose train - val cos_observed exceeds this (default: 0.02)")
    return p.parse_args()


def is_model_folder(path):
    return (
        os.path.isdir(path)
        and os.path.isfile(os.path.join(path, "config.json"))
        and os.path.isfile(os.path.join(path, "vae.weights.h5"))
    )


def read_model_params(fld):
    with open(os.path.join(fld, "config.json"), "r") as f:
        return json.load(f)


def coerce_numeric(df: pd.DataFrame) -> pd.DataFrame:
    for col in _NUMERIC_CFG:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce')
    return df


def _latent_metrics(vae, x_filled, batch_size):
    """Per-dimension rate and collapse statistics, from mu and logvar of every row.

    kl_nats matches VAE_bilayer.kl_per_dimension(). snr = var(mu) / mean posterior
    variance: well above 1 means rows are separated by more than their own
    posterior width, so the dimension carries information even if its scale is
    small (the decoder can rescale it).
    """
    mu_chunks, logvar_chunks = [], []
    for start in range(0, x_filled.shape[0], batch_size):
        chunk = tf.convert_to_tensor(x_filled[start:start + batch_size], dtype=tf.float64)
        mu, logvar = vae.encode(chunk, training=False)
        mu_chunks.append(mu.numpy())
        logvar_chunks.append(logvar.numpy())
    mu, logvar = np.concatenate(mu_chunks), np.concatenate(logvar_chunks)

    var_post = np.exp(logvar)
    mu_var = mu.var(axis=0)
    mean_var_post = var_post.mean(axis=0)
    return pd.DataFrame({
        'latent_dimension': np.arange(1, mu.shape[1] + 1),
        'kl_nats':          (-0.5 * (1.0 + logvar - mu ** 2 - var_post)).mean(axis=0),
        'mu_mean':          mu.mean(axis=0),
        'mu_sd':            np.sqrt(mu_var),
        'post_sd':          np.sqrt(mean_var_post),
        'snr':              mu_var / mean_var_post,
    })


def file_sha256(path: str, chunk_size: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(chunk_size), b''):
            digest.update(chunk)
    return digest.hexdigest()


def read_provenance(fld):
    path = os.path.join(fld, 'provenance.json')
    if not os.path.isfile(path):
        return None
    with open(path) as f:
        return json.load(f)


def evaluate_model(model_folder, x_filled, mask, rows, args):
    """Return (summary metrics, per-dimension table) for one model, or None if unloadable."""
    try:
        vae = VAE_bilayer.load_vae(model_folder)
    except (ValueError, KeyError, TypeError) as exc:
        warnings.warn(f"Skipping {os.path.basename(model_folder)}: {exc}", stacklevel=2)
        return None

    try:
        scores = {}
        for s in SPLITS:
            m = _reconstruction_metrics(vae, x_filled[rows[s]], mask[rows[s]], args.batch_size)
            scores.update({f'{s}_{k}': m[k] for k in DISTORTION})
        scores['gap_cos_observed'] = scores['train_cos_observed'] - scores['val_cos_observed']
        scores['gap_pearson_observed'] = (scores['train_pearson_observed']
                                          - scores['val_pearson_observed'])

        # Collapse statistics on all rows (what calculate_cosine_null.py uses) ...
        dims = _latent_metrics(vae, x_filled, args.batch_size)
        dims['kl_active'] = dims['kl_nats'] > args.active_threshold
        dims['active_unit'] = dims['mu_sd'] ** 2 > args.au_threshold
        dims['informative'] = dims['snr'] > args.snr_threshold
        dims['low_scale'] = dims['mu_sd'] < args.low_sd
        # ... and on the training rows alone, as a check.
        dims_train = _latent_metrics(vae, x_filled[rows['train']], args.batch_size)
        dims['snr_train'] = dims_train['snr'].to_numpy()
        dims['informative_train'] = dims['snr_train'] > args.snr_threshold

        kl = dims['kl_nats']
        scores.update({
            'kl_total':         kl.sum(),
            'n_active':         int(dims['kl_active'].sum()),
            'frac_active':      dims['kl_active'].mean(),
            'n_active_units':   int(dims['active_unit'].sum()),
            'n_informative':    int(dims['informative'].sum()),
            'frac_informative': dims['informative'].mean(),
            'n_informative_train': int(dims['informative_train'].sum()),
            'n_informative_disagree': int((dims['informative'] != dims['informative_train']).sum()),
            'n_low_scale':      int(dims['low_scale'].sum()),
            'kl_median_dim':    kl.quantile(0.50),
            'kl_p95_dim':       kl.quantile(0.95),
            'mu_sd_median':     dims['mu_sd'].median(),
            'snr_median':       dims['snr'].median(),
            'snr_min':          dims['snr'].min(),
        })
        return scores, dims
    finally:
        del vae
        tf.keras.backend.clear_session()
        gc.collect()


def aggregate_replicates(models: pd.DataFrame) -> pd.DataFrame:
    """Mean, sd and n per grid cell, on validation metrics.

    Rank cells on the mean over replicates, not on the best replicate, which is
    upward biased; the sd says whether two cells differ by more than the noise.
    Test metrics are included for reporting the chosen cell, not for ranking.
    """
    group = [c for c in GROUP_COLS if c in models.columns]
    if not group:
        return pd.DataFrame()
    metric_cols = ['val_cos_observed', 'val_pearson_observed', 'val_mse_observed',
                   'gap_cos_observed', 'gap_pearson_observed',
                   'kl_total', 'n_informative', 'frac_informative',
                   'epochs_run', 'test_cos_observed', 'test_pearson_observed']
    metric_cols = [c for c in metric_cols if c in models.columns]
    agg = models.groupby(group, dropna=False)[metric_cols].agg(['mean', 'std', 'count'])
    agg.columns = ['_'.join(c) for c in agg.columns]
    agg = agg.rename(columns={f'{metric_cols[0]}_count': 'n_replicates'})
    agg = agg.drop(columns=[c for c in agg.columns if c.endswith('_count')])
    return agg.sort_values('val_cos_observed_mean', ascending=False)


def main():
    args = parse_cli()
    # Allocate GPU memory on demand rather than grabbing the whole card.
    for gpu in tf.config.list_physical_devices('GPU'):
        tf.config.experimental.set_memory_growth(gpu, True)

    x_path = args.data or os.path.join(args.folder, 'original.pkl.gz')
    split_path = args.split or os.path.join(args.folder, 'split.csv')
    if not os.path.isfile(split_path):
        raise FileNotFoundError(
            f"No split file at {split_path}. This script is for grids trained with "
            "VAE_gridsearch_train_test_val.py, which writes split.csv into the grid folder."
        )
    split_sha = file_sha256(split_path)

    x_df = pd.read_pickle(x_path)
    x_df.index = x_df.index.astype(str)
    split = pd.read_csv(split_path).set_index('node')
    if set(split.index) != set(x_df.index):
        raise ValueError(f"{split_path} does not list exactly the rows of {x_path}.")
    label = split.loc[x_df.index, 'split'].to_numpy()
    rows = {s: np.flatnonzero(label == s) for s in SPLITS}

    mask = x_df.notna().values
    x_filled = x_df.fillna(0).values.astype(np.float64)
    print(f"Matrix: {x_filled.shape}, observed fraction {mask.mean():.3f}")
    print("Rows per set: " + ", ".join(f"{s} {len(rows[s]):,}" for s in SPLITS))

    folders = [e for e in os.scandir(args.folder) if is_model_folder(e.path)]
    if not folders:
        raise FileNotFoundError(f"No model folders with config.json + vae.weights.h5 in: {args.folder}")

    out_rows, dim_tables, skipped = [], [], 0
    for m in tqdm(sorted(folders, key=lambda e: e.name)):
        cfg = read_model_params(m.path)
        prov = read_provenance(m.path)
        recorded = (prov or {}).get('split', {}).get('sha256')
        if recorded is None:
            warnings.warn(f"Skipping {m.name}: provenance.json records no split "
                          "(trained without a hold-out).", stacklevel=2)
            skipped += 1
            continue
        if recorded != split_sha:
            warnings.warn(f"Skipping {m.name}: trained on a different split "
                          f"(SHA-256 {recorded[:12]}..., folder split {split_sha[:12]}...).",
                          stacklevel=2)
            skipped += 1
            continue
        if cfg.get("original_dim") != x_filled.shape[1]:
            warnings.warn(f"Skipping {m.name}: config original_dim={cfg.get('original_dim')} "
                          f"does not match the matrix ({x_filled.shape[1]} features).", stacklevel=2)
            skipped += 1
            continue

        result = evaluate_model(m.path, x_filled, mask, rows, args)
        if result is None:
            skipped += 1
            continue
        scores, dims = result
        training = {k: prov.get(k) for k in ('epochs_run', 'best_epoch', 'stopped_epoch',
                                             'hit_epoch_cap', 'monitor', 'patience')}
        out_rows.append(pd.DataFrame([{**cfg, **training, **scores,
                                       'model': m.name, 'model_path': m.path}]))
        dims.insert(0, 'model', m.name)
        dim_tables.append(dims)

    if not out_rows:
        raise RuntimeError("No models could be evaluated.")

    models = coerce_numeric(pd.concat(out_rows, ignore_index=True)).set_index('model')
    models.sort_values('val_cos_observed', ascending=False, inplace=True)

    out = os.path.join(args.folder, 'models_summary_v3.csv')
    models.to_csv(out)
    dims_out = os.path.join(args.folder, 'models_per_dimension_v3.csv')
    pd.concat(dim_tables, ignore_index=True).to_csv(dims_out, index=False)
    agg = aggregate_replicates(models.reset_index())
    agg_out = os.path.join(args.folder, 'models_summary_by_cell_v3.csv')
    if not agg.empty:
        agg.to_csv(agg_out)

    # --- Report ---
    if skipped:
        print(f"\nSkipped {skipped} folder(s); see warnings above.")

    show = [c for c in ('latent_dim', 'dropout_rate', 'n_informative', 'frac_informative', 'epochs_run',
                        'train_cos_observed', 'val_cos_observed', 'gap_cos_observed', 'kl_total')
            if c in models.columns]
    print("\nRanked by validation cosine over observed entries (mean per sample):")
    print(models[show].head(10).to_string(float_format=lambda v: f"{v:.4f}"))

#     capped = models[models.get('hit_epoch_cap', pd.Series(False, index=models.index)).fillna(False).astype(bool)]
#     if len(capped):
#         print(f"\nWARNING: {len(capped)} model(s) reached the epoch cap without early stopping: "
#               + ", ".join(capped.index))
#     gap = models[models['gap_cos_observed'] > args.gap_warning]
#     if len(gap):
#         print(
# f"\nWARNING: {len(gap)} model(s) have a train - val cos_observed gap above {args.gap_warning}: " #+ ", ".join(gap.index)
# )
#     collapsed = models[models['frac_informative'] < 0.5]
#     if len(collapsed):
#         print(f"\nWARNING: {len(collapsed)} model(s) use under half their nominal latent "
#               "dimensions (SNR > threshold).")
#     disagree = models[models['n_informative_disagree'] > 0]
#     if len(disagree):
#         print(f"\nNOTE: for {len(disagree)} model(s) the informative-dimension set differs between "
#               "all rows and training rows only (column n_informative_disagree).")

    print("\nTest metrics are in the test_* columns. Read them only for the model or cell "
          "chosen on validation metrics.")
    print(f"Written: {out}")
    print(f"Written: {dims_out}")
    if not agg.empty:
        print(f"Written: {agg_out}")


if __name__ == '__main__':
    main()
