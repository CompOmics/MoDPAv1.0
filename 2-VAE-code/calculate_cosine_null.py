#!/usr/bin/env python
# coding: utf-8
"""Score every PTM pair by latent cosine similarity, with an empirical null.

Steps:

1. Encode the input matrix with the trained VAE (mu and logvar, dropout off).
2. Keep the informative latent dimensions, i.e. snr = var(mu) / mean(exp(logvar))
   above --snr-threshold. Collapsed dimensions add noise and no signal.
3. Centre each kept dimension on its mean over the real PTMs. Cosine of centred
   vectors does not change under a rotation of the latent space, unlike Pearson
   or distance correlation across coordinates.
4. Compute the cosine for all real PTM pairs.
5. Null: fake latent vectors that are related to no real PTM by construction,
   and the cosine between every fake vector and every real PTM.
   --null-mode gaussian (default) draws the fake vectors from a multivariate
   normal with the covariance of the centred real latent space. The fake cloud
   has the same shape as the real one, including correlations between
   dimensions, so the null answers "how similar are two PTMs drawn independently
   from this population?". Structure shared by many PTMs is part of the
   covariance, so the null is conservative.
   --null-mode global and --null-mode project are diagnostics. They shuffle each
   PTM row of the input across runs (global) or within each project, i.e. the
   column prefix before '//' (project), and encode the shuffled rows with the
   same encoder. Shuffled rows are out of distribution for the encoder: they
   land in one shared region of the latent space, so these nulls are too heavy
   and their FDR is not usable.
6. Empirical p-value per real pair against the pooled null scores, then
   Benjamini-Hochberg q-values.

Outputs, in the model folder or --out-dir:
- <date>-<model>-cosine-<null mode>-snr<snr_threshold>.parquet: nodeA, nodeB, cosine, pval, qvalue
- <date>-<model>-cosine-<null mode>-snr<snr_threshold>-thresholds.csv: real and null pair counts
  and estimated FDR at a grid of cosine thresholds
- <date>-<model>-cosine-<null mode>-snr<snr_threshold>-params.json: settings, kept dimensions and
  the null quantiles
"""

import argparse
import json
import os
import re
import time
from datetime import datetime

import numpy as np
import pandas as pd
import polars as pl
import tensorflow as tf
from scipy import stats

from vae import VAE_bilayer


def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Latent cosine similarity for all PTM pairs, with a shuffled-input null."
    )
    p.add_argument("model", type=str, help="Path to the model folder (config.json + vae.weights.h5).")
    p.add_argument("data", type=str, help="Input matrix the model was trained on (.pkl or .pkl.gz).")
    p.add_argument("--null-mode", choices=("gaussian", "global", "project"), default="gaussian",
                   help="gaussian: fake latent vectors from a normal with the real latent covariance. "
                        "global / project: shuffle each input row over all runs or within each "
                        "project, then encode (diagnostics only). Default: gaussian.")
    p.add_argument("--n-null-sets", "--n-shuffles", dest="n_null_sets", type=int, default=1,
                   help="Number of fake sets, each with one fake vector per PTM. The null has "
                        "about n_null_sets x n_PTMs x n_PTMs scores (default: 1).")
    p.add_argument("--alternative", choices=("two-sided", "greater"), default="two-sided",
                   help="two-sided tests |cosine|, so negative edges can be significant too; "
                        "greater tests positive cosine only (default: two-sided).")
    p.add_argument("--snr-threshold", type=float, default=1.0,
                   help="Keep latent dimensions with var(mu) / mean posterior variance above this "
                        "(default: 1). Use 0 to keep all dimensions.")
    p.add_argument("--max-q", type=float, default=None,
                   help="Write only pairs with qvalue <= this. Default: write all pairs.")
    p.add_argument("--out-dir", type=str, default=None, help="Output folder (default: the model folder).")
    p.add_argument("--batch-size", type=int, default=1024, help="Encoding batch size (default: 1024).")
    p.add_argument("--seed", type=int, default=42, help="Seed for the shuffles (default: 42).")
    return p.parse_args()


def encode_all(vae, x: np.ndarray, batch_size: int) -> tuple[np.ndarray, np.ndarray]:
    mu_chunks, logvar_chunks = [], []
    for start in range(0, len(x), batch_size):
        chunk = tf.convert_to_tensor(x[start:start + batch_size], dtype=tf.float64)
        mu, logvar = vae.encode(chunk, training=False)
        mu_chunks.append(mu.numpy())
        logvar_chunks.append(logvar.numpy())
    return np.concatenate(mu_chunks), np.concatenate(logvar_chunks)


def shuffle_rows(x: np.ndarray, blocks: list[np.ndarray], rng: np.random.Generator) -> np.ndarray:
    """Permute each row independently within each column block.

    Missing entries move with the values, so every row keeps its number of
    observed values (and, with one block per project, its observed projects).
    """
    out = np.empty_like(x)
    rows = np.arange(x.shape[0])[:, None]
    for cols in blocks:
        perm = np.argsort(rng.random((x.shape[0], len(cols))), axis=1)
        out[:, cols] = x[:, cols][rows, perm]
    return out


def unit_rows(z: np.ndarray) -> np.ndarray:
    norm = np.linalg.norm(z, axis=1, keepdims=True)
    return z / np.where(norm > 0, norm, 1.0)


def main() -> None:
    args = parse_cli()
    start = time.perf_counter()
    date_and_time = datetime.today().strftime("%Y%m%d-%H%M")
    model_fld = os.path.abspath(args.model.rstrip("/"))
    model_name = model_fld.split("-")[-1]
    rng = np.random.default_rng(args.seed)

    print(f"Loading model from : {model_fld}")
    vae = VAE_bilayer.load_vae(model_fld)

    print(f"Loading data from  : {args.data}")
    data = pd.read_pickle(args.data)
    if data.shape[1] != vae.original_dim:
        raise ValueError(f"Input has {data.shape[1]} features, model expects {vae.original_dim}.")
    # Same node names as VAE_encode.py, e.g. "PTM|[1]Acetyl" -> "PTM|1Acetyl".
    nodes = np.array([''.join(re.split(r'[][]', x)[:2]) for x in data.index])
    x_raw = data.values.astype(np.float64)
    print(f"Input shape        : {x_raw.shape}")

    # --- Real latent space and dimension filter ---
    mu, logvar = encode_all(vae, np.nan_to_num(x_raw, nan=0.0), args.batch_size)
    snr = mu.var(axis=0) / np.exp(logvar).mean(axis=0)
    keep = snr > args.snr_threshold
    print(f"Informative dims   : {keep.sum()} / {len(keep)} (snr > {args.snr_threshold:g})")
    centre = mu[:, keep].mean(axis=0)
    real = unit_rows(mu[:, keep] - centre).astype(np.float32)

    # --- Real cosine, upper triangle ---
    n = len(real)
    iu, ju = np.triu_indices(n, k=1)
    real_cos = (real @ real.T)[iu, ju]
    print(f"Real pairs         : {len(real_cos):,}")

    # --- Null: fake vectors scored against real rows ---
    if args.null_mode == "gaussian":
        cov = np.cov(mu[:, keep] - centre, rowvar=False)
        print("Null mode          : multivariate normal with the real latent covariance")
    elif args.null_mode == "project":
        projects = data.columns.str.split("//").str[0].to_numpy()
        blocks = [np.flatnonzero(projects == p) for p in pd.unique(projects)]
        print(f"Null mode          : within-project shuffle ({len(blocks)} projects)")
    else:
        blocks = [np.arange(x_raw.shape[1])]
        print("Null mode          : global shuffle")

    null_scores = []
    for s in range(args.n_null_sets):
        if args.null_mode == "gaussian":
            fake = rng.multivariate_normal(np.zeros(len(cov)), cov, size=n)
            null = unit_rows(fake).astype(np.float32)
            null_scores.append((null @ real.T).ravel())
        else:
            x_null = np.nan_to_num(shuffle_rows(x_raw, blocks, rng), nan=0.0)
            mu_null, _ = encode_all(vae, x_null, args.batch_size)
            null = unit_rows(mu_null[:, keep] - centre).astype(np.float32)
            # A shuffled row is not compared with its own source row.
            sim = null @ real.T
            np.fill_diagonal(sim, np.nan)
            sim = sim.ravel()
            null_scores.append(sim[~np.isnan(sim)])
        print(f"  null set {s + 1}/{args.n_null_sets} done")
    null_cos = np.concatenate(null_scores)
    del null_scores, vae
    tf.keras.backend.clear_session()
    print(f"Null scores        : {len(null_cos):,}")

    # --- Empirical p-values: share of null scores at least as extreme ---
    if args.alternative == "two-sided":
        real_stat, null_stat = np.abs(real_cos), np.sort(np.abs(null_cos))
    else:
        real_stat, null_stat = real_cos, np.sort(null_cos)
    n_null = len(null_stat)
    n_ge = n_null - np.searchsorted(null_stat, real_stat, side="left")
    pval = (n_ge + 1) / (n_null + 1)
    qval = stats.false_discovery_control(pval)

    # --- Threshold table: estimated FDR = expected null pairs above t / real pairs above t ---
    grid = np.round(np.arange(0.30, 0.96, 0.05), 2)
    sorted_real = np.sort(real_stat)
    table = []
    for t in grid:
        n_real = len(sorted_real) - np.searchsorted(sorted_real, t, side="left")
        frac_null = (n_null - np.searchsorted(null_stat, t, side="left")) / n_null
        expected_false = frac_null * len(real_stat)
        table.append({"threshold": t, "n_real_pairs": int(n_real),
                      "frac_null_pairs": frac_null, "expected_false_pairs": expected_false,
                      "est_fdr": expected_false / n_real if n_real else np.nan})
    table = pd.DataFrame(table)

    # --- Write ---
    out_dir = os.path.abspath(args.out_dir) if args.out_dir else model_fld
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.join(out_dir, f"{date_and_time}-{model_name}-cosine-{args.null_mode}-snr{args.snr_threshold:g}")
    out = pl.DataFrame({"nodeA": nodes[iu], "nodeB": nodes[ju], "cosine": real_cos,
                        "pval": pval, "qvalue": qval})
    if args.max_q is not None:
        out = out.filter(pl.col("qvalue") <= args.max_q)
    out = out.sort("pval")
    out.write_parquet(f"{stem}.parquet")
    table.to_csv(f"{stem}-thresholds.csv", index=False)

    qs = (0.001, 0.01, 0.05, 0.5, 0.95, 0.99, 0.999, 0.9999)
    params = {
        "model": model_fld,
        "data": os.path.abspath(args.data),
        "null_mode": args.null_mode,
        "n_null_sets": args.n_null_sets,
        "alternative": args.alternative,
        "snr_threshold": args.snr_threshold,
        "kept_dimensions": (np.flatnonzero(keep) + 1).tolist(),
        "seed": args.seed,
        "n_real_pairs": int(len(real_cos)),
        "n_null_scores": int(n_null),
        "real_cosine_quantiles": {str(q): float(np.quantile(real_cos, q)) for q in qs},
        "null_cosine_quantiles": {str(q): float(np.quantile(null_cos, q)) for q in qs},
        "n_q_below_0.01": int((qval <= 0.01).sum()),
        "n_q_below_0.05": int((qval <= 0.05).sum()),
    }
    with open(f"{stem}-params.json", "w") as f:
        json.dump(params, f, indent=2)

    # --- Report ---
    print("\nCosine quantiles      real      null")
    for q in qs:
        print(f"  {q:<8g}         {params['real_cosine_quantiles'][str(q)]:7.3f}   "
              f"{params['null_cosine_quantiles'][str(q)]:7.3f}")
    print(f"\nPairs with q <= 0.01 : {params['n_q_below_0.01']:,}")
    print(f"Pairs with q <= 0.05 : {params['n_q_below_0.05']:,}")
    print("\nThresholds (" + ("|cosine|" if args.alternative == "two-sided" else "cosine") + "):")
    print(table.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    print(f"\nWritten: {stem}.parquet ({len(out):,} pairs)")
    print(f"Written: {stem}-thresholds.csv")
    print(f"Written: {stem}-params.json")
    print(f"Finished in {round(time.perf_counter() - start)} second(s)")


if __name__ == "__main__":
    main()
