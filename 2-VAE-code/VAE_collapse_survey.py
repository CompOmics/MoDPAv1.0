#!/usr/bin/env python
# coding: utf-8
"""Survey latent-dimension collapse across every saved VAE under one or more folders.

*Diagnostic utility, not part of the routine pipeline.*

For each model folder (config.json + vae.weights.h5) the script encodes the input
matrix, keeps mu and logvar for every row, and computes per latent dimension:

- ``kl_nats``     raw KL from the prior, averaged over rows (same as
                  ``VAE_bilayer.kl_per_dimension``)
- ``mu_sd``       SD of mu across rows. Active units in the sense of Burda et al.
                  (2016) have mu_sd**2 > --au-threshold.
- ``post_sd``     root mean posterior variance, sqrt(mean(exp(logvar)))
- ``snr``         var(mu) / mean(exp(logvar)). Values well above 1 mean rows are
                  separated by more than their own posterior width, so the
                  dimension carries information even if its scale is small.

A dimension can have a small mu_sd and still be informative when its posterior is
narrower still, because the decoder can rescale it. KL alone does not separate the
two cases, so read mu_sd and snr together.

Outputs (in --out-dir):
- ``collapse_per_dimension.csv``  one row per model x latent dimension
- ``collapse_summary.csv``        one row per model
"""

import argparse
import glob
import hashlib
import json
import os

import numpy as np
import pandas as pd
import tensorflow as tf

from vae import VAE_bilayer


def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Survey latent-dimension collapse for all saved VAEs under the given folders."
    )
    p.add_argument("roots", nargs="+", help="Folders searched recursively for config.json + vae.weights.h5.")
    p.add_argument("--data", type=str, default=None,
                   help="Input matrix (.pkl or .pkl.gz). If omitted, the nearest original.pkl.gz "
                        "found walking up from each model folder is used.")
    p.add_argument("--out-dir", type=str, default=".", help="Output folder (default: current folder).")
    p.add_argument("--batch-size", type=int, default=1024, help="Encoding batch size (default: 1024).")
    p.add_argument("--kl-threshold", type=float, default=0.01,
                   help="KL in nats above which a dimension counts as KL-active (default: 0.01).")
    p.add_argument("--au-threshold", type=float, default=0.01,
                   help="var(mu) above which a dimension counts as an active unit (default: 0.01).")
    p.add_argument("--snr-threshold", type=float, default=1.0,
                   help="var(mu) / mean posterior variance above which a dimension counts as "
                        "informative (default: 1).")
    p.add_argument("--low-sd", type=float, default=0.2,
                   help="mu SD below which a dimension is flagged as low-scale (default: 0.2).")
    return p.parse_args()


def find_model_folders(roots: list[str]) -> list[str]:
    folders = set()
    for root in roots:
        for cfg in glob.glob(os.path.join(root, "**", "config.json"), recursive=True):
            folder = os.path.dirname(os.path.abspath(cfg))
            if os.path.isfile(os.path.join(folder, "vae.weights.h5")):
                folders.add(folder)
    return sorted(folders)


def resolve_data_path(model_folder: str, requested: str | None) -> str:
    if requested is not None:
        return os.path.abspath(requested)
    folder = model_folder
    while True:
        candidate = os.path.join(folder, "original.pkl.gz")
        if os.path.isfile(candidate):
            return candidate
        parent = os.path.dirname(folder)
        if parent == folder:
            raise FileNotFoundError(
                f"No original.pkl.gz found above {model_folder}. Pass the matrix with --data."
            )
        folder = parent


def sha256_of(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def encode_all(vae, x: np.ndarray, batch_size: int) -> tuple[np.ndarray, np.ndarray]:
    mu_chunks, logvar_chunks = [], []
    for start in range(0, len(x), batch_size):
        chunk = tf.convert_to_tensor(x[start:start + batch_size], dtype=tf.float64)
        mu, logvar = vae.encode(chunk, training=False)
        mu_chunks.append(mu.numpy())
        logvar_chunks.append(logvar.numpy())
    return np.concatenate(mu_chunks), np.concatenate(logvar_chunks)


def per_dimension_table(mu: np.ndarray, logvar: np.ndarray) -> pd.DataFrame:
    var_post = np.exp(logvar)
    kl = (-0.5 * (1.0 + logvar - mu ** 2 - var_post)).mean(axis=0)
    mu_var = mu.var(axis=0)
    mean_var_post = var_post.mean(axis=0)
    return pd.DataFrame({
        "latent_dimension": np.arange(1, mu.shape[1] + 1),
        "kl_nats": kl,
        "mu_mean": mu.mean(axis=0),
        "mu_sd": np.sqrt(mu_var),
        "post_sd": np.sqrt(mean_var_post),
        "snr": mu_var / mean_var_post,
    })


def main() -> None:
    args = parse_cli()
    folders = find_model_folders(args.roots)
    if not folders:
        raise SystemExit(f"No model folders found under {args.roots}.")
    print(f"Found {len(folders)} model folder(s).")

    data_cache, sha_cache = {}, {}
    per_dim, summary = [], []

    for i, folder in enumerate(folders, 1):
        name = os.path.basename(folder)
        print(f"\n[{i}/{len(folders)}] {name}")
        try:
            data_path = resolve_data_path(folder, args.data)
            if data_path not in data_cache:
                print(f"  Loading data from : {data_path}")
                data_cache[data_path] = pd.read_pickle(data_path).fillna(0).values.astype(np.float64)
            x = data_cache[data_path]

            # Warn when the matrix differs from the one the model was trained on.
            prov_path = os.path.join(folder, "provenance.json")
            if os.path.isfile(prov_path):
                with open(prov_path) as f:
                    expected = json.load(f).get("input_sha256")
                if expected:
                    if data_path not in sha_cache:
                        sha_cache[data_path] = sha256_of(data_path)
                    if sha_cache[data_path] != expected:
                        print(f"  WARNING: {data_path} does not match input_sha256 in provenance.json.")

            vae = VAE_bilayer.load_vae(folder)
            if x.shape[1] != vae.original_dim:
                raise ValueError(f"input has {x.shape[1]} features, model expects {vae.original_dim}")

            mu, logvar = encode_all(vae, x, args.batch_size)
            table = per_dimension_table(mu, logvar)
            table["kl_active"] = table["kl_nats"] > args.kl_threshold
            table["active_unit"] = table["mu_sd"] ** 2 > args.au_threshold
            table["informative"] = table["snr"] > args.snr_threshold
            table["low_scale"] = table["mu_sd"] < args.low_sd
            table.insert(0, "model", name)
            per_dim.append(table)

            n = len(table)
            row = {
                "model": name,
                "model_path": folder,
                "loss_type": vae.loss_type,
                "latent_dim": n,
                "kl_total": table["kl_nats"].sum(),
                "n_kl_active": int(table["kl_active"].sum()),
                "n_active_units": int(table["active_unit"].sum()),
                "n_informative": int(table["informative"].sum()),
                "frac_informative": table["informative"].mean(),
                "n_low_scale": int(table["low_scale"].sum()),
                "n_low_scale_informative": int((table["low_scale"] & table["informative"]).sum()),
                "mu_sd_median": table["mu_sd"].median(),
                "mu_sd_min": table["mu_sd"].min(),
                "snr_median": table["snr"].median(),
                "snr_min": table["snr"].min(),
            }
            summary.append(row)
            print(f"  latent dims {n} | KL-active {row['n_kl_active']} | active units {row['n_active_units']} "
                  f"| informative {row['n_informative']} ({row['frac_informative']:.1%}) | low-scale {row['n_low_scale']} "
                  f"(of which informative {row['n_low_scale_informative']})")
            del vae
            tf.keras.backend.clear_session()
        except Exception as e:
            print(f"  FAILED: {e}")
            summary.append({"model": name, "model_path": folder, "error": str(e)})

    os.makedirs(args.out_dir, exist_ok=True)
    per_dim_path = os.path.join(args.out_dir, "collapse_per_dimension.csv")
    summary_path = os.path.join(args.out_dir, "collapse_summary.csv")
    if per_dim:
        pd.concat(per_dim, ignore_index=True).to_csv(per_dim_path, index=False)
        print(f"\nWritten: {per_dim_path}")
    summary_df = pd.DataFrame(summary)
    if "frac_informative" in summary_df:
        summary_df = summary_df.sort_values("frac_informative", ascending=False, na_position="last")
    summary_df.to_csv(summary_path, index=False)
    print(f"Written: {summary_path}")
    print("\n" + summary_df.drop(columns=["model_path"]).to_string(index=False, float_format=lambda v: f"{v:.4g}"))


if __name__ == "__main__":
    main()
