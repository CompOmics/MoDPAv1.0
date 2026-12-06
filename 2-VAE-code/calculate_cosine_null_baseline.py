#!/usr/bin/env python
# coding: utf-8
"""Baseline for calculate_cosine_null.py: PTM-pair cosine computed directly on the
occupancy matrix, with no VAE.

Steps:

1. Load the occupancy matrix (PTMs x runs, NaN = not observed).
2. Choose how missing values are handled (--missing):
   zero     (default) NaN -> 0, the same input the VAE sees. Each PTM is a vector
            over all runs. Co-detection drives much of the similarity.
   pairwise Each pair is compared only on the runs where both PTMs are observed.
            Pairs with fewer than --min-overlap shared runs get no score. This is
            the cosine analogue of DataFrame.corr(min_periods=...).
3. Centre each run (column) on its mean over all PTMs. In pairwise mode the mean
   uses the observed values only. This is the analogue of centring each latent
   dimension in calculate_cosine_null.py.
4. Compute the cosine for all real PTM pairs.
5. Null: fake PTM vectors that are related to no real PTM by construction, and
   the cosine between every fake vector and every real PTM.
   --null-mode gaussian (default with --missing zero) draws the fake vectors from
   a multivariate normal with the covariance of the centred real matrix. Not
   available with --missing pairwise, because a normal draw has no missing values.
   --null-mode global and --null-mode project shuffle each PTM row across all runs
   (global) or within each project, i.e. the column prefix before '//' (project).
   Missing entries move with the values. Unlike in the VAE script, no encoder is
   involved, so the shuffled rows are a valid permutation null here.
   --null-mode project is the default with --missing pairwise.
6. Empirical p-value per real pair against the pooled null scores, then
   Benjamini-Hochberg q-values.

Outputs, in the folder of the data file or --out-dir:
- <date>-baseline-<data>-cosine-<missing>-<null mode>.parquet: nodeA, nodeB, cosine,
  n_obs, pval, qvalue (n_obs = runs used for the pair)
- <date>-baseline-<data>-cosine-<missing>-<null mode>-thresholds.csv: real and null pair
  counts and estimated FDR at a grid of cosine thresholds
- <date>-baseline-<data>-cosine-<missing>-<null mode>-params.json: settings and the null
  quantiles

Node names are cleaned as in VAE_encode.py ("PTM|[1]Acetyl" -> "PTM|1Acetyl"), so
the output can be joined with the VAE results.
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
from scipy import stats


def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Cosine similarity for all PTM pairs on the occupancy matrix, with an empirical null."
    )
    p.add_argument("data", type=str, help="Occupancy matrix, PTMs x runs (.pkl or .pkl.gz).")
    p.add_argument("--missing", choices=("zero", "pairwise"), default="zero",
                   help="zero: NaN -> 0, as in the VAE input. pairwise: use only the runs where "
                        "both PTMs are observed (default: zero).")
    p.add_argument("--min-overlap", type=int, default=10,
                   help="With --missing pairwise, minimum number of shared runs for a pair to get "
                        "a score (default: 10).")
    p.add_argument("--null-mode", choices=("gaussian", "global", "project"), default=None,
                   help="gaussian: fake vectors from a normal with the real covariance (zero mode "
                        "only). global / project: shuffle each row over all runs or within each "
                        "project. Default: gaussian with --missing zero, project with --missing pairwise.")
    p.add_argument("--n-null-sets", type=int, default=1,
                   help="Number of fake sets, each with one fake vector per PTM. The null has "
                        "about n_null_sets x n_PTMs x n_PTMs scores (default: 1).")
    p.add_argument("--alternative", choices=("two-sided", "greater"), default="two-sided",
                   help="two-sided tests |cosine|, so negative edges can be significant too; "
                        "greater tests positive cosine only (default: two-sided).")
    p.add_argument("--max-q", type=float, default=None,
                   help="Write only pairs with qvalue <= this. Default: write all pairs.")
    p.add_argument("--out-dir", type=str, default=None,
                   help="Output folder (default: the folder of the data file).")
    p.add_argument("--block-size", type=int, default=2000,
                   help="PTM rows scored per block, to limit memory (default: 2000).")
    p.add_argument("--seed", type=int, default=42, help="Seed for the null (default: 42).")
    args = p.parse_args()
    if args.null_mode is None:
        args.null_mode = "gaussian" if args.missing == "zero" else "project"
    if args.missing == "pairwise" and args.null_mode == "gaussian":
        p.error("--null-mode gaussian needs --missing zero; use global or project with pairwise.")
    return args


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


class Scorer:
    """Prepare matrices for cosine scoring under one missing-value mode.

    prepare() turns a raw matrix (NaN = missing) into the arrays that score()
    needs. The column centre always comes from the real matrix, so the null
    rows are centred the same way as the real rows.
    """

    def __init__(self, x_real: np.ndarray, missing: str, min_overlap: int):
        self.missing = missing
        self.min_overlap = min_overlap
        if missing == "zero":
            self.centre = np.nan_to_num(x_real, nan=0.0).mean(axis=0)
        else:
            # A run with no observed value gets centre 0; it never enters a pair anyway.
            n_obs = (~np.isnan(x_real)).sum(axis=0)
            self.centre = np.nansum(x_real, axis=0) / np.maximum(n_obs, 1)

    def prepare(self, x: np.ndarray) -> dict:
        mask = ~np.isnan(x)
        if self.missing == "zero":
            z = unit_rows(np.nan_to_num(x, nan=0.0) - self.centre).astype(np.float32)
            return {"z": z, "n_obs": np.full(len(x), x.shape[1], dtype=np.int32)}
        z = np.where(mask, x - self.centre, 0.0).astype(np.float32)
        return {"z": z, "z2": z * z, "m": mask.astype(np.float32)}

    def score(self, a: dict, b: dict) -> tuple[np.ndarray, np.ndarray]:
        """Cosine (len(a) x len(b)) and number of runs used per pair.

        Pairwise mode: NaN cosine where the overlap is below min_overlap or
        one vector is constant zero (after centring) on the overlap.
        """
        dot = a["z"] @ b["z"].T
        if self.missing == "zero":
            return dot, np.broadcast_to(a["n_obs"][:, None], dot.shape)
        overlap = a["m"] @ b["m"].T
        norm2 = (a["z2"] @ b["m"].T) * (a["m"] @ b["z2"].T)
        with np.errstate(invalid="ignore", divide="ignore"):
            cos = dot / np.sqrt(norm2)
        cos[(overlap < self.min_overlap) | (norm2 <= 0)] = np.nan
        return cos, overlap.astype(np.int32)


def subset(d: dict, rows: slice) -> dict:
    return {k: v[rows] for k, v in d.items()}


def main() -> None:
    args = parse_cli()
    start = time.perf_counter()
    date_and_time = datetime.today().strftime("%Y%m%d-%H%M")
    rng = np.random.default_rng(args.seed)
    data_path = os.path.abspath(args.data)
    data_name = re.sub(r"\.pkl(\.gz)?$", "", os.path.basename(data_path))

    print(f"Loading data from  : {data_path}")
    data = pd.read_pickle(data_path)
    # Same node names as VAE_encode.py, e.g. "PTM|[1]Acetyl" -> "PTM|1Acetyl".
    nodes = np.array([''.join(re.split(r'[][]', x)[:2]) for x in data.index])
    x_raw = data.values.astype(np.float64)
    n = len(x_raw)
    print(f"Input shape        : {x_raw.shape}  |  missing: {np.isnan(x_raw).mean():.1%}")
    print(f"Missing values     : {args.missing}"
          + (f" (min overlap {args.min_overlap} runs)" if args.missing == "pairwise" else " (NaN -> 0)"))

    scorer = Scorer(x_raw, args.missing, args.min_overlap)
    real = scorer.prepare(x_raw)

    # --- Real cosine, upper triangle, in row blocks ---
    cos_parts, nobs_parts, i_parts, j_parts = [], [], [], []
    for r0 in range(0, n, args.block_size):
        r1 = min(r0 + args.block_size, n)
        cos, nobs = scorer.score(subset(real, slice(r0, r1)), subset(real, slice(r0, n)))
        bi, bj = np.nonzero(np.triu(np.ones(cos.shape, dtype=bool), k=1))
        ok = ~np.isnan(cos[bi, bj])
        cos_parts.append(cos[bi, bj][ok])
        nobs_parts.append(nobs[bi, bj][ok])
        i_parts.append((bi[ok] + r0).astype(np.int32))
        j_parts.append((bj[ok] + r0).astype(np.int32))
    real_cos = np.concatenate(cos_parts)
    real_nobs = np.concatenate(nobs_parts)
    iu, ju = np.concatenate(i_parts), np.concatenate(j_parts)
    del cos_parts, nobs_parts, i_parts, j_parts
    n_all_pairs = n * (n - 1) // 2
    print(f"Real pairs         : {len(real_cos):,} scored / {n_all_pairs:,}")
    if len(real_cos) == 0:
        raise ValueError("No PTM pair has a score; lower --min-overlap?")

    # --- Null: fake vectors scored against real rows ---
    if args.null_mode == "gaussian":
        xc = np.nan_to_num(x_raw, nan=0.0) - scorer.centre
        cov = np.cov(xc, rowvar=False)
        del xc
        print("Null mode          : multivariate normal with the real covariance")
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
            # The fake vectors are already centred (mean 0), so add the centre back
            # before prepare() subtracts it again.
            fake = rng.multivariate_normal(np.zeros(len(cov)), cov, size=n, method="eigh")
            null = scorer.prepare(fake + scorer.centre)
        else:
            null = scorer.prepare(shuffle_rows(x_raw, blocks, rng))
        for r0 in range(0, n, args.block_size):
            r1 = min(r0 + args.block_size, n)
            sim, _ = scorer.score(subset(null, slice(r0, r1)), real)
            if args.null_mode != "gaussian":
                # A shuffled row is not compared with its own source row.
                sim[np.arange(r1 - r0), np.arange(r0, r1)] = np.nan
            sim = sim.ravel()
            null_scores.append(sim[~np.isnan(sim)])
        print(f"  null set {s + 1}/{args.n_null_sets} done")
    null_cos = np.concatenate(null_scores)
    del null_scores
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
    out_dir = os.path.abspath(args.out_dir) if args.out_dir else os.path.dirname(data_path)
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.join(out_dir, f"{date_and_time}-baseline-{data_name}-cosine-{args.missing}-{args.null_mode}")
    out = pl.DataFrame({"nodeA": nodes[iu], "nodeB": nodes[ju], "cosine": real_cos,
                        "n_obs": real_nobs, "pval": pval, "qvalue": qval})
    if args.max_q is not None:
        out = out.filter(pl.col("qvalue") <= args.max_q)
    out = out.sort("pval")
    out.write_parquet(f"{stem}.parquet")
    table.to_csv(f"{stem}-thresholds.csv", index=False)

    qs = (0.001, 0.01, 0.05, 0.5, 0.95, 0.99, 0.999, 0.9999)
    params = {
        "data": data_path,
        "missing": args.missing,
        "min_overlap": args.min_overlap if args.missing == "pairwise" else None,
        "null_mode": args.null_mode,
        "n_null_sets": args.n_null_sets,
        "alternative": args.alternative,
        "seed": args.seed,
        "n_ptms": int(n),
        "n_runs": int(x_raw.shape[1]),
        "n_all_pairs": int(n_all_pairs),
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
