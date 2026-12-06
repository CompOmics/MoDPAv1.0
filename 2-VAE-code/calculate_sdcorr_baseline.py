#!/usr/bin/env python
# coding: utf-8
"""Baseline for calculate_sdcorr.py: signed distance correlation and the other
pair metrics computed directly on the occupancy matrix, with no VAE.

For every PTM pair the script computes the same columns as calculate_sdcorr.py:
Score (distance correlation with the sign of the Pearson correlation), pval
(distance correlation t-test), distance, PCC, CosineSimilarity and
EuclideanDistance, plus n_obs, the number of runs used for the pair.

Missing values (--missing):
  zero     (default) NaN -> 0, the same input the VAE sees. Every pair uses all runs.
           With about 9,400 PTMs this is about 44 M pairs at a few ms each, i.e.
           hours on a 16-core machine.
  pairwise Each pair is compared only on the runs where both PTMs are observed.
           Pairs with fewer than --min-overlap shared runs are skipped, as in
           DataFrame.corr(min_periods=...). Much faster on a sparse matrix.
In both modes, pairs where one PTM is constant over the runs used are skipped,
because Pearson and the t-test are undefined for them. The number of skipped
pairs is printed.

Output, in the folder of the data file or --out-dir:
<date>-baseline-<data>-<missing>-signed-distances.csv.gz

Node names are cleaned as in VAE_encode.py ("PTM|[1]Acetyl" -> "PTM|1Acetyl"), so
the output can be joined with the VAE results.
"""
import argparse
import concurrent.futures
import gzip
import math
import os
import re
import time
from datetime import datetime

import dcor
import numpy as np
import pandas as pd
import polars as pl
import scipy
from more_itertools import batched
from tqdm import tqdm

SCHEMA = {
    'nodeA': pl.Utf8, 'nodeB': pl.Utf8, 'Score': pl.Float64, 'pval': pl.Float64,
    'pval_perm': pl.Float64, 'distance': pl.Float64, 'PCC': pl.Float64, 'PCC_pval': pl.Float64,
    'CosineSimilarity': pl.Float64, 'EuclideanDistance': pl.Float64, 'n_obs': pl.Int32,
}

worker_x = None
worker_mask = None
worker_nodes = None
worker_min_overlap = None


def init_worker(x, mask, nodes, min_overlap):
    global worker_x, worker_mask, worker_nodes, worker_min_overlap
    worker_x, worker_mask, worker_nodes, worker_min_overlap = x, mask, nodes, min_overlap


def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Signed distance correlation for all PTM pairs on the occupancy matrix."
    )
    p.add_argument("data", type=str, help="Occupancy matrix, PTMs x runs (.pkl or .pkl.gz).")
    p.add_argument("--missing", choices=("zero", "pairwise"), default="zero",
                   help="zero: NaN -> 0, as in the VAE input. pairwise: use only the runs where "
                        "both PTMs are observed (default: zero).")
    p.add_argument("--min-overlap", type=int, default=10,
                   help="With --missing pairwise, minimum number of shared runs for a pair to be "
                        "scored (default: 10, at least 4 for the t-test).")
    p.add_argument("--out-dir", type=str, default=None,
                   help="Output folder (default: the folder of the data file).")
    p.add_argument("--workers", type=int, default=None,
                   help="Number of worker processes (default: all cores).")
    args = p.parse_args()
    if args.missing == "pairwise" and args.min_overlap < 4:
        p.error("--min-overlap must be at least 4 for the distance correlation t-test.")
    return args


def calculate_correlations_w_pval(i):
    """Score PTM i against every PTM j > i. Returns (DataFrame, number of skipped pairs)."""
    correlations = []
    skipped = 0
    n = len(worker_x)
    print(i + 1, '/', n - 1)
    ptmA = worker_nodes[i]
    if worker_mask is None:
        partners = range(i + 1, n)
    else:
        overlap = (worker_mask[i] & worker_mask[i + 1:]).sum(axis=1)
        partners = i + 1 + np.flatnonzero(overlap >= worker_min_overlap)
    for j in partners:
        if worker_mask is None:
            arrayA, arrayB = worker_x[i], worker_x[j]
        else:
            shared = worker_mask[i] & worker_mask[j]
            arrayA, arrayB = worker_x[i, shared], worker_x[j, shared]
        if np.ptp(arrayA) == 0 or np.ptp(arrayB) == 0:
            skipped += 1
            continue
        with np.errstate(divide='ignore'):
            d_ttest, _ = dcor.independence.distance_correlation_t_test(arrayA, arrayB)
        pearson, pearson_pval = scipy.stats.pearsonr(arrayA, arrayB)
        normA, normB = np.linalg.norm(arrayA), np.linalg.norm(arrayB)
        cos_sim = float(arrayA @ arrayB / (normA * normB))
        euclidean = float(np.linalg.norm(arrayA - arrayB))
        d = dcor.distance_correlation(arrayA, arrayB)
        signd = math.copysign(d, pearson)
        correlations.append({
            'nodeA': ptmA,
            'nodeB': worker_nodes[j],
            'Score': signd,
            'pval': d_ttest,
            'pval_perm': 1.0,  # Placeholder for permutation p-value (must be float)
            'distance': d,
            'PCC': pearson,
            'PCC_pval': pearson_pval,
            'CosineSimilarity': cos_sim,
            'EuclideanDistance': euclidean,
            'n_obs': len(arrayA),
        })
    return pl.DataFrame(correlations, schema=SCHEMA), skipped


def clean_tmp_files(list_of_files):
    for path in list_of_files:
        if os.path.exists(path):
            os.remove(path)


def main():
    # --- Setup ---
    start = time.perf_counter()
    date_and_time = datetime.today().strftime("%Y%m%d-%H%M")
    print(date_and_time)
    args = parse_cli()
    data_path = os.path.abspath(args.data)
    data_name = re.sub(r"\.pkl(\.gz)?$", "", os.path.basename(data_path))
    out_dir = os.path.abspath(args.out_dir) if args.out_dir else os.path.dirname(data_path)
    os.makedirs(out_dir, exist_ok=True)
    stem = f"baseline-{data_name}-{args.missing}"

    print(f"Loading data from  : {data_path}")
    data = pd.read_pickle(data_path)
    # Same node names as VAE_encode.py, e.g. "PTM|[1]Acetyl" -> "PTM|1Acetyl".
    nodes = np.array([''.join(re.split(r'[][]', x)[:2]) for x in data.index])
    x = data.values.astype(np.float64)
    print(f"Input shape        : {x.shape}  |  missing: {np.isnan(x).mean():.1%}")
    if args.missing == "zero":
        x = np.nan_to_num(x, nan=0.0)
        mask = None
        print("Missing values     : NaN -> 0")
    else:
        mask = ~np.isnan(x)
        print(f"Missing values     : pairwise, min overlap {args.min_overlap} runs")

    # --- Step 1: compute signed distances in batches ---
    partial_files = []
    n_skipped = 0
    try:
        batches = batched(range(len(x) - 1), n=1000)

        with concurrent.futures.ProcessPoolExecutor(
            max_workers=args.workers,
            initializer=init_worker,
            initargs=(x, mask, nodes, args.min_overlap)
        ) as executor:
            for batch_id, batch in enumerate(batches):
                results = []
                for df, skipped in executor.map(calculate_correlations_w_pval, batch):
                    n_skipped += skipped
                    if len(df) > 0:
                        results.append(df)
                if results:
                    correlations = pl.concat(results)
                    savepath = os.path.join(out_dir, f"{stem}-signed-distances-{batch_id}-partial.parquet")
                    partial_files.append(savepath)
                    correlations.write_parquet(savepath)
                    print(savepath)

        # --- Step 2: combine partial results ---
        combo = []
        for path in tqdm(partial_files):
            tmp = pl.read_parquet(path)
            if len(tmp) > 0:
                combo.append(tmp)

        if not combo:
            raise ValueError('No correlations were produced; all partial result files were empty.')

        combo = pl.concat(combo)
        combo = combo.sort('pval')
        print(combo)
        n_all_pairs = len(x) * (len(x) - 1) // 2
        print(f"Pairs scored       : {len(combo):,} / {n_all_pairs:,}")
        print(f"Pairs skipped      : {n_skipped:,} (constant vector on the runs used)")

        combo = combo.with_columns(
            pl.Series('qvalue', scipy.stats.false_discovery_control(combo['pval'].to_numpy())),
            pl.Series('qvalue_perm', scipy.stats.false_discovery_control(combo['pval_perm'].to_numpy())),
            pl.Series('qvalue_pcc', scipy.stats.false_discovery_control(combo['PCC_pval'].to_numpy()))
        )

        combined_savepath = os.path.join(out_dir, f"{date_and_time}-{stem}-signed-distances.csv.gz")
        with gzip.open(combined_savepath, 'wb', compresslevel=4) as f:
            combo.write_csv(f)
        print(f"Saved combined signed distances to {combined_savepath}")

        finish = time.perf_counter()
        print(f'Finished in {round(finish - start)} second(s)')

    finally:
        clean_tmp_files(partial_files)


if __name__ == '__main__':
    main()
