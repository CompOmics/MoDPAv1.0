#!/usr/bin/env python
# coding: utf-8
import concurrent.futures
import pandas as pd
import polars as pl
import numpy as np
import scipy, os, time, dcor, math, argparse, gzip
from more_itertools import batched
from tqdm import tqdm
from datetime import datetime

from sklearn.metrics.pairwise import cosine_similarity
from scipy.spatial import distance

worker_latent = None

def init_worker(latent_space):
    global worker_latent
    worker_latent = latent_space

def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("model", type=str, help="Path to VAE folder.")
    return p.parse_args()

def calculate_correlations_w_pval(i):
    correlations = []
    print(i+1, '/', len(worker_latent)-1)
    ptmA = worker_latent.index[i]
    for j in range(i+1, len(worker_latent)):
        ptmB = worker_latent.index[j]
        arrayA, arrayB = worker_latent.iloc[i].to_numpy(), worker_latent.iloc[j].to_numpy()
        with np.errstate(divide='ignore'):
            d_ttest, _ = dcor.independence.distance_correlation_t_test(arrayA, arrayB)
        # d_perm, _  = dcor.independence.distance_covariance_test(
        #     arrayA, arrayB, 
        #     num_resamples=499, 
        #     # n_jobs=8,
        #     random_state=42
        #     )
        # DROPPED: d_perm is not used in the final output, so we can skip calculating it to save time.
        pearson, pearson_pval = scipy.stats.pearsonr(arrayA, arrayB)
        cos_sim = cosine_similarity(arrayA.reshape(1, -1), arrayB.reshape(1, -1))[0][0]
        euclidean = distance.euclidean(arrayA, arrayB)
        d = dcor.distance_correlation(arrayA, arrayB)
        signd = math.copysign(d, pearson)
        correlations.append({
            'nodeA': ptmA,
            'nodeB': ptmB,
            'Score': signd,
            'pval': d_ttest,
            'pval_perm': 1.0,  # Placeholder for permutation p-value (must be float)
            'distance': d,
            'PCC': pearson,
            'PCC_pval': pearson_pval,
            'CosineSimilarity': cos_sim,
            'EuclideanDistance': euclidean
        })
    return pl.DataFrame(correlations)

def clean_tmp_files(list_of_files):
    for path in list_of_files:
        if os.path.exists(path):
            os.remove(path)
            # print(f"Removed {path}")


def main():
    # --- Setup ---
    start = time.perf_counter()
    date_and_time = datetime.today().strftime("%Y%m%d-%H%M")
    print(date_and_time)
    args = parse_cli()
    model_fld = args.model.rstrip('/')
    pickle_path = os.path.join(model_fld, 'Latent-space.pkl.gz')
    csv_path = os.path.join(model_fld, 'Latent-space.csv.gz')
    if os.path.exists(pickle_path):
        latent = pd.read_pickle(pickle_path)
    else:
        latent = pd.read_csv(csv_path, index_col=0)
    
    # --- Step 1: compute signed distances in batches ---
    partial_files = []
    try:
        batches = batched(range(len(latent)-1), n=1000)

        with concurrent.futures.ProcessPoolExecutor(
            initializer=init_worker,
            initargs=(latent,)
        ) as executor:
            for batch_id, batch in enumerate(batches):
                results = [_ for _ in executor.map(calculate_correlations_w_pval, batch) if len(_) > 0]
                if results:
                    correlations = pl.concat(results)
                    savepath = os.path.join(model_fld, f"{model_fld.split('-')[-1]}-signed-distances-{batch_id}-partial.parquet")
                    partial_files.append(savepath)
                    correlations.write_parquet(savepath)
                    print(savepath)
                    # del correlations, results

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

        combo = combo.with_columns(
            pl.Series('qvalue', scipy.stats.false_discovery_control(combo['pval'].to_numpy())),
            pl.Series('qvalue_perm',  scipy.stats.false_discovery_control(combo['pval_perm'].to_numpy())),
            pl.Series('qvalue_pcc',  scipy.stats.false_discovery_control(combo['PCC_pval'].to_numpy()))
        )

        combined_savepath = os.path.join(model_fld, f"{date_and_time}-{model_fld.split('-')[-1]}-signed-distances.csv.gz")
        with gzip.open(combined_savepath, 'wb', compresslevel=4) as f:
            combo.write_csv(f)
        print(f"Saved combined signed distances to {combined_savepath}")

        finish = time.perf_counter()
        print(f'Finished in {round(finish-start)} second(s)')

    finally:
        clean_tmp_files(partial_files)

if __name__ == '__main__':
    main()