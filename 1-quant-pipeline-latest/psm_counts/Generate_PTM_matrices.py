#!/usr/bin/env python
# coding: utf-8
import polars as pl
import pandas as pd
import re, argparse, os, time
from datetime import datetime
from PTMmap import Fasta

def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("input_path", type=existing_file, help="Path to the input CSV file (***_PTMs_counts_relative.csv.gz).")
    p.add_argument('-t', '--targets', dest='target_fasta_path', type=existing_file, default=None,
                   help="Path to FASTA file with target proteins to keep.")
    p.add_argument('-c', '--contaminants', dest='contam_fasta_path', type=existing_file, default=None,
                   help="Path to FASTA file with contaminant proteins to remove.")
    p.add_argument('-m', '--myptms', dest='myptms', type=existing_file, default='./PTMs-of-interest.csv',
                   help="Path to list of PTMs to analyze. (default: ./PTMs-of-interest.csv)")
    return p.parse_args()

def existing_file(path: str) -> str:
    if not os.path.isfile(path):
        raise argparse.ArgumentTypeError(f"File not found! --> {path}")
    return path

# def existing_folder(path: str) -> str:
#     if not os.path.isdir(path):
#         raise argparse.ArgumentTypeError(f"Folder not found! --> {path}")
#     return path

def get_protein_set_from_fasta(fasta_path):
    fasta = {}
    Fasta.getFasta(fasta_path, fasta)
    return set(fasta.keys())


def get_MoDPA_matrix_newer(relcounts_, myptms_):
    RES, ID, MOD = myptms_
    mod_of_interest = f"{RES}|[{ID}]{MOD}"

    relcounts_ = relcounts_[relcounts_.PTM_type == mod_of_interest]

    try:
        return relcounts_.pivot(columns='file_name', index='PTM_ID', values='relative_psm_counts')
    except ValueError:
        pass

    # Duplicate (PTM_ID, file_name) pairs: keep the maximum value and only
    # PTMs observed in at least 10 files.
    tmp = relcounts_.groupby(['PTM_ID', 'file_name'])['relative_psm_counts'].max().unstack('file_name')
    tmp = tmp[tmp.notna().sum(axis=1) >= 10]
    return tmp.sort_index().sort_index(axis=1)


def generate_ptm_submatrices(
    input_path,
    target_fasta_path=None,
    contam_fasta_path=None,
    myptms='./PTMs-of-interest.csv'
    ):
    # --- Prefiltering ---
    if target_fasta_path:
        prot_targets = get_protein_set_from_fasta(target_fasta_path)
        print('# Target proteins =', len(prot_targets))
    if contam_fasta_path:
        prot_contaminants = get_protein_set_from_fasta(contam_fasta_path)
        print('# Contaminants =', len(prot_contaminants))

    relcounts = pl.scan_parquet(input_path) if input_path.endswith('.parquet') else pl.scan_csv(input_path)
    relcounts = relcounts.select(
        ['file_name', 'UniAcc', 'ptm_loc', 'ptm_res', 'ptm_name', 'classification', 'relative_psm_counts']
    )
    # .filter(
    #     (pl.col('relative_psm_counts') > 0) &
    #     (pl.col('relative_psm_counts') < 1)
    # )
    if target_fasta_path:
        relcounts = relcounts.filter(
            pl.col('UniAcc').is_in(prot_targets)
        )
    if contam_fasta_path:
        relcounts = relcounts.filter(
            ~pl.col('UniAcc').is_in(prot_contaminants)
        )
    relcounts = relcounts.collect(engine="streaming")
    print('Shape after filtering:', relcounts.shape)  # shape only available after collect
    print("PTMs in dataset:")
    print(relcounts.select('ptm_name').unique())

    # --- MoDPA matrix computation ---
    relcounts = relcounts.with_columns(
        pl.concat_str('UniAcc', 'ptm_loc', 'ptm_res', 'ptm_name', separator='|').alias('PTM_ID'),
        pl.concat_str('ptm_res', 'ptm_name', separator='|').alias('PTM_type'),
    )
    print('#Raw files =', relcounts.select('file_name').n_unique())
    print('#Modifications =', relcounts.select('PTM_ID').n_unique())
    print(relcounts['ptm_name'].value_counts(sort=True))

    myptms = pl.read_csv(myptms)
    myptms = myptms.rows()
    print(myptms)

    # Convert only the rows of the PTMs of interest to pandas.
    my_ptm_types = [f"{res}|[{uid}]{mod}" for res, uid, mod in myptms]
    relcounts = relcounts.filter(pl.col('PTM_type').is_in(my_ptm_types)).to_pandas()

    parent_dir, input_filename = os.path.split(input_path)
    prefix = re.sub(r'_PTMs_counts_relative\.(parquet|csv\.gz)$', '', input_filename)
    out_dir = os.path.join(
        parent_dir, 
        f'MoDPA_matrices_{prefix}'
    )
    os.makedirs(out_dir, exist_ok=True)
    for n, mod in enumerate(myptms):
        savepath = f'{out_dir}/MoDPA_Rel_[{mod[1]}]{mod[2]}_{mod[0]}.pkl.gz'
        relcounts_matrix = get_MoDPA_matrix_newer(relcounts, mod)
        if len(relcounts_matrix) > 0:
            relcounts_matrix.T.to_pickle(savepath, compression={'method': 'gzip', 'compresslevel': 4})
            print(n + 1, '/', len(myptms), '\t',
                  savepath, relcounts_matrix.size, relcounts_matrix.notna().sum().sum())
        else:
            print(n + 1, '/', len(myptms), '\t',
                  mod, relcounts_matrix.size, relcounts_matrix.notna().sum().sum())
    return out_dir


def main():
    start = time.perf_counter()
    args = parse_cli()
    generate_ptm_submatrices(
        input_path=args.input_path,
        target_fasta_path=args.target_fasta_path,
        contam_fasta_path=args.contam_fasta_path,
        myptms=args.myptms
    )
    finish = time.perf_counter()
    print(f'Finished in {round(finish-start)} second(s)')

if __name__ == "__main__":
    main()


