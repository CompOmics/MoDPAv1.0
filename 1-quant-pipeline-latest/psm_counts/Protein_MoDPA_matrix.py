#!/usr/bin/env python
# coding: utf-8
"""Build a protein-by-MS-run relative abundance matrix from summed protein PSM counts."""
import argparse
import os
import re
import time

import numpy as np
import pandas as pd
import polars as pl


def existing_file(path: str) -> str:
    if not os.path.isfile(path):
        raise argparse.ArgumentTypeError(f"File not found! --> {path}")
    return path


def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Pivot summed protein PSM counts into a protein-by-MS-run matrix of relative "
            "abundances, scaled to [0, 1] per protein, and save it as a pickle."
        )
    )
    p.add_argument("input_path", type=existing_file,
                   help="Path to <prefix>_protein_abundance_counts.parquet (Protein_abundance_from_counts.py output).")
    p.add_argument("-o", "--output", default=None,
                   help="Output pickle path (default: <prefix>-proteins-thresh<t>r<t>c-minpep<n>.pkl.gz next to the input).")
    p.add_argument("-n", "--min-peptides", dest="min_peptides", type=int, default=2,
                   help="Minimum number of distinct peptides per protein and MS run (default: 2).")
    p.add_argument("-t", "--thresh", dest="thresh", type=int, default=10,
                   help="Minimum number of proteins per MS run and of MS runs per protein (default: 10).")
    p.add_argument("-c", "--contaminants", dest="contam_fasta_path", type=existing_file, default=None,
                   help="Path to FASTA file with contaminant proteins to remove.")
    return p.parse_args()


def output_path(input_path: str, requested_path: str | None, thresh: int, min_peptides: int) -> str:
    if requested_path:
        return requested_path
    input_filename = os.path.basename(input_path)
    prefix = re.sub(r"_?protein_abundance_counts\.(parquet|csv\.gz|csv)$", "", input_filename)
    if prefix == input_filename:
        prefix = os.path.splitext(input_filename)[0]
    return os.path.join(
        os.path.dirname(input_path),
        f"{prefix}-proteins-thresh{thresh}r{thresh}c-minpep{min_peptides}.pkl.gz",
    )


def get_protein_set_from_fasta(fasta_path):
    from PTMmap import Fasta
    fasta = {}
    Fasta.getFasta(fasta_path, fasta)
    return set(fasta.keys())


def get_protein_modpa_matrix(
    input_path,
    min_peptides=2,
    thresh=10,
    contam_fasta_path=None,
):
    scan_table = pl.scan_parquet if input_path.endswith(".parquet") else pl.scan_csv
    counts = scan_table(input_path).filter(
        pl.col("n_peptides") >= min_peptides
    ).select(
        "file_name", "UniAcc", "protein_psm_counts"
    )
    if contam_fasta_path:
        prot_contaminants = get_protein_set_from_fasta(contam_fasta_path)
        print("# Contaminants =", len(prot_contaminants))
        counts = counts.filter(~pl.col("UniAcc").is_in(prot_contaminants))

    # Size factor per MS run: total PSM count of the run divided by the median total over all runs.
    # It is computed before the observation filters, so it does not depend on which proteins
    # are retained in other runs.
    counts = counts.with_columns(
        pl.col("protein_psm_counts").sum().over("file_name").alias("run_total")
    ).with_columns(
        (pl.col("run_total") / pl.col("run_total").median()).alias("size_factor")
    )

    # Same order as MoDPA._filter_matrix: MS runs (columns) first, then proteins (rows)
    # among the surviving runs. Single pass, not iterated to convergence.
    counts = counts.filter(
        pl.len().over("file_name") >= thresh  # Keep runs containing at least <thresh> proteins
    ).filter(
        pl.len().over("UniAcc") >= thresh  # Keep proteins detected in at least <thresh> retained runs
    ).with_columns(
        (pl.col("protein_psm_counts") / pl.col("size_factor")).log1p().alias("log_norm_counts")
    ).with_columns(
        (
            pl.col("log_norm_counts") / pl.col("log_norm_counts").max().over("UniAcc")
        ).alias("scaled_counts")  # Scale each protein to its maximum observed value
    ).select(
        "UniAcc", "file_name", "scaled_counts"
    ).collect(engine="streaming")

    if counts.is_empty():
        raise ValueError("No proteins left after filtering.")

    # Scatter the long table into a dense array; faster and lighter than a pandas pivot
    # at ~10^4 x 10^4. Missing protein/run pairs stay NaN, as in the PTM matrices.
    proteins = counts["UniAcc"].unique().sort()
    runs = counts["file_name"].unique().sort()
    row_idx = counts["UniAcc"].cast(pl.Enum(proteins)).to_physical().to_numpy()
    col_idx = counts["file_name"].cast(pl.Enum(runs)).to_physical().to_numpy()
    values = np.full((len(proteins), len(runs)), np.nan)
    values[row_idx, col_idx] = counts["scaled_counts"].to_numpy()

    matrix = pd.DataFrame(values, index=proteins.to_list(), columns=runs.to_list())
    print("Matrix size =", matrix.shape)
    print(f"% non-missing cells = {counts.height / values.size:.2%}")
    print("value range =", [np.nanmin(values), np.nanmax(values)])
    return matrix


def main():
    start = time.perf_counter()
    args = parse_cli()
    matrix = get_protein_modpa_matrix(
        args.input_path,
        min_peptides=args.min_peptides,
        thresh=args.thresh,
        contam_fasta_path=args.contam_fasta_path,
    )
    outpath = output_path(args.input_path, args.output, args.thresh, args.min_peptides)
    os.makedirs(os.path.dirname(os.path.abspath(outpath)), exist_ok=True)
    matrix.to_pickle(outpath)  # compression inferred from the extension
    print("Saved protein MoDPA matrix to:", outpath)
    print(f"Finished in {round(time.perf_counter() - start)} second(s)")


if __name__ == "__main__":
    main()
