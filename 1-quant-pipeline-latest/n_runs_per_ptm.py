#!/usr/bin/env python
# coding: utf-8
"""
Count in how many MS runs each PTM event is detected (the N-runs-per-ptm table).

A PTM event is one (UniAcc, ptm_loc, ptm_res, ptm_name, classification). For each event
the output gives:

    n_runs              number of MS runs (file_name values) in which the event is detected
    mean_psm_counts     mean PSM count of the event over those runs, rounded to 1 decimal
    median_psm_counts   median PSM count of the event over those runs

The input is either:

* <prefix>_PTMs_counts_relative.parquet (Relative_counts.py output), used as is; or
* <prefix>_Peptidoforms_counts_mapped.parquet (Map_and_count_peptides.py or
  Group_fractions.py output). Relative_counts.get_relative_ptms() is run on it first,
  which writes <prefix>_PTMs_counts_relative.parquet next to the input.

"Detected" therefore means what Relative_counts.py keeps: peptidoforms with at least 2
PSMs, no N-/C-terminal, semi-tryptic or ragged peptides, and at least 3 PSMs for the
event in that run. Unmodified residues ([0]Unmod) are left out.

If the input was grouped with Group_fractions.py, file_name holds fraction-group IDs,
so n_runs counts samples rather than raw files.

Example
-------
    python n_runs_per_ptm.py \\
        ./v0113-2026/20261127-noffpe_FRA_Peptidoforms_counts_mapped.parquet \\
        -o ./N-runs-per-ptm.csv.gz
"""
import argparse
import gzip
import os
import sys
import time

import polars as pl

# Relative_counts.py lives in psm_counts/; make it importable from here.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "psm_counts"))
from Relative_counts import get_relative_ptms  # noqa: E402

COUNTS_SUFFIXES = ("_Peptidoforms_counts_mapped.parquet", "_Peptidoforms_counts_mapped.csv.gz")
RELATIVE_SUFFIX = "_PTMs_counts_relative.parquet"
EVENT_COLS = ["UniAcc", "ptm_loc", "ptm_res", "ptm_name", "classification"]


def existing_file(path: str) -> str:
    if not os.path.isfile(path):
        raise argparse.ArgumentTypeError(f"File not found! --> {path}")
    return path


def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__.split("Example")[0].strip(),
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("input_path", type=existing_file,
                   help=f"Path to <prefix>{RELATIVE_SUFFIX} or <prefix>{COUNTS_SUFFIXES[0]} "
                        "(legacy .csv.gz also accepted).")
    p.add_argument("-o", "--output", default=None,
                   help="Output path, .csv.gz, .csv or .parquet "
                        "(default: <prefix>_N-runs-per-ptm.csv.gz next to the input).")
    return p.parse_args()


def output_path(input_path: str, requested_path: str | None) -> str:
    if requested_path:
        return requested_path
    for suffix in (RELATIVE_SUFFIX, *COUNTS_SUFFIXES):
        if input_path.endswith(suffix):
            return input_path.removesuffix(suffix) + "_N-runs-per-ptm.csv.gz"
    raise ValueError(f"Input file must end with {RELATIVE_SUFFIX!r} or one of {COUNTS_SUFFIXES!r}, "
                     "or pass --output.")


def relative_counts_path(input_path: str) -> str:
    """Return the relative-counts file for input_path, running Relative_counts if needed."""
    if input_path.endswith(RELATIVE_SUFFIX):
        return input_path
    suffix = next((s for s in COUNTS_SUFFIXES if input_path.endswith(s)), None)
    if suffix is None:
        raise ValueError(f"Input file must end with {RELATIVE_SUFFIX!r} or one of {COUNTS_SUFFIXES!r}.")
    existing = input_path.removesuffix(suffix) + RELATIVE_SUFFIX
    if os.path.isfile(existing):
        print("Using existing relative counts:", existing)
        return existing
    print("Running Relative_counts on:", input_path)
    return get_relative_ptms(input_path)


def n_runs_per_ptm(input_path: str, destination: str | None = None) -> str:
    """Count the MS runs in which each PTM event is detected, write the table and return its path."""
    outpath = output_path(input_path, destination)
    relative = relative_counts_path(input_path)

    table = (
        pl.scan_parquet(relative)
        .filter(pl.col("ptm_name") != "[0]Unmod")
        .group_by(EVENT_COLS)
        .agg(
            pl.col("file_name").n_unique().alias("n_runs"),
            pl.col("ptm_psm_counts").mean().round(1).alias("mean_psm_counts"),
            pl.col("ptm_psm_counts").median().cast(pl.Float64).alias("median_psm_counts"),
        )
        .sort(["n_runs", "UniAcc", "ptm_loc", "ptm_name"])
        .collect(engine="streaming")
    )
    print(f"# PTM events = {table.height:,}, MS runs per event: median {table['n_runs'].median()}, "
          f"max {table['n_runs'].max()}")

    os.makedirs(os.path.dirname(os.path.abspath(outpath)), exist_ok=True)
    if outpath.endswith(".parquet"):
        table.write_parquet(outpath)
    elif outpath.endswith(".gz"):
        with gzip.open(outpath, "wb", compresslevel=6) as fh:
            table.write_csv(fh)
    else:
        table.write_csv(outpath)
    print("Saved runs per PTM event to:", outpath)
    return outpath


def main():
    start = time.perf_counter()
    args = parse_cli()
    n_runs_per_ptm(args.input_path, destination=args.output)
    print(f"Finished in {round(time.perf_counter() - start)} second(s)")


if __name__ == "__main__":
    main()
