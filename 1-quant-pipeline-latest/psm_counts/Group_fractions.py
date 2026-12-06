#!/usr/bin/env python
# coding: utf-8
"""Replace MS-run file names with their fraction-group IDs in a peptidoform counts table."""
import argparse
import os
import time

import polars as pl

INPUT_SUFFIXES = ("_Peptidoforms_counts_mapped.parquet", "_Peptidoforms_counts_mapped.csv.gz")
DEFAULT_GROUPS_PATH = "./fraction_groups_per_file_confident.csv"


def existing_file(path: str) -> str:
    if not os.path.isfile(path):
        raise argparse.ArgumentTypeError(f"File not found! --> {path}")
    return path


def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Replace the file_name of each peptidoform count with the group_id of its fraction "
            "group, so that fractions of one sample are counted as one MS run downstream."
        )
    )
    p.add_argument("input_path", type=existing_file,
                   help="Path to <prefix>_Peptidoforms_counts_mapped.parquet (Map_and_count_peptides.py output; "
                        "legacy .csv.gz also accepted).")
    p.add_argument("-g", "--groups", dest="groups_path", type=existing_file,
                   default=DEFAULT_GROUPS_PATH,
                   help=f"CSV with columns PXD, file_name and group_id (default: {DEFAULT_GROUPS_PATH}).")
    p.add_argument("-o", "--output", default=None,
                   help="Output Parquet path (default: <prefix>_FRA_Peptidoforms_counts_mapped.parquet "
                        "next to the input).")
    return p.parse_args()


def output_path(input_path: str, requested_path: str | None) -> str:
    if requested_path:
        return requested_path
    suffix = next((s for s in INPUT_SUFFIXES if input_path.endswith(s)), None)
    if suffix is None:
        raise ValueError(f"Input file must end with one of {INPUT_SUFFIXES!r}, or pass --output.")
    # Keep the standard suffix so the output can be passed straight to Relative_counts.py.
    return input_path.removesuffix(suffix) + "_FRA_Peptidoforms_counts_mapped.parquet"


def load_file_groups(groups_path: str) -> pl.DataFrame:
    """Return one row per '<PXD>//<file_name>' key with its group_id as a string."""
    groups = pl.read_csv(groups_path).select(
        pl.concat_str(pl.col("PXD"), pl.lit("//"), pl.col("file_name")).alias("file_name"),
        pl.col("group_id").cast(pl.Utf8),
    ).unique()

    conflicts = groups.filter(pl.col("file_name").is_duplicated())
    if not conflicts.is_empty():
        raise ValueError(
            f"{conflicts['file_name'].n_unique()} file(s) are assigned to more than one group, e.g.:\n"
            f"{conflicts.sort('file_name').head(10)}"
        )
    print("# Files in group table =", groups.height)
    print("# Fraction groups =", groups["group_id"].n_unique())
    return groups


def add_file_groups(input_path: str, groups: pl.DataFrame) -> pl.DataFrame:
    scan_table = pl.scan_parquet if input_path.endswith(".parquet") else pl.scan_csv
    data = scan_table(input_path)

    # Report how many MS runs in the counts table have a group assignment.
    run_names = data.select(pl.col("file_name").unique()).collect(engine="streaming")["file_name"]
    n_matched = run_names.is_in(groups["file_name"].implode()).sum()
    print(f"# MS runs in input = {len(run_names)}, with a group = {n_matched}, "
          f"kept as-is = {len(run_names) - n_matched}")

    # Files without a group keep their original name.
    return data.with_columns(
        pl.col("file_name").replace(groups["file_name"], groups["group_id"])
    ).collect(engine="streaming")


def group_fractions(
    input_path: str,
    groups_path: str = DEFAULT_GROUPS_PATH,
    destination: str | None = None,
) -> str:
    """Replace file_name with its fraction group_id, write the result and return its path."""
    outpath = output_path(input_path, destination)
    groups = load_file_groups(groups_path)
    peptidoforms = add_file_groups(input_path, groups)
    print("# MS runs after grouping =", peptidoforms["file_name"].n_unique())

    os.makedirs(os.path.dirname(os.path.abspath(outpath)), exist_ok=True)
    peptidoforms.write_parquet(outpath)
    print("Saved grouped peptidoform counts to:", outpath)
    return outpath


def main():
    start = time.perf_counter()
    args = parse_cli()
    group_fractions(args.input_path, groups_path=args.groups_path, destination=args.output)
    print(f"Finished in {round(time.perf_counter() - start)} second(s)")


if __name__ == "__main__":
    main()
