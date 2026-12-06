#!/usr/bin/env python
# coding: utf-8
"""Calculate summed peptidoform PSM counts for each protein and file."""
import argparse
import gzip
import os
import re
import time
import polars as pl


def existing_file(path: str) -> str:
    if not os.path.isfile(path):
        raise argparse.ArgumentTypeError(f"File not found! --> {path}")
    return path


def parse_cli() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Sum peptidoform PSM counts by file and protein (UniAcc). "
            "Values are spectral counts, not calibrated protein concentrations."
        )
    )
    parser.add_argument(
        "psm_counts",
        type=existing_file,
        help="Path to <prefix>_Peptidoforms_counts_mapped.parquet (or legacy .csv.gz)",
    )
    parser.add_argument(
        "-o",
        "--output",
        help="Output Parquet, CSV or CSV.GZ path (default: Parquet, derived from the input filename).",
    )
    parser.add_argument(
        "--min-psm-counts",
        type=int,
        default=2,
        help="Minimum psm_counts required per peptidoform (default: 2).",
    )
    return parser.parse_args()


def output_path(input_path: str, requested_path: str | None) -> str:
    if requested_path:
        return requested_path

    # Keep the dataset prefix: <prefix>_Peptidoforms_counts_mapped... -> <prefix>_protein_abundance_counts.parquet
    suffix = "_protein_abundance_counts.parquet"
    match = re.fullmatch(r"(.*?)_?Peptidoforms_counts_mapped\.(parquet|csv\.gz|csv)",
                         os.path.basename(input_path))
    if match:
        prefix = match.group(1)
        output_name = f"{prefix}{suffix}" if prefix else suffix.lstrip("_")
        return os.path.join(os.path.dirname(input_path), output_name)
    stem = input_path[:-7] if input_path.endswith(".csv.gz") else os.path.splitext(input_path)[0]
    return f"{stem}{suffix}"


def quantify_proteins(
    input_path: str,
    destination: str | None = None,
    min_psm_counts: int = 2,
) -> str:
    if min_psm_counts < 1:
        raise ValueError("min_psm_counts must be at least 1")

    # Map_and_count_peptides.py now writes Parquet; keep CSV support for any
    # pre-existing/legacy input files.
    scan_table = pl.scan_parquet if input_path.endswith(".parquet") else pl.scan_csv
    data = scan_table(input_path)
    columns = data.collect_schema().names()
    # The protein column is 'LeadProt' in the Map_and_count_peptides output; name it 'UniAcc'
    # as in the Relative_counts output.
    if "UniAcc" not in columns and "LeadProt" in columns:
        data = data.rename({"LeadProt": "UniAcc"})
        columns = data.collect_schema().names()
    required_columns = {
        "file_name",
        "peptidoform_id",
        "sequence",
        "UniAcc",
        "psm_counts",
    }
    missing = required_columns.difference(columns)
    if missing:
        raise ValueError(
            f"Input is missing required columns: {', '.join(sorted(missing))}"
        )

    # The counts file is larger than the MS1 file (~10^8 rows); Categorical keys keep
    # the group_by within memory. Cast back to String before writing.
    evidence = data.select(
            pl.col("file_name").cast(pl.Categorical),
            pl.col("UniAcc").cast(pl.Categorical),
            pl.col("peptidoform_id").cast(pl.Int64, strict=False),
            pl.col("sequence").cast(pl.Categorical),
            pl.col("psm_counts").cast(pl.Int64, strict=False),
        ).filter(
            pl.col("file_name").is_not_null(),
            pl.col("UniAcc").is_not_null(),
            pl.col("peptidoform_id").is_not_null(),
            pl.col("sequence").is_not_null(),
            pl.col("psm_counts") >= min_psm_counts  # also drops null counts
        ).group_by(
            # Count each peptidoform once per protein/file, in case the input repeats it.
            # There should be NO duplicates
            ["file_name", "UniAcc", "peptidoform_id"]
        ).agg(
            pl.col("sequence").first(),
            pl.col("psm_counts").max(),
        ).group_by(
            ["file_name", "UniAcc"]
        ).agg(
            pl.col("psm_counts").sum().alias("protein_psm_counts"),
            pl.col("peptidoform_id").n_unique().alias("n_peptidoforms"),
            pl.col("sequence").n_unique().alias("n_peptides"),
        ).with_columns(
            pl.col("file_name", "UniAcc").cast(pl.String),
        ).sort(
            ["file_name", "UniAcc"]
        ).collect(engine="streaming")

    target = output_path(input_path, destination)
    os.makedirs(os.path.dirname(os.path.abspath(target)), exist_ok=True)
    if target.endswith(".parquet"):
        evidence.write_parquet(target)
    elif target.endswith(".gz"):
        with gzip.open(target, "wb", compresslevel=4) as output:
            evidence.write_csv(output)
    else:
        evidence.write_csv(target)
    print(f"Quantified {evidence.height:,} protein/file pairs.")
    print(f"Saved summed PSM-count protein abundances to: {target}")
    return target


def main() -> None:
    start = time.perf_counter()
    args = parse_cli()
    quantify_proteins(
        args.psm_counts,
        destination=args.output,
        min_psm_counts=args.min_psm_counts,
    )
    print(f"Finished in {round(time.perf_counter() - start)} second(s)")


if __name__ == "__main__":
    main()
