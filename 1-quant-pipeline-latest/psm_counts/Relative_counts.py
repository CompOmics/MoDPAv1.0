#!/usr/bin/env python
# coding: utf-8
import polars as pl
import argparse, os
import time, gzip

def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Calculate normalized abundances of PTMs from PSM counts")
    p.add_argument("input_path", type=existing_file,
        help="Path to the input file (***_Peptidoforms_counts_mapped.parquet, or legacy .csv.gz).")
    return p.parse_args()

def existing_file(path: str) -> str:
    if not os.path.isfile(path):
        raise argparse.ArgumentTypeError(f"File not found! --> {path}")
    else:
        return path

def process_chunk(X: pl.DataFrame) -> pl.DataFrame | None:
    lf = X.lazy()
    lf = lf.with_columns(
        pl.col('ptm_name').str.split(';'),
        pl.col('ptm_res').str.split(';'),
        pl.col('classification').str.split(';'),
        pl.col('ptm_loc').str.split(';'),
        )

    # Key modification annotations by peptidoform and absolute position.
    mods = lf.filter(pl.col('is_modified').fill_null(False))
    mods = mods.select('peptidoform_id', 'ptm_loc', 'ptm_name', 'classification')
    mods = mods.explode('ptm_loc', 'ptm_name', 'classification')
    mods = mods.with_columns(pl.col('ptm_loc').cast(pl.Float64).cast(pl.Int64))
    mods = mods.drop_nulls('ptm_loc')
    mods = mods.unique(subset=['peptidoform_id', 'ptm_loc'], keep='last')

    # Expand sequences into residue rows and label positions without a match as unmodified.
    lf = lf.drop('ptm_name', 'ptm_res', 'classification', 'ptm_loc')
    ptm_positions = pl.int_ranges(
        pl.col('pep_start').cast(pl.Int64),
        pl.col('pep_start').cast(pl.Int64)
        + pl.col('sequence').str.len_chars().cast(pl.Int64),
    ).alias('ptm_loc')
    ptm_residues = pl.col('sequence').str.extract_all(r'.').alias('ptm_res')
    lf = lf.with_columns(
        ptm_positions,
        ptm_residues,
    )
    lf = lf.drop('pep_start')
    lf = lf.explode('ptm_loc', 'ptm_res')
    lf = lf.join(mods, on=['peptidoform_id', 'ptm_loc'], how='left')
    lf = lf.with_columns(
        pl.col('ptm_name').fill_null('[0]Unmod'),
        pl.col('classification').fill_null('[0]Unmod'),
    )

    # Sum PSM counts for each PTM event, keeping only well-supported events.
    totals_per_ptm = lf.group_by(
        ['file_name', 'LeadProt', 'ptm_loc', 'ptm_res', 'ptm_name', 'classification']
    ).agg(
        pl.col('psm_counts').sum().alias('ptm_psm_counts')
    ).filter(
        pl.col('ptm_psm_counts') >= 3
    )
    # Sum all PTM-event counts at each site for the denominator.
    totals_per_site = lf.group_by(
        ['file_name', 'LeadProt', 'ptm_loc', 'ptm_res']
    ).agg(
        pl.col('psm_counts').sum().alias('total_site_psm_counts')
    )
    # Normalize each PTM event by its site's total count.
    lf = totals_per_ptm.join(
        totals_per_site,
        on=['file_name', 'LeadProt', 'ptm_loc', 'ptm_res']
    ).with_columns([
        (pl.col('ptm_psm_counts') / pl.col('total_site_psm_counts')).alias('relative_psm_counts')
    ]).collect()

    return lf if len(lf) > 0 else None

# MAIN LOOP:
def get_relative_ptms(in_path):
    # Map_and_count_peptides now writes Parquet; keep CSV support for older files.
    expected_suffixes = ("_Peptidoforms_counts_mapped.parquet", "_Peptidoforms_counts_mapped.csv.gz")
    suffix = next((s for s in expected_suffixes if in_path.endswith(s)), None)
    if suffix is None:
        raise ValueError(f"Input file must end with one of {expected_suffixes!r}.")
    out_path = in_path.removesuffix(suffix) + "_PTMs_counts_relative.parquet"

    # Filter input rows before splitting the data by experiment.
    if suffix.endswith('.parquet'):
        data = pl.scan_parquet(in_path)
    else:
        data = pl.scan_csv(in_path, encoding='utf8')
    data = data.filter(
        ~pl.col('ptm_res').str.contains("N-TERM", literal=True),
        ~pl.col('ptm_res').str.contains("C-TERM", literal=True),
        ~pl.col('classification').str.contains("semi_tryptic", literal=True),
        ~pl.col('classification').str.contains("ragging", literal=True),
        pl.col('psm_counts') >= 2
    )
    data = data.collect(engine='streaming')

    # Process one experiment at a time, keeping only the (small) aggregated
    # result in memory rather than round-tripping it through disk.
    data_chunks = data.partition_by("file_name")
    del data
    n_chunks = len(data_chunks)
    chunk_results = []
    for i in range(n_chunks):
        chunk = data_chunks.pop()
        result = process_chunk(chunk)
        if result is not None:
            chunk_results.append(result)
    print('# files with usable data:', len(chunk_results))

    # Combine the experiment results and write the compressed output.
    final_data = pl.concat(chunk_results) if chunk_results else pl.DataFrame()
    if 'LeadProt' in final_data.columns:
        final_data = final_data.rename({'LeadProt': 'UniAcc'})
    final_data.write_parquet(out_path)
    print(f"Relative PTM counts saved to: {out_path}")
    return out_path

def main():
    start = time.perf_counter()
    args = parse_cli()
    get_relative_ptms(args.input_path)
    finish = time.perf_counter()
    print(f'Finished in {round(finish-start)} second(s)')

if __name__ == "__main__":
    main()
