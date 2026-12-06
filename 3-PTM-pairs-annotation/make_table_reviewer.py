"""Table for reviewer 2, first major comment: is the tier support explained by detection and co-detection?

One column per network (MoDPA, baseline, detection-only), one row per check:

- Tier 1 edges on the same tryptic peptide (column network_copeptide of
  work_noffpe/extras*/tiers-by-group.csv, written by reference_extras.py).
- Tier 2: edges between two sites attributed to the same enzyme, against random tested pairs of
  the same co-detection and the same kind (same protein or different proteins)
  (work_noffpe/codetection-tier2.csv, part 4 of codetection.py). Tier 2 edges are few, so the
  number of tier 2 edges and the number expected under the null are given with the ratio.
- Tier 3: same-protein edges with both sites annotated, against random tested same-protein pairs
  of the same co-detection (work_noffpe/codetection-tier3.csv, part 3 of codetection.py).
- Tier 4: different-protein edges in tier 4, against random tested different-protein pairs of the
  same co-detection (work_noffpe/codetection-tier4.csv, part 2 of codetection.py).
- Tier 4 again, after removing from edges and background the pairs whose shared runs come mostly
  from protein-level enrichment projects (work_noffpe/codetection-tier4-no-protein-level.csv).

The co-detection cell of a pair is one of 12 bins of the Jaccard index of the runs in which the two
PTM events are measured, by one of 10 deciles of the number of runs in which the less-detected
event is measured. Ratio = observed number of edges with the annotation / mean number over 1,000
resamplings in which every edge is replaced by a random tested pair of the same kind and cell.
p is two-sided (twice the smaller tail, add-one correction; smallest value 0.002).

    python make_table_reviewer.py          # after codetection.py; writes work_noffpe/table-reviewer.csv
"""
import pathlib

import polars as pl

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE / "work_noffpe"
NETWORKS = {"reference": "MoDPA", "baseline": "Baseline", "detection-only": "Detection-only"}
EXTRAS = {"reference": "extras", "baseline": "extras-baseline", "detection-only": "extras-detection-only"}


def ratio_p(path: pathlib.Path, counts: bool = False) -> dict:
    t = pl.read_csv(path)
    out = {}
    for r in t.iter_rows(named=True):
        out[r["network"]] = f"{r['ratio']:.2f} ({r['p_two_sided']:.3f})"
        if counts:
            out[r["network"]] += f"; {r['tier2_edges']} edges, {r['expected_tier2_edges']:.2f} expected"
    return out


def main():
    tier1 = {}
    for net, folder in EXTRAS.items():
        t = pl.read_csv(WORK / folder / "tiers-by-group.csv").filter(pl.col("tier").str.starts_with("1 "))
        tier1[net] = f"{t['network_copeptide'][0]} of {t['network'][0]}"
    rows = [
        ("Tier 1 edges on the same tryptic peptide", tier1),
        ("Tier 2: edges between sites with a shared enzyme, ratio to co-detection-matched pairs (p)",
         ratio_p(WORK / "codetection-tier2.csv", counts=True)),
        ("Tier 3: same-protein edges with both sites annotated, ratio to co-detection-matched pairs (p)",
         ratio_p(WORK / "codetection-tier3.csv")),
        ("Tier 4: different-protein edges in tier 4, ratio to co-detection-matched pairs (p)",
         ratio_p(WORK / "codetection-tier4.csv")),
        ("Tier 4 without pairs mostly from protein-level enrichment projects, ratio (p)",
         ratio_p(WORK / "codetection-tier4-no-protein-level.csv")),
    ]
    table = pl.DataFrame([{"Check": lbl, **{NETWORKS[n]: v[n] for n in NETWORKS}} for lbl, v in rows])
    table.write_csv(WORK / "table-reviewer.csv", include_bom=True)
    with pl.Config(fmt_str_lengths=120, tbl_width_chars=250):
        print(table)


if __name__ == "__main__":
    main()
