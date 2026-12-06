"""Table 1 of the manuscript: network edges per evidence tier for MoDPA and the two reference networks.

Reads the tier counts written by work_noffpe/reference_extras.py (tiers-by-group.csv in
work_noffpe/extras/, extras-baseline/ and extras-detection-only/) and writes one table:

- MoDPA, Baseline, Detection-only: number of network edges (positive associations, q < 0.05) in
  each tier. For MoDPA this equals the significant count, because none of the 107 significant
  negative pairs falls in tiers 1 to 4.
- All annotated pairs: number of tested PTM pairs in each tier, regardless of significance (the
  same for the three networks, which score the same pairs).
- Two enrichment columns: the proportion of MoDPA edges in a tier divided by the proportion of
  the reference network's edges in that tier.
- A row for tiers 1 to 4 together and a row with the total number of edges (all tested pairs in
  the last count column).

    python make_table1.py                 # writes work_noffpe/table1.csv and prints it

Run it again after reference_extras.py if the networks change.
"""
import pathlib

import polars as pl

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE / "work_noffpe"
SOURCES = {"MoDPA": WORK / "extras", "Baseline": WORK / "extras-baseline",
           "Detection-only": WORK / "extras-detection-only"}
TIER_LABELS = {1: "1 – Explicit crosstalk", 2: "2 – Shared regulator", 3: "3 – Same protein",
               4: "4 – Complex or interaction"}


def load(folder: pathlib.Path) -> pl.DataFrame:
    return (pl.read_csv(folder / "tiers-by-group.csv")
            .with_columns(key=pl.col("tier").str.split(" ").list.first()))


def total(t: pl.DataFrame, col: str, sel) -> int:
    return int((t if sel is None else t.filter(pl.col("key").is_in(sel)))[col].sum())


def main():
    tabs = {name: load(folder) for name, folder in SOURCES.items()}
    ref = tabs["MoDPA"]
    for name, t in tabs.items():
        if not t["all"].equals(ref["all"]):
            raise SystemExit(f"{name}: the tested pairs differ from MoDPA's; the networks do not share an input")

    tiers = [str(k) for k in TIER_LABELS]
    rows = []
    for k in tiers + ["1-2-4", "total"]:
        if k == "1-2-4":
            label, sel = "Tiers 1-2-4", ['1','2','4']
        elif k == "total":
            label, sel = "Total edges", None
        else:
            label, sel = TIER_LABELS[int(k)], [k]
        row = {"Tier": label}
        for name, t in tabs.items():
            row[name] = total(t, "network", sel)
        row["All annotated pairs"] = total(ref, "all", sel)
        rows.append(row)
    table = pl.DataFrame(rows)

    totals = table.filter(pl.col("Tier") == "Total edges").row(0, named=True)
    is_total = pl.col("Tier") == "Total edges"
    table = table.with_columns(
        pl.when(is_total).then(None)
        .otherwise(((pl.col("MoDPA") / totals["MoDPA"]) / (pl.col(other) / totals[other])).round(1))
        .alias(f"MoDPA enrichment relative to {other.lower()}")
        for other in ("Baseline", "Detection-only"))

    table.write_csv(WORK / "table1.csv", include_bom=True)
    print(table)

if __name__ == "__main__":
    main()
