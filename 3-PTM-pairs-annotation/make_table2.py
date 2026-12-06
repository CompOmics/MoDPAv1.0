"""Table 2 of the manuscript: evidence tiers by cosine stratum for the MoDPA network.

The strata of run_network (STRATA_EDGES in uniprot_literature_search.py) split the cosine range
below 0.6 into eight bands that hold no network edge, because no positive pair below a cosine of
about 0.67 reaches q < 0.05. This script uses coarser strata over the positive cosines:
0-0.6, 0.6-0.7, 0.7-0.8, 0.8-0.9 and 0.9-1.0 (a pair falls in the band whose lower edge it
reaches; negative pairs are left out).

The table covers only the significant positive pairs (cosine >= 0, q < 0.05), which are the
network edges; the script stops if the two sets differ. For every stratum it counts the edges in
tiers 1 to 4 and compares the support rate with the matched permutation null of run_network
(same tier function, same null bins, same number of permutations, at most 200,000 sampled pairs
per test, seed 42). Two support rates are tested: tiers 1 to 4, and tiers 1, 2 and 4 (without the
same-protein tier 3). The null is tested where a stratum holds at least 20 edges. p is two-sided,
as in run_network: twice the smaller of the two one-sided add-one p-values, capped at 1, so its
smallest value is 2/1001.

    python make_table2.py                  # MoDPA network (run_literature.py reference first)
    python make_table2.py baseline         # or detection-only

Writes work_noffpe/table2[-<network>].csv (the manuscript table, rounded; printed as CSV) and
table2[-<network>]-details.csv (unrounded, with the null rates and the number of pairs tested).
About 5 to 10 minutes.
"""
import pathlib
import sys

import numpy as np
import polars as pl

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE / "work_noffpe"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(WORK))
import uniprot_literature_search as uls  # noqa: E402
from run_literature import run_dir  # noqa: E402

EDGES = [0.6, 0.7, 0.8, 0.9]
LABELS = ["0–0.6", "0.6–0.7", "0.7–0.8", "0.8–0.9", "0.9–1.0"]
MIN_TEST = 20


def null_test(null, T, i, j, rng):
    """Observed and matched-null support rates (tiers 1-4 and tiers 1, 2, 4) for the pairs (i, j)."""
    i = np.asarray(i, np.int64); j = np.asarray(j, np.int64)
    if len(i) > null.max_sample:
        pick = np.sort(rng.choice(len(i), null.max_sample, replace=False))
        i, j = i[pick], j[pick]
    m = len(i)
    ot = T.tier(i, j)
    obs = {"T1_4": float((ot <= 4).mean()), "T124": float(np.isin(ot, (1, 2, 4)).mean())}
    nul = {k: np.empty(null.n_perm) for k in obs}
    s0, z0, s1, z1 = null.bstart[i], null.bsize[i], null.bstart[j], null.bsize[j]
    for p in range(null.n_perm):
        si = null.bflat[s0 + (rng.random(m) * z0).astype(np.int64)]
        sj = null.bflat[s1 + (rng.random(m) * z1).astype(np.int64)]
        keep = si != sj
        tt = T.tier(si[keep], sj[keep])
        nul["T1_4"][p] = (tt <= 4).mean()
        nul["T124"][p] = np.isin(tt, (1, 2, 4)).mean()
    r = {"m_tested": m}
    for k in obs:
        r[f"null_{k}_pct"] = 100 * nul[k].mean()
        r[f"ratio_{k}"] = obs[k] / max(nul[k].mean(), 1e-12)
        up = (1 + np.sum(nul[k] >= obs[k])) / (1 + null.n_perm)
        lo = (1 + np.sum(nul[k] <= obs[k])) / (1 + null.n_perm)
        r[f"p_{k}"] = min(1.0, 2 * min(up, lo))
    return r


def main():
    target = sys.argv[1] if len(sys.argv) > 1 else "reference"
    run = run_dir(target)
    S = __import__("json").loads((run / "summary.json").read_text())

    names, I, J, score, q = uls.load_pairs(S["associations"], S["score_col"], S["qvalue_col"], run)
    parts = [n.split("|") for n in names]
    # uniprot_literature_search works on pandas, so the node table is handed over as pandas
    ev = pl.DataFrame({"name": names, "acc": [p[0] for p in parts], "pos": [int(p[1]) for p in parts],
                       "res": [p[2] for p in parts],
                       "unimod": [int(uls.re.match(r"\[?(\d+)", p[3]).group(1)) for p in parts]}).to_pandas()
    det = uls.load_detection(S["detection"])
    n_runs = np.nan_to_num(np.array([det.get(uls.norm_name(n), np.nan) for n in names], float), nan=0.0)
    T = uls.Tiers(ev, uls.Evidence(uls.parse_sprot(S["sprot"], WORK / "_shared"), set(ev.acc)))
    null = uls.MatchedNull(T, n_runs, n_perm=S["n_perm"], max_sample=S["max_sample"], seed=S["seed"])
    rng = np.random.default_rng(S["seed"])

    idx = {n: k for k, n in enumerate(names)}
    net = pl.read_csv(S["network"], columns=["nodeA", "nodeB"])
    a = np.array([idx[x] for x in net["nodeA"]]); b = np.array([idx[x] for x in net["nodeB"]])
    s_net = np.unique(T.pack(a, b))

    pos = np.flatnonzero(score >= 0)
    I, J, score, q = I[pos], J[pos], score[pos], q[pos]
    n = len(I)
    tier = np.empty(n, np.int8); innet = np.empty(n, bool)
    for a in range(0, n, 5_000_000):
        b = min(n, a + 5_000_000)
        tier[a:b] = T.tier(I[a:b], J[a:b])
        innet[a:b] = uls.isin_sorted(T.pack(I[a:b], J[a:b]), s_net)
    stratum = np.searchsorted(EDGES, score, side="right")
    sig = q < S["alpha"]
    print(f"{n:,} positive pairs, {int(sig.sum()):,} with q < {S['alpha']}, {int(innet.sum()):,} network edges")
    if not np.array_equal(sig, innet):
        raise SystemExit("the significant positive pairs and the network edges differ")

    rows = []
    for k, lbl in enumerate(LABELS):
        c = np.flatnonzero(sig & (stratum == k))
        t = tier[c]
        r = {"cosine": lbl, "n": len(c)}
        for x in (1, 2, 3, 4):
            r[f"tier{x}"] = int((t == x).sum())
        r["T1_4"] = int((t <= 4).sum())
        r["T1_4_pct"] = 100 * (t <= 4).mean() if len(c) else None
        r["T124_pct"] = 100 * np.isin(t, (1, 2, 4)).mean() if len(c) else None
        if len(c) >= MIN_TEST:
            r.update(null_test(null, T, I[c], J[c], rng))
        rows.append(r)
        print(r)
    tab = pl.DataFrame(rows)
    suffix = "" if target == "reference" else f"-{target}"
    tab.write_csv(WORK / f"table2{suffix}-details.csv")
    write_table(tab, suffix)


def write_table(tab, suffix=""):
    """Write the manuscript table as CSV (rounded) and print it with the monotonicity tests."""
    cols = {
        "cosine": "Cosine", "n": "Edges", 
        "tier1": "Tier 1", "tier2": "Tier 2", "tier3": "Tier 3", "tier4": "Tier 4", 
        # "T1_4_pct": "Tiers 1–4 (%)", "ratio_T1_4": "Tiers 1–4 ratio", "p_T1_4": "Tiers 1–4 p", 
        "T124_pct": "Tiers 1,2,4 (%)", "ratio_T124": "Tiers 1,2,4 ratio vs Null", "p_T124": "Tiers 1,2,4 p"
        }
    out = tab.select(list(cols)).rename(cols)
    out = out.with_columns(
        [pl.col(c).round(2) for c in out.columns if c.endswith("(%)") or c.endswith("ratio")]
        + [pl.col(c).round(3) for c in out.columns if c.endswith(" p")])
    out.write_csv(WORK / f"table2{suffix}.csv", include_bom=True)
    print(out)

    e = tab.filter(pl.col("n") > 0)
    for k, lbl in (("T1_4_pct", "tiers 1–4"), ("T124_pct", "tiers 1, 2 and 4")):
        rho, p = uls.spearman_perm(np.arange(e.height), e[k].to_numpy())
        print(f"monotonicity of the {lbl} rate over the strata that hold edges: Spearman rho {rho:.3f}, p {p:.3g}")


if __name__ == "__main__":
    main()
