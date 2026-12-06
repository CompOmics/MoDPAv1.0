"""Follow-up tables for the literature search on the networks without FFPE projects (2026-11-27-noffpe2).

run_literature.py writes the standard outputs of uniprot_literature_search.run_network. This script
adds the breakdowns the second-round review asks about, reusing the same tier function, matched
null bins and Swiss-Prot cache:

* tiers among all, significant, non-significant and network pairs (Table 1 of the manuscript);
* same-protein and different-protein edges separately. Tier 3 can only be reached by a
  same-protein pair and tier 4 only by a different-protein pair, so each is compared with the
  background of its own kind of pair: every tested same-protein pair for tier 3, and a matched
  null restricted to different-protein pairs for tiers 2 and 4;
* support without tier 3 (tiers 1, 2 and 4) by positive-cosine stratum, against the matched null;
* every tier 1 and tier 2 network edge with gene names, positions and the co-peptide flag;
* cluster capture by tier, and the modification types of network nodes and supported edges.

Everything is written to extras/ (extras-<target>/ for the baseline and detection-only
networks) in this folder, and printed.

    python reference_extras.py                   # reference network, after run_literature.py
    python reference_extras.py baseline          # after run_literature.py baseline
    python reference_extras.py detection-only    # after run_literature.py detection-only
"""
import collections
import json
import pathlib
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import uniprot_literature_search as uls  # noqa: E402

TARGET = sys.argv[1] if len(sys.argv) > 1 else "reference"
from run_literature import TARGETS, run_dir  # noqa: E402
RUN = run_dir(TARGET)
OUT = HERE / ("extras" if TARGET == "reference" else f"extras-{TARGET}")
OUT.mkdir(exist_ok=True)
S = json.loads((RUN / "summary.json").read_text())
N_PERM, MAX_SAMPLE, SEED = S["n_perm"], S["max_sample"], S["seed"]
MODNAME = {1: "Acetyl", 7: "Citrullination", 21: "Phospho", 34: "Methyl", 36: "Dimethyl",
           37: "Trimethyl", 64: "Succinyl", 299: "Carboxy", 535: "GG (ubiquitin)", 23: "Dehydrated",
           53: "HNE"}

# ---- inputs, exactly as run_network built them
names, I, J, score, q = uls.load_pairs(S["associations"], S["score_col"], S["qvalue_col"], RUN)
N = len(names)
idx = {n: k for k, n in enumerate(names)}
parts = [n.split("|") for n in names]
ev = pd.DataFrame({"name": names, "acc": [p[0] for p in parts], "pos": [int(p[1]) for p in parts],
                   "res": [p[2] for p in parts],
                   "unimod": [int(uls.re.match(r"\[?(\d+)", p[3]).group(1)) for p in parts]})
det = uls.load_detection(S["detection"])
n_runs = np.nan_to_num(np.array([det.get(uls.norm_name(n), np.nan) for n in names], float), nan=0.0)
E = uls.Evidence(uls.parse_sprot(S["sprot"], HERE / "_shared"), set(ev.acc))
T = uls.Tiers(ev, E)
null = uls.MatchedNull(T, n_runs, n_perm=N_PERM, max_sample=MAX_SAMPLE, seed=SEED)

net = pd.read_csv(S["network"], usecols=["nodeA", "nodeB"])
S_NET = np.unique(T.pack(net.nodeA.map(idx).to_numpy(), net.nodeB.map(idx).to_numpy()))
cl = pd.read_csv(S["clusters"], usecols=["name", "LeidenCluster"])
lab = np.full(N, -1, np.int64)
k = cl.name.map(idx)
lab[k.dropna().astype(int).to_numpy()] = cl.LeidenCluster[k.notna()].to_numpy()

n = len(I)
tier = np.empty(n, np.int8); cop = np.empty(n, bool); innet = np.empty(n, bool)
for a in range(0, n, 5_000_000):
    b = min(n, a + 5_000_000)
    tier[a:b] = T.tier(I[a:b], J[a:b])
    cop[a:b] = T.copeptide(I[a:b], J[a:b])
    innet[a:b] = uls.isin_sorted(T.pack(I[a:b], J[a:b]), S_NET)
sig = q < S["alpha"]
same = T.prot[I] == T.prot[J]
print(f"{n:,} pairs, {int(sig.sum()):,} significant, {int(innet.sum()):,} network edges")


# ---- 1. tiers among all, significant, non-significant and network pairs
def tier_counts(mask):
    c = collections.Counter(tier[mask].tolist())
    return [c.get(t, 0) for t in (1, 2, 3, 4, 5, 9)]


t1 = pd.DataFrame({"tier": [uls.TIER_LABEL[t] for t in (1, 2, 3, 4, 5, 9)],
                   "all": tier_counts(np.ones(n, bool)), "significant": tier_counts(sig),
                   "not_significant": tier_counts(~sig), "network": tier_counts(innet),
                   "network_copeptide": tier_counts(innet & cop)})
t1["retained_per_significant"] = t1.network / t1.significant.replace(0, np.nan)
tot = t1[["all", "significant", "not_significant", "network"]].sum()
for c in ("all", "significant", "not_significant", "network"):
    t1[c + "_pct"] = 100 * t1[c] / tot[c]
t1.to_csv(OUT / "tiers-by-group.csv", index=False)
print("\n1. tiers by group\n", t1.to_string(index=False))
for lbl, m in (("all", np.ones(n, bool)), ("significant", sig), ("not significant", ~sig), ("network", innet)):
    print(f"  supported (T1-4) {lbl}: {100 * (tier[m] <= 4).mean():.3f}%;"
          f" T1,2,4 only: {100 * np.isin(tier[m], (1, 2, 4)).mean():.3f}%")


# ---- custom null: any tier set, optional restriction to different-protein null pairs
def null_rate(i, j, tiers_ok, diff_protein_only=False, rng=None):
    rng = rng or np.random.default_rng(SEED)
    i = np.asarray(i, np.int64); j = np.asarray(j, np.int64)
    if len(i) > MAX_SAMPLE:
        pick = np.sort(rng.choice(len(i), MAX_SAMPLE, replace=False))
        i, j = i[pick], j[pick]
    obs = float(np.isin(T.tier(i, j), tiers_ok).mean())
    nul = np.empty(N_PERM)
    s0, z0, s1, z1 = null.bstart[i], null.bsize[i], null.bstart[j], null.bsize[j]
    for p in range(N_PERM):
        si = null.bflat[s0 + (rng.random(len(i)) * z0).astype(np.int64)]
        sj = null.bflat[s1 + (rng.random(len(i)) * z1).astype(np.int64)]
        keep = si != sj
        if diff_protein_only:
            keep &= T.prot[si] != T.prot[sj]
        nul[p] = np.isin(T.tier(si[keep], sj[keep]), tiers_ok).mean()
    return dict(n=len(i), observed_pct=100 * obs, null_pct=100 * nul.mean(),
                ratio=obs / max(nul.mean(), 1e-12), p_up=(1 + np.sum(nul >= obs)) / (1 + N_PERM))


# ---- 2. same-protein and different-protein edges
rows = []
cells = np.flatnonzero(innet)
for kind, m in (("same protein", same), ("different proteins", ~same)):
    e = cells[m[cells]]
    bg = np.flatnonzero(m)
    for lbl, sub in (("all edges", e), ("same-peptide removed", e[~cop[e]])):
        r = dict(kind=kind, edges=lbl, n=len(sub))
        if kind == "same protein":
            # tier <= 3 on one protein means both sites are annotated modified residues
            bgm = bg if lbl == "all edges" else bg[~cop[bg]]
            r.update(observed_pct=100 * (tier[sub] <= 3).mean(),
                     background_pct=100 * (tier[bgm] <= 3).mean(), background_n=len(bgm),
                     T1_2=int((tier[sub] <= 2).sum()))
            r["ratio"] = r["observed_pct"] / r["background_pct"]
            # also against significant same-protein pairs that did not reach the network
            # (only meaningful if there are some)
        else:
            r.update(null_rate(I[sub], J[sub], (1, 2, 4), diff_protein_only=True))
            r.update(T4=int((tier[sub] == 4).sum()), T2=int((tier[sub] == 2).sum()),
                     background_pct=100 * np.isin(tier[bg], (1, 2, 4)).mean(), background_n=len(bg))
        rows.append(r)
t2 = pd.DataFrame(rows)
t2.to_csv(OUT / "same-vs-different-protein.csv", index=False)
print("\n2. same-protein and different-protein edges\n", t2.round(4).to_string(index=False))

# same-protein background matched on detection: is tier 3 explained by frequently detected sites?
e = cells[same[cells]]
d = pd.Series(np.minimum(n_runs[I], n_runs[J]))
dec = pd.qcut(d.rank(method="first"), 10, labels=False).to_numpy()
bgm = np.flatnonzero(same)
exp_rate = pd.Series(tier[bgm] <= 3).groupby(dec[bgm]).mean()
expected = exp_rate.reindex(dec[e]).to_numpy().mean()
print(f"  same-protein edges: observed T<=3 {100 * (tier[e] <= 3).mean():.2f}%, expected from all same-protein"
      f" pairs in the same min-detection decile {100 * expected:.2f}%"
      f" (ratio {(tier[e] <= 3).mean() / expected:.2f})")


# ---- 3. positive-cosine strata, support without tier 3, against the matched null
stratum = np.searchsorted(uls.STRATA_EDGES, np.abs(score), side="right").astype(np.int8)
rows = []
for kk, lbl in enumerate(uls.STRATA):
    c = np.flatnonzero((score >= 0) & (stratum == kk))
    r = dict(stratum=lbl, n=len(c), in_network=int(innet[c].sum()),
             exact_T1_4_pct=100 * (tier[c] <= 4).mean() if len(c) else np.nan,
             exact_T124_pct=100 * np.isin(tier[c], (1, 2, 4)).mean() if len(c) else np.nan)
    if len(c) >= 20:
        x = null_rate(I[c], J[c], (1, 2, 4))
        r.update(T124_null_pct=x["null_pct"], T124_ratio=x["ratio"], T124_p_up=x["p_up"])
    rows.append(r)
t3 = pd.DataFrame(rows)
t3.to_csv(OUT / "strata-without-tier3.csv", index=False)
print("\n3. positive strata, tiers 1, 2 and 4\n", t3.round(4).to_string(index=False))
rho, p = uls.spearman_perm(np.arange(len(t3.dropna(subset=["T124_ratio"]))),
                           t3.dropna(subset=["T124_ratio"]).exact_T124_pct.to_numpy())
print(f"  monotonicity of T1,2,4 rate: rho {rho:.3f}, p {p:.2g}")
x = null_rate(I[cells], J[cells], (1, 2, 4))
print(f"  network edges, T1,2,4: {x['observed_pct']:.3f}% vs null {x['null_pct']:.3f}%, ratio {x['ratio']:.2f}, p {x['p_up']:.3g}")
nc = cells[~cop[cells]]
x = null_rate(I[nc], J[nc], (1, 2, 3, 4))
print(f"  network edges, same-peptide removed, T1-4: {x['observed_pct']:.3f}% vs null {x['null_pct']:.3f}%, ratio {x['ratio']:.2f}, p {x['p_up']:.3g}")
x = null_rate(I[nc], J[nc], (1, 2, 4))
print(f"  network edges, same-peptide removed, T1,2,4: {x['observed_pct']:.3f}% vs null {x['null_pct']:.3f}%, ratio {x['ratio']:.2f}, p {x['p_up']:.3g}")


# ---- 4. tier 1 and tier 2 network edges
def gene(a):
    return E.gene.get(E.prim.get(a, a)) or a


e = cells[tier[cells] <= 2]
t4 = pd.DataFrame({"tier": tier[e], "geneA": [gene(ev.acc[x]) for x in I[e]],
                   "siteA": [f"{ev.res[x]}{ev.pos[x]} {MODNAME.get(ev.unimod[x], ev.unimod[x])}" for x in I[e]],
                   "geneB": [gene(ev.acc[x]) for x in J[e]],
                   "siteB": [f"{ev.res[x]}{ev.pos[x]} {MODNAME.get(ev.unimod[x], ev.unimod[x])}" for x in J[e]],
                   "cosine": score[e], "qvalue": q[e], "same_peptide": cop[e],
                   "same_cluster": (lab[I[e]] == lab[J[e]]) & (lab[I[e]] >= 0),
                   "nodeA": [names[x] for x in I[e]], "nodeB": [names[x] for x in J[e]]})
t4 = t4.sort_values(["tier", "cosine"], ascending=[True, False])
t4.to_csv(OUT / "tier1-2-edges.csv", index=False)
print("\n4. tier 1 and 2 network edges\n", t4.drop(columns=["nodeA", "nodeB"]).round(3).to_string(index=False))
sig1 = np.flatnonzero(sig & (tier == 1))
print(f"  significant tier 1 pairs: {len(sig1)}, of which same-peptide {int(cop[sig1].sum())}")
allt1 = np.flatnonzero(tier == 1)
print(f"  all tested tier 1 pairs: {len(allt1)}, same-peptide {int(cop[allt1].sum())}")


# ---- 5. cluster capture by tier, modification types
within = (lab[I[cells]] >= 0) & (lab[I[cells]] == lab[J[cells]])
t5 = pd.DataFrame({"tier": tier[cells], "within": within}).groupby("tier").within.agg(["size", "sum"])
t5.index = [uls.TIER_LABEL[t] for t in t5.index]
t5.columns = ["network_edges", "within_cluster"]
t5["within_pct"] = 100 * t5.within_cluster / t5.network_edges
t5.to_csv(OUT / "cluster-capture-by-tier.csv")
print("\n5. cluster capture by tier\n", t5.round(1).to_string())

nodes = np.unique(np.concatenate([I[cells], J[cells]]))
mods = pd.Series([MODNAME.get(m, str(m)) for m in ev.unimod.to_numpy()[nodes]]).value_counts()
print(f"\nnetwork: {len(nodes):,} nodes on {ev.acc.iloc[nodes].nunique():,} proteins, {len(cells):,} edges,"
      f" {int(same[cells].sum()):,} same-protein edges ({100 * same[cells].mean():.1f}%), "
      f"same-peptide {int(cop[cells].sum()):,}; clusters {cl.LeidenCluster.nunique()}")
print("node modification types:", (100 * mods / mods.sum()).round(1).to_dict())
sup = cells[tier[cells] <= 4]
pm = pd.Series([f"{MODNAME.get(a, a)}-{MODNAME.get(b, b)}" if MODNAME.get(a, str(a)) <= MODNAME.get(b, str(b))
                else f"{MODNAME.get(b, b)}-{MODNAME.get(a, a)}"
                for a, b in zip(ev.unimod.to_numpy()[I[sup]], ev.unimod.to_numpy()[J[sup]])]).value_counts()
print("supported edges by modification pair:", pm.head(8).to_dict())
allpm = pd.Series([f"{MODNAME.get(a, a)}-{MODNAME.get(b, b)}" if MODNAME.get(a, str(a)) <= MODNAME.get(b, str(b))
                   else f"{MODNAME.get(b, b)}-{MODNAME.get(a, a)}"
                   for a, b in zip(ev.unimod.to_numpy()[I[cells]], ev.unimod.to_numpy()[J[cells]])])
rate = (pd.Series(tier[cells] <= 4).groupby(allpm.to_numpy()).agg(["size", "mean"])
        .sort_values("size", ascending=False).head(8))
print("support rate by modification pair (network edges):\n", (rate.assign(mean=100 * rate["mean"])).round(2).to_string())
