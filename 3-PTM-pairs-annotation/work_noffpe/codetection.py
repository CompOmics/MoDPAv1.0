"""Literature support of the network edges by co-detection, for the three networks of this folder.

Co-detection of a pair of PTM events is the Jaccard index of the runs in which each of them is
measured (in the grid's original.pkl.gz). If the VAE network only rebuilt co-detection, its support
at a given level of co-detection would match that of the detection-only network.

    python codetection.py > codetection.log      # after run_literature.py for all three targets

Part 1 writes codetection.csv: support by tiers 1 to 4 per network and Jaccard bin, same-peptide
pairs removed, and prints it together with the co-detection of 200,000 random pairs.

Part 2 asks whether co-detection explains the tier 4 support (interaction or complex) of the
edges between different proteins. Every tested pair between two different proteins is assigned to
a co-detection cell: one of 12 Jaccard bins (JB) by one of 10 deciles of the detection of the
less-detected event. For each network, the observed number of tier 4 edges is compared with a
resampling null: each different-protein edge is replaced by a random tested different-protein pair
from its own cell (with replacement), N_PERM times. Column p is one-sided (null count at least as
large as observed, add-one correction); p_lo is the other tail and p_two_sided is twice the smaller
of the two, capped at 1 (smallest value 2/1001). Pairs are drawn independently, so the null does not
model events that take part in many edges; it controls co-detection, not the network's structure.
Writes codetection-tier4.csv (one row per network) and codetection-tier4-by-bin.csv (observed and
expected tier 4 rate per Jaccard bin of codetection.csv).

Part 2 then asks whether protein-level enrichment projects (AP-MS, immunoprecipitation and similar;
Enrichment_broad_category "Protein-level enrichment" in Supplementary Data 1) carry the tier 4
support, since interactors pulled down together are measured in the same runs:
- codetection-tier4-projects.csv: for tier 4 and other different-protein edges of each network,
  and for all tested different-protein pairs, the mean share of the shared runs that come from
  protein-level enrichment projects, the percentage of pairs whose shared runs come mostly
  (> MOSTLY) from them, the percentage whose shared runs come mostly from one single project, and
  the median share of the largest project. For tier 4 edges, the same two protein-level values
  are also given for the other edges of the same co-detection cells. Pairs without a shared run
  have share 0.
- codetection-tier4-top-projects.csv: for each network, the project that gives most shared runs
  to each edge, counted over tier 4 edges and over other edges.
- codetection-tier4-no-protein-level.csv: the tier 4 test repeated after removing, from both the
  edges and the background, every pair whose shared runs come mostly from protein-level
  enrichment projects.

Part 3 applies the same test to tier 3 (two annotated sites on the same protein): for each
network, the number of same-protein edges with both sites annotated (tier 1 to 3) is compared with
random tested same-protein pairs of the same co-detection cell (same Jaccard bins, detection
deciles of the same-protein pairs), N_PERM times, continuing the same random stream. Writes
codetection-tier3.csv. If tier 3 only reflected how often the sites are detected and co-detected
(for example because the protein is abundant), the ratio would be close to 1.

Part 4 applies the same test to tier 2 (both sites attributed to the same enzyme), which can join
sites on the same protein or on different proteins. The background is every tested pair, and the
cell is the co-detection cell (Jaccard bin by decile of detection over all tested pairs) split
into same-protein and different-protein pairs, so 240 cells. Edges count if their tier is 2.
Writes codetection-tier2.csv. Tier 2 is rare (316 of 27,361,503 tested pairs), so each network has
only a handful of tier 2 edges and the test has little power.
"""
import pathlib

import numpy as np
import pandas as pd

from run_literature import GRID, SPROT, TARGETS, run_dir, uls

HERE = pathlib.Path(__file__).resolve().parent
BINS = [0, .1, .25, .5, .75, 1.0]
JB = [-1e-9, 0, .05, .1, .15, .2, .25, .3, .4, .5, .6, .75, 1.0]   # fine Jaccard bins of part 2
N_DEC = 10
N_PERM = 1000
SEED = 42
SUPPDATA1 = HERE.parents[1] / "SuppData1-Reprocessed-projects-20261202.csv"
PROTEIN_LEVEL = "Protein-level enrichment"     # Enrichment_broad_category of AP-MS, IP and similar projects
MOSTLY = 0.5


def part1(O, n_obs, pos):
    def shared(a, b):
        out = np.empty(len(a), int)
        for s in range(0, len(a), 20000):
            out[s:s + 20000] = (O[a[s:s + 20000]] & O[b[s:s + 20000]]).sum(1)
        return out

    rows = []
    for target in TARGETS:
        e = pd.read_csv(run_dir(target) / "network_edges.csv", usecols=["nodeA", "nodeB", "tier", "copeptide"])
        a = e.nodeA.map(lambda n: pos[uls.norm_name(n)]).to_numpy()
        b = e.nodeB.map(lambda n: pos[uls.norm_name(n)]).to_numpy()
        sh = shared(a, b)
        e = e.assign(network=target, shared=sh, jaccard=sh / (n_obs[a] + n_obs[b] - sh))
        print(f"{target}: {len(e)} edges, median shared runs {np.median(sh):.0f}, "
              f"none shared {100 * (sh == 0).mean():.1f}%, median Jaccard {e.jaccard.median():.3f}")
        rows.append(e[~e.copeptide])
    E = pd.concat(rows)
    E["jaccard_bin"] = pd.cut(E.jaccard, BINS, include_lowest=True).astype(str)
    t = (E.groupby(["network", "jaccard_bin"], sort=False)
          .agg(edges=("tier", "size"), supported_pct=("tier", lambda x: 100 * (x <= 4).mean()))
          .reset_index())
    t.to_csv(HERE / "codetection.csv", index=False)
    print(t.pivot(index="jaccard_bin", columns="network", values=["edges", "supported_pct"]).round(2).to_string())

    rng = np.random.default_rng(0)
    i, j = rng.integers(0, len(O), 200_000), rng.integers(0, len(O), 200_000)
    k = i != j
    sh = shared(i[k], j[k])
    print(f"random pairs: median shared runs {np.median(sh):.0f}, none shared {100 * (sh == 0).mean():.1f}%, "
          f"median Jaccard {np.median(sh / (n_obs[i[k]] + n_obs[j[k]] - sh)):.3f}")


def tier4_test(bg_cell, bg_t4, edges, rng):
    """Observed tier 4 edges against N_PERM resamplings of background pairs of the same cells.

    bg_cell, bg_t4: cell and tier 4 flag of the background pairs; edges: dict network ->
    (cell, tier 4 flag) of its different-protein edges. Returns one summary row per network and
    the per-cell expected rate of every edge.
    """
    order = np.argsort(bg_cell, kind="stable")
    t4_sorted = bg_t4[order]
    cells, start, size = np.unique(bg_cell[order], return_index=True, return_counts=True)
    rate = pd.Series(bg_t4).groupby(bg_cell).mean()
    del order
    rows, expected = [], {}
    for target, (c, obs) in edges.items():
        ok = np.isin(c, cells)            # an edge whose cell holds no background pair is left out
        c, obs = c[ok], obs[ok]
        null = np.zeros(N_PERM, np.int64)
        for cc, k in pd.Series(c).value_counts().items():
            p = np.searchsorted(cells, cc)
            null += t4_sorted[start[p] + rng.integers(0, size[p], size=(N_PERM, k))].sum(1)
        n4 = int(obs.sum())
        rows.append(dict(network=target, diff_protein_edges=len(c), edges_without_background=int((~ok).sum()),
                         tier4_edges=n4, tier4_pct=100 * obs.mean(), null_pct=100 * null.mean() / len(c),
                         ratio=n4 / null.mean(), p=(1 + (null >= n4).sum()) / (N_PERM + 1),
                         p_lo=(1 + (null <= n4).sum()) / (N_PERM + 1)))
        rows[-1]["p_two_sided"] = min(1.0, 2 * min(rows[-1]["p"], rows[-1]["p_lo"]))
        expected[target] = (ok, rate.reindex(c).to_numpy())
    return pd.DataFrame(rows), expected, len(cells), size.min()


def part2(O, n_obs, names, runs):
    """Tier 4 against co-detection, then the same split by protein-level enrichment projects."""
    print("\nTier 4 of different-protein edges against random different-protein pairs of the same co-detection")
    parts = [n.split("|") for n in names]
    ev = pd.DataFrame({"name": names, "acc": [p[0] for p in parts], "pos": [int(p[1]) for p in parts],
                       "res": [p[2] for p in parts], "unimod": [int(p[3]) for p in parts]})
    T = uls.Tiers(ev, uls.Evidence(uls.parse_sprot(SPROT, HERE / "_shared"), set(ev.acc)))

    # projects and enrichment classes of the runs
    project = runs.str.split("_").str[0]
    klass = pd.read_csv(SUPPDATA1).set_index("PXD").Enrichment_broad_category.reindex(project)
    if klass.isna().any():
        raise SystemExit(f"projects without an enrichment class in SuppData1: {sorted(set(project[klass.isna().to_numpy()]))}")
    plev = (klass == PROTEIN_LEVEL).to_numpy()
    print(f"  {PROTEIN_LEVEL}: {len(set(project[plev]))} projects, {plev.sum()} of {len(plev)} runs")

    Of = O.astype(np.float32)
    SH = Of @ Of.T                                  # shared runs of every pair
    SHP = Of[:, plev] @ Of[:, plev].T               # shared runs from protein-level enrichment projects
    n_obs = n_obs.astype(np.float32)

    def describe(a, b):
        s = SH[a, b]
        jac = s / (n_obs[a] + n_obs[b] - s)
        jb = np.searchsorted(JB, jac, side="left") - 1
        db = np.searchsorted(dec_edges, np.minimum(n_obs[a], n_obs[b]), side="right")
        share = np.divide(SHP[a, b], s, out=np.zeros(len(a), np.float32), where=s > 0)
        return jb * N_DEC + db, jac, share

    # every tested pair (i < j) between different proteins, with its tier 4 flag
    I, J = np.triu_indices(len(names), 1)
    I, J = I.astype(np.int32), J.astype(np.int32)
    keep = T.prot[I] != T.prot[J]
    I, J = I[keep], J[keep]
    del keep
    t4 = np.empty(len(I), bool)
    for a in range(0, len(I), 5_000_000):
        b = min(len(I), a + 5_000_000)
        t4[a:b] = T.tier(I[a:b], J[a:b]) == 4
    dec_edges = np.quantile(np.minimum(n_obs[I], n_obs[J]), np.linspace(0, 1, N_DEC + 1)[1:-1])
    cell, jac, share = describe(I, J)
    del I, J
    coarse = pd.Series(t4).groupby(pd.cut(jac, BINS, include_lowest=True).astype(str)).mean()
    mostly = share > MOSTLY
    print(f"  tested different-protein pairs: {len(t4):,}, tier 4 {100 * t4.mean():.3f}%")
    del jac

    # the different-protein edges of the three networks
    idx = {n: k for k, n in enumerate(names)}
    E = {}
    for target in TARGETS:
        e = pd.read_csv(run_dir(target) / "network_edges.csv", usecols=["nodeA", "nodeB", "tier"])
        a = e.nodeA.map(lambda n: idx[uls.norm_name(n)]).to_numpy()
        b = e.nodeB.map(lambda n: idx[uls.norm_name(n)]).to_numpy()
        d = T.prot[a] != T.prot[b]
        a, b = a[d], b[d]
        c, j, sh = describe(a, b)
        E[target] = dict(a=a, b=b, t4=e.tier.to_numpy()[d] == 4, cell=c, jac=j, share=sh)

    # ---- 2a. tier 4 against all different-protein pairs of the same co-detection cell
    rng = np.random.default_rng(SEED)
    s, expected, n_cells, smallest = tier4_test(cell, t4, {k: (v["cell"], v["t4"]) for k, v in E.items()}, rng)
    print(f"  {n_cells} cells, smallest {smallest:,} pairs")
    by_bin = []
    for target, v in E.items():
        g = (pd.DataFrame({"jaccard_bin": pd.cut(v["jac"], BINS, include_lowest=True).astype(str),
                           "obs": v["t4"], "exp": expected[target][1]})
             .groupby("jaccard_bin").agg(edges=("obs", "size"), tier4_pct=("obs", lambda x: 100 * x.mean()),
                                         expected_pct=("exp", lambda x: 100 * x.mean())))
        g["ratio"] = g.tier4_pct / g.expected_pct
        g["all_pairs_pct"] = 100 * coarse.reindex(g.index).to_numpy()
        by_bin.append(g.reset_index().assign(network=target))
    s.to_csv(HERE / "codetection-tier4.csv", index=False)
    t = pd.concat(by_bin)[["network", "jaccard_bin", "edges", "tier4_pct", "expected_pct", "ratio", "all_pairs_pct"]]
    t.to_csv(HERE / "codetection-tier4-by-bin.csv", index=False)
    print(s.round(4).to_string(index=False))
    print(t.round(3).to_string(index=False))

    # ---- 2b. where the shared runs come from: protein-level enrichment projects and single projects
    print(f"\nShared runs from {PROTEIN_LEVEL} projects; 'mostly' = more than {MOSTLY:.0%} of the shared runs")
    onehot = pd.get_dummies(pd.Series(project)).astype(np.float32)
    proj_names, onehot = onehot.columns.to_numpy(), onehot.to_numpy()
    proj_class = pd.read_csv(SUPPDATA1).set_index("PXD").Enrichment_broad_category
    rows = [dict(network="all tested pairs", group=g, pairs=int(m.sum()), no_shared_run_pct=np.nan,
                 mean_protein_level_share=share[m].mean(), mostly_protein_level_pct=100 * mostly[m].mean())
            for g, m in (("tier 4", t4), ("not tier 4", ~t4))]
    tops = []
    for target, v in E.items():
        # per-project shared runs of every edge, in chunks
        top_share = np.zeros(len(v["a"]), np.float32)
        top_proj = np.zeros(len(v["a"]), np.int64)
        for s0 in range(0, len(v["a"]), 20000):
            sl = slice(s0, s0 + 20000)
            per = (O[v["a"][sl]] & O[v["b"][sl]]).astype(np.float32) @ onehot
            tot = per.sum(1)
            top_proj[sl] = per.argmax(1)
            top_share[sl] = np.divide(per.max(1), tot, out=np.zeros(len(tot), np.float32), where=tot > 0)
        none = SH[v["a"], v["b"]] == 0
        # other (non-tier 4) edges of the same cell, as the comparison for the tier 4 edges
        other_mean = pd.Series(v["share"][~v["t4"]]).groupby(v["cell"][~v["t4"]]).mean()
        other_mostly = pd.Series(v["share"][~v["t4"]] > MOSTLY).groupby(v["cell"][~v["t4"]]).mean()
        for g, m in (("tier 4", v["t4"]), ("not tier 4", ~v["t4"])):
            r = dict(network=target, group=g, pairs=int(m.sum()), no_shared_run_pct=100 * none[m].mean(),
                     mean_protein_level_share=v["share"][m].mean(),
                     mostly_protein_level_pct=100 * (v["share"][m] > MOSTLY).mean(),
                     single_project_majority_pct=100 * (top_share[m] > MOSTLY).mean(),
                     median_top_project_share=float(np.median(top_share[m & ~none])))
            if g == "tier 4":
                r["same_cell_other_edges_mean_share"] = other_mean.reindex(v["cell"][m]).mean()
                r["same_cell_other_edges_mostly_pct"] = 100 * other_mostly.reindex(v["cell"][m]).mean()
            rows.append(r)
        # the projects that give most shared runs to tier 4 edges
        tp = pd.DataFrame({"project": proj_names[top_proj], "t4": v["t4"], "has": ~none})
        tp = tp[tp.has]
        cnt = (tp.groupby("project").agg(tier4_edges=("t4", "sum"), other_edges=("t4", lambda x: int((~x).sum())))
                 .query("tier4_edges > 0"))
        cnt["tier4_pct"] = 100 * cnt.tier4_edges / tp.t4.sum()
        cnt["other_pct"] = 100 * cnt.other_edges / (~tp.t4).sum()
        cnt["enrichment_class"] = proj_class.reindex(cnt.index).to_numpy()
        tops.append(cnt.sort_values("tier4_edges", ascending=False).reset_index().assign(network=target))
    sp = pd.DataFrame(rows)
    sp.to_csv(HERE / "codetection-tier4-projects.csv", index=False)
    tp = pd.concat(tops)[["network", "project", "enrichment_class", "tier4_edges", "tier4_pct", "other_edges", "other_pct"]]
    tp.to_csv(HERE / "codetection-tier4-top-projects.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(sp.round(3).to_string(index=False))
        print("\nLargest project of each edge's shared runs (five most frequent for tier 4 edges):")
        print(tp.groupby("network", sort=False).head(5).round(2).to_string(index=False))

    # ---- 2c. tier 4 test without the pairs whose shared runs come mostly from protein-level projects
    print(f"\nTier 4 test without pairs (edges and background) whose shared runs are mostly {PROTEIN_LEVEL}")
    keep_bg = ~mostly
    s2, _, n_cells, smallest = tier4_test(
        cell[keep_bg], t4[keep_bg],
        {k: (v["cell"][v["share"] <= MOSTLY], v["t4"][v["share"] <= MOSTLY]) for k, v in E.items()}, rng)
    s2.insert(1, "removed_edges", [int((v["share"] > MOSTLY).sum()) for v in E.values()])
    s2.to_csv(HERE / "codetection-tier4-no-protein-level.csv", index=False)
    print(f"  background: {keep_bg.sum():,} pairs kept, {n_cells} cells, smallest {smallest:,} pairs")
    print(s2.round(4).to_string(index=False))
    del cell, t4, share, mostly, keep_bg
    part3(T, SH, n_obs, idx, rng)


def part3(T, SH, n_obs, idx, rng):
    """Tier 3: same-protein edges with both sites annotated, against same-protein pairs of the same co-detection."""
    print("\nBoth sites annotated (tiers 1 to 3) of same-protein edges against random same-protein pairs"
          " of the same co-detection")
    order = np.argsort(T.prot, kind="stable")
    groups = np.split(order, np.flatnonzero(np.diff(T.prot[order])) + 1)
    pairs = [(g[a], g[b]) for g in groups if len(g) > 1 for a, b in [np.triu_indices(len(g), 1)]]
    I = np.concatenate([p[0] for p in pairs]); J = np.concatenate([p[1] for p in pairs])
    ann = T.tier(I, J) <= 3
    dec = np.quantile(np.minimum(n_obs[I], n_obs[J]), np.linspace(0, 1, N_DEC + 1)[1:-1])

    def cell_of(a, b):
        s = SH[a, b]
        jb = np.searchsorted(JB, s / (n_obs[a] + n_obs[b] - s), side="left") - 1
        return jb * N_DEC + np.searchsorted(dec, np.minimum(n_obs[a], n_obs[b]), side="right")

    print(f"  tested same-protein pairs: {len(I):,}, both sites annotated {100 * ann.mean():.2f}%")
    E = {}
    for target in TARGETS:
        e = pd.read_csv(run_dir(target) / "network_edges.csv", usecols=["nodeA", "nodeB", "tier"])
        a = e.nodeA.map(lambda n: idx[uls.norm_name(n)]).to_numpy()
        b = e.nodeB.map(lambda n: idx[uls.norm_name(n)]).to_numpy()
        d = T.prot[a] == T.prot[b]
        E[target] = (cell_of(a[d], b[d]), e.tier.to_numpy()[d] <= 3)
    s, _, n_cells, smallest = tier4_test(cell_of(I, J), ann, E, rng)
    s = s.rename(columns={"diff_protein_edges": "same_protein_edges", "tier4_edges": "annotated_edges",
                          "tier4_pct": "annotated_pct"})
    s.to_csv(HERE / "codetection-tier3.csv", index=False)
    print(f"  {n_cells} cells, smallest {smallest:,} pairs")
    print(s.round(4).to_string(index=False))
    del I, J, ann
    part4(T, SH, n_obs, idx, rng)


def part4(T, SH, n_obs, idx, rng):
    """Tier 2: edges between sites with a shared enzyme, against all tested pairs of the same co-detection."""
    print("\nTier 2 edges against random tested pairs of the same co-detection and the same kind"
          " (same protein or different proteins)")
    I, J = np.triu_indices(T.N, 1)
    I, J = I.astype(np.int32), J.astype(np.int32)
    t2 = np.empty(len(I), bool)
    for a in range(0, len(I), 5_000_000):
        b = min(len(I), a + 5_000_000)
        t2[a:b] = T.tier(I[a:b], J[a:b]) == 2
    dec = np.quantile(np.minimum(n_obs[I], n_obs[J]), np.linspace(0, 1, N_DEC + 1)[1:-1])

    def cell_of(a, b):
        c = np.empty(len(a), np.int64)
        for s0 in range(0, len(a), 5_000_000):
            x, y = a[s0:s0 + 5_000_000], b[s0:s0 + 5_000_000]
            s = SH[x, y]
            jb = np.searchsorted(JB, s / (n_obs[x] + n_obs[y] - s), side="left") - 1
            db = np.searchsorted(dec, np.minimum(n_obs[x], n_obs[y]), side="right")
            c[s0:s0 + 5_000_000] = (jb * N_DEC + db) * 2 + (T.prot[x] == T.prot[y])
        return c

    bg = cell_of(I, J)
    print(f"  tested pairs: {len(I):,}, tier 2 {int(t2.sum()):,}")
    del I, J
    E = {}
    for target in TARGETS:
        e = pd.read_csv(run_dir(target) / "network_edges.csv", usecols=["nodeA", "nodeB", "tier"])
        a = e.nodeA.map(lambda n: idx[uls.norm_name(n)]).to_numpy()
        b = e.nodeB.map(lambda n: idx[uls.norm_name(n)]).to_numpy()
        E[target] = (cell_of(a, b), e.tier.to_numpy() == 2)
    s, _, n_cells, smallest = tier4_test(bg, t2, E, rng)
    s = s.rename(columns={"diff_protein_edges": "edges", "tier4_edges": "tier2_edges", "tier4_pct": "tier2_pct"})
    s.insert(4, "expected_tier2_edges", s.edges * s.null_pct / 100)
    s.to_csv(HERE / "codetection-tier2.csv", index=False)
    print(f"  {n_cells} cells, smallest {smallest:,} pairs")
    print(s.round(4).to_string(index=False))


def main():
    m = pd.read_pickle(GRID / "original.pkl.gz")
    names = [uls.norm_name(n) for n in m.index]
    runs = m.columns.to_series().reset_index(drop=True).astype(str)
    pos = {n: k for k, n in enumerate(names)}
    O = m.notna().to_numpy()
    del m
    n_obs = O.sum(1)
    part1(O, n_obs, pos)
    part2(O, n_obs, names, runs)


if __name__ == "__main__":
    main()
