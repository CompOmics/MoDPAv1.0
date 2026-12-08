"""Shared-kinase pairs from PhosphoSitePlus, a validation separate from the UniProt tiers.

Tier 2 of the UniProt literature search (both sites "; by <same enzyme>" in Swiss-Prot MOD_RES) has
316 of 27,361,503 tested pairs, too few for a test. The PhosphoSitePlus Kinase_Substrate_Dataset
(release 051724) lists kinase-substrate relationships for many more sites. Two phosphosites are a
shared-kinase pair when PhosphoSitePlus gives at least one kinase for both.

Mapping:
- human kinases and human substrates only (KIN_ORGANISM and SUB_ORGANISM == human), canonical
  substrate accessions only (isoform accessions with '-' are left out); kinases are grouped by
  gene symbol (GENE, upper case);
- a site maps to a network event when the accession (after the Swiss-Prot secondary-to-primary
  mapping of uniprot_literature_search), the position and the residue match a phosphorylation
  event (Unimod 21) of the input matrix; sites whose residue disagrees with the Swiss-Prot
  sequence are counted and left out.

Test: as part 4 of codetection.py. The background is every tested pair; the cell is the
co-detection cell (12 Jaccard bins by 10 deciles of the detection of the less-detected event, over
all tested pairs) split into same-protein and different-protein pairs. For each network the
observed number of shared-kinase edges is compared with N_PERM resamplings of tested pairs from the
edges' own cells (seed 42). Three sets of pairs are tested: all shared-kinase pairs (total);
without SRC; and without SRC and the TOP_KINASES other kinases with the most mapped substrates.
When kinases are removed, a pair counts only if it shares another kinase. SRC is removed because
its substrates form one dense module of tyrosine sites in the MoDPA network (38 of the 124
shared-kinase edges), which the independent-pair null does not model. A per-kinase table gives,
for each kinase, the mapped substrates, the tested pairs and, for the MoDPA network, the observed and expected
(sum of the per-cell rates of that kinase's pairs) edges.

    python psp_shared_kinase.py > psp-shared-kinase.log

Writes psp-shared-kinase-pairs.csv (every shared-kinase pair among the tested events, with its
kinases and whether it is an edge of each network), psp-shared-kinase-test.csv,
psp-shared-kinase-per-kinase.csv and three tables laid out as Tables 1 to 3 of the manuscript:
- psp-shared-kinase-table-networks.csv (as Table 1): shared-kinase edges per network for each set
  of pairs, and the enrichment of MoDPA relative to each reference network (share of MoDPA edges
  that are shared-kinase pairs divided by the same share among the reference network's edges);
- psp-shared-kinase-table-codetection.csv (as Table 2): ratio of observed to expected
  shared-kinase edges against pairs of the same co-detection, with the two-sided p-value;
- psp-shared-kinase-table-cosine.csv (as Table 3), with psp-shared-kinase-cosine-details.csv: the
  MoDPA edges by cosine bin (0.6-0.7, 0.7-0.8, 0.8-0.9, 0.9-1.0, lower bound included), the
  shared-kinase edges of each set, and the ratio to tested pairs of the same co-detection (the test
  above, run on the edges of each bin; two-sided p), for all shared-kinase pairs and without SRC.
  The matched permutation null of the literature search (MatchedNull: modification, detection
  frequency, Swiss-Prot annotation density) is not used here: it does not match on whether a site
  is a PhosphoSitePlus substrate at all, so random replacement events rarely are, and it gave ratios
  of 6 to 32 that measure substrate coverage rather than association.
The first two are built from the test table only, so
`python -c "import psp_shared_kinase as p; p.write_tables()"` rebuilds them without rerunning the
test. PhosphoSitePlus data are CC BY-NC-SA 3.0: cite Hornbeck et al. (2015) and do not
redistribute the pair list without checking the licence.
"""
import collections
import itertools
import pathlib

import numpy as np
import pandas as pd
from scipy import stats

from codetection import JB, N_DEC, N_PERM, SEED, tier4_test
from run_literature import GRID, SPROT, TARGETS, uls

HERE = pathlib.Path(__file__).resolve().parent
PSP = pathlib.Path("C:/Users/Enrico/OneDrive - UGent/PSP++/Kinase_Substrate_Dataset")
TOP_KINASES = 10        # removed in the third test, together with DROP_KINASE
DROP_KINASE = "SRC"     # see the docstring
NETWORK_FILES = {t: TARGETS[t]["network"] for t in TARGETS}


COSINE_EDGES = [0.6, 0.7, 0.8, 0.9]
COSINE_LABELS = ["0.6–0.7", "0.7–0.8", "0.8–0.9", "0.9–1.0"]
NETS = {"reference": "MoDPA", "baseline": "Baseline", "detection-only": "Detection"}


def write_tables(test=None, n_pairs=None):
    """Tables 1 and 2 layout: shared-kinase edges per network with MoDPA enrichment relative to each
    reference, and the ratio to pairs of the same co-detection."""
    if test is None:
        test = pd.read_csv(HERE / "psp-shared-kinase-test.csv")
    obs = test.pivot(index="pairs", columns="network", values="shared_kinase_edges")
    size = test.groupby("network").edges.first()
    flagged = test.groupby("pairs").tested_pairs_flagged.first()
    order = list(dict.fromkeys(test.pairs))
    share = obs / size
    t = pd.DataFrame({"Pairs": order, "All pairs (unfiltered)": flagged[order].to_numpy(),
                      "MoDPA": obs.loc[order, "reference"].to_numpy(),
                      "Baseline": obs.loc[order, "baseline"].to_numpy(),
                      "Detection": obs.loc[order, "detection-only"].to_numpy(),
                      "MoDPA enrichment relative to baseline":
                          (share.reference / share.baseline)[order].round(1).to_numpy(),
                      "MoDPA enrichment relative to detection":
                          (share.reference / share["detection-only"])[order].round(1).to_numpy()})
    if n_pairs is None:                     # every pair of PTM events of the input matrix is tested
        n = len(pd.read_pickle(GRID / "original.pkl.gz"))
        n_pairs = n * (n - 1) // 2
    t.loc[len(t)] = ["Total edges", n_pairs, size["reference"], size["baseline"], size["detection-only"], None, None]
    t.to_csv(HERE / "psp-shared-kinase-table-networks.csv", index=False)

    c = test.assign(cell=[f"{r:.2f} ({p:.3f})" for r, p in zip(test.ratio, test.p_two_sided)])
    c = c.pivot(index="pairs", columns="network", values="cell").loc[order, list(NETS)].rename(columns=NETS)
    c = c.reset_index().rename(columns={"pairs": "Pairs"})
    c.to_csv(HERE / "psp-shared-kinase-table-codetection.csv", index=False)
    return t, c


def cosine_table(bg, all_codes, ref_cells, ref_codes, score, flags, seed=SEED):
    """Table 3 layout: MoDPA edges by cosine bin, shared-kinase edges per set, and the ratio to tested
    pairs of the same co-detection (the test of the main table, run on the edges of each bin)."""
    stratum = np.searchsorted(COSINE_EDGES, score, side="right") - 1
    bins = {lbl: np.flatnonzero(stratum == k) for k, lbl in enumerate(COSINE_LABELS)}
    bins["All edges"] = np.arange(len(score))
    tested = list(flags)[:2]                # all shared-kinase pairs, and without DROP_KINASE
    rng = np.random.default_rng(seed)
    d = pd.DataFrame({"cosine": list(bins), "edges": [len(v) for v in bins.values()]})
    for f, fc in flags.items():
        d[f] = [int(uls.isin_sorted(ref_codes[v], fc).sum()) for v in bins.values()]
    for n_, f in zip(("total", "without"), tested):
        bg_flag = uls.isin_sorted(all_codes, flags[f])
        res, _, _, _ = tier4_test(bg, bg_flag, {lbl: (ref_cells[v], uls.isin_sorted(ref_codes[v], flags[f]))
                                                for lbl, v in bins.items()}, rng)
        res = res.set_index("network").loc[list(bins)]
        d[f"expected_{n_}"] = (res.diff_protein_edges * res.null_pct / 100).to_numpy()
        d[f"ratio_{n_}"] = res.ratio.to_numpy()
        d[f"p_{n_}"] = res.p_two_sided.to_numpy()
    d.to_csv(HERE / "psp-shared-kinase-cosine-details.csv", index=False)
    f0, f1, f2 = list(flags)
    t = pd.DataFrame({"Cosine": d.cosine, "Edges": d.edges, "Shared kinase": d[f0], f"Without {DROP_KINASE}": d[f1],
                      f"Without {DROP_KINASE} and top {TOP_KINASES}": d[f2],
                      "Shared kinase (%)": (100 * d[f0] / d.edges).round(2),
                      "Ratio to co-detection": d.ratio_total.round(2), "p-value": d.p_total.round(3),
                      f"Ratio to co-detection without {DROP_KINASE}": d.ratio_without.round(2),
                      f"p-value without {DROP_KINASE}": d.p_without.round(3)})
    t.to_csv(HERE / "psp-shared-kinase-table-cosine.csv", index=False)
    return t


def main():
    m = pd.read_pickle(GRID / "original.pkl.gz")
    names = [uls.norm_name(n) for n in m.index]
    O = m.notna().to_numpy()
    del m
    n_obs = O.sum(1).astype(np.float32)
    idx = {n: k for k, n in enumerate(names)}
    parts = [n.split("|") for n in names]
    ev = pd.DataFrame({"name": names, "acc": [p[0] for p in parts], "pos": [int(p[1]) for p in parts],
                       "res": [p[2] for p in parts], "unimod": [int(p[3]) for p in parts]})
    E = uls.Evidence(uls.parse_sprot(SPROT, HERE / "_shared"), set(ev.acc))
    T = uls.Tiers(ev, E)

    # ---- PhosphoSitePlus sites -> network events
    k = pd.read_csv(PSP, sep="\t", skiprows=3, encoding="latin-1", dtype=str)
    print(f"PhosphoSitePlus rows: {len(k):,}")
    k = k[(k.SUB_ORGANISM == "human") & (k.KIN_ORGANISM == "human")]
    iso = k.SUB_ACC_ID.str.contains("-")
    print(f"human kinase, human substrate rows: {len(k):,}; isoform accessions left out: {int(iso.sum()):,}")
    k = k[~iso].copy()
    k["kinase"] = k.GENE.fillna(k.KINASE).str.upper()
    k["res"] = k.SUB_MOD_RSD.str[0]
    k["pos"] = pd.to_numeric(k.SUB_MOD_RSD.str[1:], errors="coerce")
    k = k.dropna(subset=["pos"])
    k["pos"] = k.pos.astype(int)
    k["acc"] = k.SUB_ACC_ID.map(lambda a: E.prim.get(a, a))
    phospho = {(E.prim.get(a, a), p, r): i for i, (a, p, r, u) in
               enumerate(zip(ev.acc, ev.pos, ev.res, ev.unimod)) if u == 21}
    k["event"] = [phospho.get(t) for t in zip(k.acc, k.pos, k.res)]
    seq_ok = [(E.seq.get(a) or "")[p - 1:p] == r for a, p, r in zip(k.acc, k.pos, k.res)]
    k["seq_ok"] = seq_ok
    sites = k[["acc", "pos", "res"]].drop_duplicates()
    mapped = k[k.event.notna() & k.seq_ok]
    print(f"human sites: {len(sites):,}; kinases: {k.kinase.nunique()}")
    print(f"mapped to network phospho events: {mapped.event.nunique():,} of "
          f"{sum(1 for u in ev.unimod if u == 21):,} phospho events "
          f"({int((k.event.notna() & ~k.seq_ok).sum())} rows dropped for a residue mismatch)")

    subs = mapped.groupby("kinase").event.apply(lambda s: sorted(set(int(x) for x in s)))
    subs = subs[subs.map(len) >= 2]
    pair_kin = collections.defaultdict(set)
    for kin, es in subs.items():
        for a, b in itertools.combinations(es, 2):
            pair_kin[a * T.N + b].add(kin)          # a < b, the encoding of Tiers.pack
    codes = np.array(sorted(pair_kin), np.int64)
    I, J = codes // T.N, codes % T.N
    same = T.prot[I] == T.prot[J]
    top = subs.drop(DROP_KINASE, errors="ignore").map(len).sort_values(ascending=False).head(TOP_KINASES).index
    print(f"\nshared-kinase pairs among tested events: {len(codes):,} "
          f"(same protein {int(same.sum()):,}, different proteins {int((~same).sum()):,})")
    print(f"{DROP_KINASE}: {len(subs.get(DROP_KINASE, []))} mapped substrates; top {TOP_KINASES} other kinases by "
          "mapped substrates: " + ", ".join(f"{x} ({len(subs[x])})" for x in top))

    # ---- network edges
    net = {}
    for t, f in NETWORK_FILES.items():
        e = pd.read_csv(f, usecols=["nodeA", "nodeB"])
        a = e.nodeA.map(lambda n: idx[uls.norm_name(n)]).to_numpy()
        b = e.nodeB.map(lambda n: idx[uls.norm_name(n)]).to_numpy()
        net[t] = (a, b)
    out = pd.DataFrame({"nodeA": np.array(names)[I], "nodeB": np.array(names)[J], "same_protein": same,
                        "kinases": [";".join(sorted(pair_kin[c])) for c in codes]})
    for t, (a, b) in net.items():
        out[f"edge_{t}"] = uls.isin_sorted(codes, np.unique(T.pack(a, b)))
    out.to_csv(HERE / "psp-shared-kinase-pairs.csv", index=False)
    print("\nshared-kinase edges per network:")
    print(out[[f"edge_{t}" for t in net]].sum().to_string())

    # ---- co-detection-matched test over all tested pairs
    Of = O.astype(np.float32)
    SH = Of @ Of.T
    del Of
    AI, AJ = np.triu_indices(T.N, 1)
    AI, AJ = AI.astype(np.int32), AJ.astype(np.int32)
    dec = np.quantile(np.minimum(n_obs[AI], n_obs[AJ]), np.linspace(0, 1, N_DEC + 1)[1:-1])

    def cell_of(a, b):
        c = np.empty(len(a), np.int64)
        for s0 in range(0, len(a), 5_000_000):
            x, y = a[s0:s0 + 5_000_000], b[s0:s0 + 5_000_000]
            s = SH[x, y]
            jb = np.searchsorted(JB, s / (n_obs[x] + n_obs[y] - s), side="left") - 1
            db = np.searchsorted(dec, np.minimum(n_obs[x], n_obs[y]), side="right")
            c[s0:s0 + 5_000_000] = (jb * N_DEC + db) * 2 + (T.prot[x] == T.prot[y])
        return c

    bg = cell_of(AI, AJ)
    all_codes = AI.astype(np.int64) * T.N + AJ
    del AI, AJ
    flags = {"total": codes,
             f"without {DROP_KINASE}": codes[[bool(pair_kin[c] - {DROP_KINASE}) for c in codes]],
             f"without {DROP_KINASE} and the top {TOP_KINASES}":
                 codes[[bool(pair_kin[c] - {DROP_KINASE} - set(top)) for c in codes]]}
    rows = []
    rng = np.random.default_rng(SEED)
    net_cells = {t: (cell_of(a, b), T.pack(a, b)) for t, (a, b) in net.items()}
    for label, fc in flags.items():
        bg_flag = uls.isin_sorted(all_codes, fc)
        edges = {t: (c, uls.isin_sorted(p, fc)) for t, (c, p) in net_cells.items()}
        s, _, _, _ = tier4_test(bg, bg_flag, edges, rng)
        s = s.rename(columns={"diff_protein_edges": "edges", "tier4_edges": "shared_kinase_edges",
                              "tier4_pct": "shared_kinase_pct"})
        s.insert(0, "pairs", label)
        s.insert(3, "tested_pairs_flagged", int(bg_flag.sum()))
        s.insert(5, "expected_edges", s.edges * s.null_pct / 100)
        rows.append(s)
    test = pd.concat(rows)
    test.to_csv(HERE / "psp-shared-kinase-test.csv", index=False)
    for t in write_tables(test, T.N * (T.N - 1) // 2):
        print(t.to_string(index=False))
    print(f"\nShared-kinase edges against random tested pairs of the same co-detection and kind ({N_PERM} resamplings)")
    with pd.option_context("display.width", 250):
        print(test.round(4).to_string(index=False))

    # ---- per kinase, MoDPA network
    cell_s = pd.Series(bg)
    n_cell = cell_s.value_counts()
    ref_cells, ref_codes = net_cells["reference"]
    rows = []
    for kin, es in subs.items():
        kc = np.array(sorted(a * T.N + b for a, b in itertools.combinations(es, 2)), np.int64)
        f = uls.isin_sorted(all_codes, kc)
        rate = (cell_s[f].value_counts() / n_cell).fillna(0)
        exp = rate.reindex(ref_cells).fillna(0).sum()
        obs = int(uls.isin_sorted(ref_codes, kc).sum())
        rows.append(dict(kinase=kin, mapped_substrates=len(es), tested_pairs=len(kc), modpa_edges=obs,
                         expected_edges=exp, ratio=obs / exp if exp > 0 else np.nan,
                         p_poisson=stats.poisson.sf(obs - 1, exp) if exp > 0 else np.nan))
    per = pd.DataFrame(rows).sort_values("tested_pairs", ascending=False)
    per.to_csv(HERE / "psp-shared-kinase-per-kinase.csv", index=False)
    print("\nper kinase, MoDPA network (20 kinases with most tested pairs):")
    print(per.head(20).round(3).to_string(index=False))

    # ---- MoDPA edges by cosine bin, against pairs of the same co-detection
    score = pd.read_csv(NETWORK_FILES["reference"], usecols=["Score"]).Score.to_numpy()   # order of net
    print(chr(10) + "MoDPA edges by cosine bin, against tested pairs of the same co-detection:")
    with pd.option_context("display.width", 250):
        print(cosine_table(bg, all_codes, ref_cells, ref_codes, score, flags).to_string(index=False))


if __name__ == "__main__":
    main()
