"""
UniProt literature search for one MoDPA network, in a form that can be run on any network.

This is the simplified, network-agnostic version of the literature triage in `scripts/`. Those
scripts are frozen because `MoDPA-UniProt-literature-search-BACKUP.ipynb` reproduces the published
report from them. This module keeps the analysis and drops the report: one call per network writes
a handful of tables and a `summary.json`, so several networks can be compared side by side.

What is computed
----------------
Every PTM event pair of the association list is given an evidence tier from UniProtKB/Swiss-Prot
annotation alone, before any score is read. The best tier a pair qualifies for wins:

    1  both sites cited by residue and position in one CC PTM block (site-level crosstalk)
    2  both sites annotated "; by <same enzyme>"
    3  same protein, both sites annotated modified residues
    4  different proteins that interact (CC INTERACTION), share a CORUM or ComplexPortal complex,
       or name one another in CC SUBUNIT text
    5  both sites annotated with experimental or large-scale MS evidence, no documented link
       (type (a) evidence only, never counted as support)
    9  unsupported

"Supported" means tiers 1 to 4. The support rate of the network edges, of every |score| stratum
and of every cluster is then compared with a matched permutation null, in which each endpoint is
replaced by a random PTM event with the same modification type, detection-frequency decile and
protein annotation-density decile.

Differences from scripts/
-------------------------
* Pairs are keyed order-independently. `s13_tiers.py` joined the Tier 1, Tier 2 and co-peptide
  tables to the association list on (nodeA, nodeB) as stored. Those tables are name-sorted, but
  about a quarter of the pairs in the association lists are stored with nodeA > nodeB, so those
  pairs could not receive Tier 1, Tier 2 or the co-peptide flag.
* The score and q-value columns are configurable, so the SDC lists written by calculate_sdcorr.py
  (column `Score`) and the cosine lists written by calculate_cosine_null.py (column `cosine`, a
  parquet file) are both accepted.
* Detection frequency can be taken from the MoDPA input matrix (non-missing count per PTM event)
  as well as from N-runs-per-ptm.csv.gz.
* Swiss-Prot entries are matched through secondary accessions too.
* A matched null for the network edges as a whole is added. Report-only steps (shortlist,
  deliverable TSVs, PubMed classification, the same-residue control) are dropped.

Usage
-----
From Python (see MoDPA-UniProt-literature-search.ipynb):

    from uniprot_literature_search import run_network
    summary = run_network("keen_raman SDC", associations=..., network=..., clusters=...,
                          detection=..., sprot=...)

From the command line:

    python uniprot_literature_search.py NAME ASSOCIATIONS NETWORK --clusters C --detection D \
        --sprot uniprot_2026_03_sprot.dat.gz [--score-col cosine]
"""
from __future__ import annotations

import argparse
import collections
import datetime
import gzip
import itertools
import json
import math
import pathlib
import re
import time
from bisect import bisect_left, bisect_right

import duckdb
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import binomtest, false_discovery_control

HERE = pathlib.Path(__file__).resolve().parent

# |score| strata. A pair falls in the band whose lower edge it reaches, as in scripts/s13_tiers.py.
STRATA_EDGES = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.70]
STRATA = ["S01 <0.25", "S02 0.25-0.30", "S03 0.30-0.35", "S04 0.35-0.40", "S05 0.40-0.45",
          "S06 0.45-0.50", "S07 0.50-0.55", "S08 0.55-0.60", "S09 0.60-0.70", "S10 >=0.70"]

TIER_LABEL = {1: "1 explicit crosstalk", 2: "2 shared enzyme", 3: "3 same protein",
              4: "4 complex or interaction", 5: "5 both sites annotated", 9: "unsupported"}

# Unimod accession -> (name, residues the modification can occupy). Used by the positional QC.
UNIMOD = {
    1:   ("Acetyl",       set("K")),
    7:   ("Deamidated",   set("R")),     # citrullination on R in this study
    21:  ("Phospho",      set("STY")),
    23:  ("Dehydrated",   set("STY")),
    34:  ("Methyl",       set("KR")),
    36:  ("Dimethyl",     set("KR")),
    37:  ("Trimethyl",    set("K")),
    53:  ("HNE",          set("CHK")),
    64:  ("Succinyl",     set("K")),
    299: ("Carboxy",      set("KDE")),
    535: ("GG_ubiquitin", set("K")),
}

# Unimod accession -> regex over the Swiss-Prot feature note, for "same modification annotated".
# A modification missing here can still be annotated (ann_mod), never as the same chemistry.
SAMEMOD = {
    1:   re.compile(r"acetyl", re.I),
    7:   re.compile(r"citrullin|deimin", re.I),
    21:  re.compile(r"Phospho(serine|threonine|tyrosine)", re.I),
    23:  re.compile(r"dehydro(alanine|butyrine)", re.I),
    34:  re.compile(r"(N6-methyllysine|Omega-N-methylarginine|methylarginine|methyllysine)", re.I),
    36:  re.compile(r"dimethyl", re.I),
    37:  re.compile(r"trimethyl", re.I),
    53:  re.compile(r"hydroxynonenal", re.I),
    64:  re.compile(r"succinyl", re.I),
    299: re.compile(r"carboxy", re.I),
    535: re.compile(r"ubiquitin", re.I),
}

MODFEAT = {"MOD_RES", "CROSSLNK", "CARBOHYD", "LIPID"}
ECO_EXP = {"ECO:0000269"}                    # manual experimental
ECO_HTP = {"ECO:0007744", "ECO:0000244"}     # combinatorial, in practice large-scale MS

# Uppercase tokens that look like gene symbols in free text but are not.
STOP = set("""THE AND NOT FOR WITH FROM THIS THAT ARE MAY CAN ONE TWO SET MAX MIN PTM MS NMR ATP GTP DNA RNA
CTER NTER ECO PDB SDS TLC HPLC ALSO BUT WHEN ONLY HAS HAVE BEEN VIA ITS NON PRO ALA ARG ASN ASP CYS GLN GLU
GLY HIS ILE LEU LYS MET PHE SER THR TRP TYR VAL CELL TYPE FULL SITE SITES FORM FORMS ROLE HIGH LOW LIKE
INTO SUCH BOTH ALL ANY OUT OFF PER END ADP AMP CAMP""".split())

AA3 = "Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val"
POSMENT = re.compile(rf"\b({AA3})-(\d+)\b")
PMID_RE = re.compile(r"PubMed:(\d+)")
ECO_RE = re.compile(r"ECO:\d{7}")
BY_RE = re.compile(r";\s*by\s+([^;]+)")
GENE_TOKEN = re.compile(r"\b[A-Z][A-Z0-9-]{2,}\b")
ACC_RE = re.compile(r"\b([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?[;:]")


def log(msg):
    print(f"[{datetime.datetime.now():%H:%M:%S}] {msg}", flush=True)


def norm_name(name):
    """ACC|POS|RES|UNIMOD, accepting '[21]Phospho' or '21' as the fourth field."""
    acc, pos, res, mod = name.split("|")
    unimod = re.match(r"\[?(\d+)", mod).group(1)
    return f"{acc}|{pos}|{res}|{unimod}"


# ------------------------------------------------------------------------------------------------
# Swiss-Prot
# ------------------------------------------------------------------------------------------------

def _parse_entry(lines):
    """Parse one flat-file entry into the fields the evidence base needs.

    Same parser as scripts/s05_parse_sprot.py, trimmed to the fields used here. FT records span
    several lines and a qualifier value can wrap, which is what the last branch of the FT handling
    takes care of.
    """
    rec = {"acc": [], "gene": None, "seq": "", "features": [], "cc": {}, "dr": {}}
    cc_key, cc_buf, ft_cur, seq_lines, in_seq = None, [], None, [], False
    for ln in lines:
        tag, body = ln[:2], ln[5:].rstrip("\n")
        if in_seq:
            seq_lines.append(ln.strip().replace(" ", ""))
            continue
        if tag == "AC":
            rec["acc"] += [a.strip() for a in body.split(";") if a.strip()]
        elif tag == "GN":
            if rec["gene"] is None:
                m = re.search(r"Name=([^;{ ]+)", body)
                if m:
                    rec["gene"] = m.group(1)
        elif tag == "CC":
            if body.startswith("-!- "):
                if cc_key:
                    rec["cc"].setdefault(cc_key, []).append(" ".join(cc_buf).strip())
                head = body[4:]
                cc_key = head.split(":", 1)[0].strip()
                cc_buf = [head.split(":", 1)[1].strip()] if ":" in head else [""]
                if cc_key not in {"PTM", "SUBUNIT", "INTERACTION"}:
                    cc_key, cc_buf = None, []
            elif cc_key is not None and not body.startswith("---") and not body.startswith("Copy"):
                cc_buf.append(body.strip())
        elif tag == "DR":
            db = body.split(";", 1)[0].strip()
            if db in {"CORUM", "ComplexPortal"}:
                rec["dr"].setdefault(db, []).append(body.rstrip(".").strip())
        elif tag == "FT":
            if ln[5] != " ":
                if ft_cur:
                    rec["features"].append(ft_cur)
                parts = body.split(None, 1)
                ft_cur = None
                if parts[0] in MODFEAT:
                    ft_cur = {"type": parts[0], "loc": parts[1].strip() if len(parts) > 1 else "",
                              "note": "", "evidence": ""}
            elif ft_cur is not None:
                t = body.strip()
                if t.startswith("/note="):
                    ft_cur["note"] = t[6:].strip('"')
                elif t.startswith("/evidence="):
                    ft_cur["evidence"] = t[10:].strip('"')
                elif t.startswith("/"):
                    pass
                else:   # wrapped value of the qualifier opened last
                    for k in ("note", "evidence"):
                        if ft_cur[k]:
                            ft_cur[k] = ft_cur[k].rstrip('"') + " " + t.strip('"')
                            break
        elif tag == "SQ":
            in_seq = True
    if ft_cur:
        rec["features"].append(ft_cur)
    if cc_key:
        rec["cc"].setdefault(cc_key, []).append(" ".join(cc_buf).strip())
    rec["seq"] = "".join(seq_lines)
    for f in rec["features"]:
        f["eco"] = sorted(set(ECO_RE.findall(f.pop("evidence"))))
    return rec


def parse_sprot(sprot, cache_dir, taxid=9606):
    """Stream the Swiss-Prot flat file once and cache one JSON record per entry of `taxid`."""
    sprot = pathlib.Path(sprot)
    out = pathlib.Path(cache_dir) / f"{sprot.name.split('.')[0]}-taxid{taxid}.jsonl.gz"
    if out.exists():
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    log(f"parsing {sprot.name} (taxid {taxid}), about 2 minutes, once")
    ox = re.compile(rf"^OX   NCBI_TaxID={taxid}\b")
    tmp = out.with_name(out.name + ".tmp")
    t0, n_tot, n_kept, buf = time.time(), 0, 0, []
    with gzip.open(sprot, "rt", encoding="utf-8", errors="replace") as fh, \
         gzip.open(tmp, "wt", encoding="utf-8") as fo:
        for ln in fh:
            if ln.startswith("//"):
                n_tot += 1
                if any(ox.match(x) for x in buf if x.startswith("OX")):
                    fo.write(json.dumps(_parse_entry(buf), separators=(",", ":")) + "\n")
                    n_kept += 1
                buf = []
            else:
                buf.append(ln)
    tmp.replace(out)
    log(f"  {n_tot:,} entries scanned, {n_kept:,} kept, {time.time() - t0:.0f} s -> {out.name}")
    return out


class Evidence:
    """Per-protein UniProt evidence for a set of accessions, primary or secondary."""

    def __init__(self, sprot_jsonl, accs):
        prim = {}
        with gzip.open(sprot_jsonl, "rt", encoding="utf-8") as fh:
            for ln in fh:
                a = json.loads(ln)["acc"]
                prim[a[0]] = a[0]
                for s in a[1:]:
                    prim.setdefault(s, a[0])
        self.prim = {a: prim[a] for a in accs if a in prim}
        need = set(self.prim.values())
        self.seq, self.gene, self.subunit = {}, {}, {}
        self.sites = collections.defaultdict(list)      # (acc, pos) -> features
        self.ptmcc = collections.defaultdict(list)      # acc -> [set of cited positions]
        self.interact = collections.defaultdict(set)    # acc -> partner accessions
        self.complexes = collections.defaultdict(set)   # acc -> CORUM / ComplexPortal ids
        self.n_modfeat = collections.Counter()          # acc -> annotated modified positions
        with gzip.open(sprot_jsonl, "rt", encoding="utf-8") as fh:
            for ln in fh:
                r = json.loads(ln)
                p = r["acc"][0]
                if p not in need:
                    continue
                self.seq[p], self.gene[p] = r["seq"], r["gene"]
                for f in r["features"]:
                    m = re.match(r"^(\d+)(?:\.\.(\d+))?$", f["loc"].split()[0] if f["loc"] else "")
                    if not m:
                        continue
                    a = int(m.group(1))
                    b = int(m.group(2)) if m.group(2) else a
                    eco = set(f["eco"])
                    feat = dict(note=f["note"], exp=bool(eco & ECO_EXP), htp=bool(eco & ECO_HTP),
                                by=";".join(x.strip().rstrip(".") for x in BY_RE.findall(f["note"])))
                    span = {a, b} if f["type"] == "CROSSLNK" else (range(a, b + 1) if b - a < 50 else {a})
                    for pos in span:
                        self.sites[(p, pos)].append(feat)
                        self.n_modfeat[p] += 1
                for blk in r["cc"].get("PTM", []):
                    self.ptmcc[p].append({int(n) for _, n in POSMENT.findall(blk)})
                if r["cc"].get("SUBUNIT"):
                    self.subunit[p] = " ".join(r["cc"]["SUBUNIT"])
                for line in r["cc"].get("INTERACTION", []):
                    for m in ACC_RE.finditer(line):
                        self.interact[p].add(m.group(1))
                for db in ("CORUM", "ComplexPortal"):
                    for line in r["dr"].get(db, []):
                        self.complexes[p].add(line.split(";")[1].strip())


def norm_enz(s):
    """Split a '; by X' note into normalised enzyme names, as in scripts/s11_nodeann.py."""
    out = set()
    for tok in re.split(r"\s+and\s+|,|/|;", s or ""):
        t = re.sub(r"^(THE|A)\s+", "", tok.strip().strip(".").upper())
        if t and t != "AUTOCATALYSIS" and len(t) <= 20:
            out.add(t)
    return out


# ------------------------------------------------------------------------------------------------
# Pair sets and the tier function
# ------------------------------------------------------------------------------------------------

def isin_sorted(v, s):
    """Membership of v in the sorted array s."""
    if len(s) == 0:
        return np.zeros(len(v), bool)
    p = np.searchsorted(s, v)
    p[p >= len(s)] = 0
    return s[p] == v


class Tiers:
    """Node annotation, pair evidence and the vectorised tier assignment for one event set.

    Pairs are encoded order-independently as min*N + max over node indices, so the orientation in
    which a file stores a pair never matters.
    """

    def __init__(self, ev, E):
        self.N = N = len(ev)
        self.ev = ev
        pacc = ev.acc.map(lambda a: E.prim.get(a, a))
        self.prot, prot_uniq = pd.factorize(pacc)
        self.P = len(prot_uniq)

        # ---- per-event annotation, type (a) evidence
        ann = np.zeros(N, bool); same = np.zeros(N, bool); exp = np.zeros(N, bool); htp = np.zeros(N, bool)
        enz = collections.defaultdict(list)
        for k, (p, pos, mod) in enumerate(zip(pacc, ev.pos, ev.unimod)):
            feats = E.sites.get((p, pos), [])
            rx = SAMEMOD.get(mod)
            ann[k] = bool(feats)
            same[k] = rx is not None and any(rx.search(f["note"] or "") for f in feats)
            exp[k] = any(f["exp"] for f in feats)
            htp[k] = any(f["htp"] for f in feats)
            for f in feats:
                for e in norm_enz(f["by"]):
                    enz[e].append(k)
        self.ann, self.same, self.exp, self.htp = ann, same, exp, htp
        self.n_ann_on_protein = pacc.map(lambda p: E.n_modfeat.get(p, 0)).to_numpy()

        by_prot = collections.defaultdict(list)
        for k, (p, pos) in enumerate(zip(pacc, ev.pos)):
            by_prot[p].append((pos, k))

        # ---- Tier 1: both positions cited in one CC PTM block of the protein
        t1 = set()
        for p, blocks in E.ptmcc.items():
            for pos in blocks:
                if len(pos) < 2:
                    continue
                here = [k for q, k in by_prot.get(p, []) if q in pos]
                t1.update(itertools.combinations(here, 2))
        # ---- Tier 2: both sites "; by <same enzyme>"
        t2 = set()
        for ks in enz.values():
            t2.update(itertools.combinations(sorted(set(ks)), 2))
        # ---- Tier 4: protein pairs that interact, share a complex, or are named in SUBUNIT text
        code = {a: i for i, a in enumerate(prot_uniq)}
        gene2code = collections.defaultdict(set)
        for a in prot_uniq:
            if E.gene.get(a):
                gene2code[E.gene[a].upper()].add(code[a])
        t4 = set()
        for p, partners in E.interact.items():
            for q in partners:
                q = E.prim.get(q, q)
                if q in code and q != p:
                    t4.add((code[p], code[q]))
        cx = collections.defaultdict(set)
        for p, ids in E.complexes.items():
            for c in ids:
                cx[c].add(code[p])
        for mem in cx.values():
            if 2 <= len(mem) <= 200:
                t4.update(itertools.combinations(sorted(mem), 2))
        for p, txt in E.subunit.items():
            for tok in set(GENE_TOKEN.findall(txt)) - STOP:
                for q in gene2code.get(tok, ()):
                    if q != code[p]:
                        t4.add((code[p], q))
        # ---- co-quantification flag: both sites on one tryptic peptide, <= 2 missed cleavages
        cp = set()
        for p, lst in by_prot.items():
            s = E.seq.get(p)
            if not s or len(lst) < 2:
                continue
            cuts = [0] + [i + 1 for i, aa in enumerate(s)
                          if aa in "KR" and not (i + 1 < len(s) and s[i + 1] == "P")]
            if cuts[-1] != len(s):
                cuts.append(len(s))
            for (p1, k1), (p2, k2) in itertools.combinations(sorted(lst), 2):
                i = bisect_right(cuts, p1 - 1) - 1
                j = bisect_left(cuts, p2)
                if j - i <= 3:
                    cp.add((k1, k2))

        def packset(pairs, n):
            if not pairs:
                return np.zeros(0, np.int64)
            a = np.array(list(pairs), np.int64)
            return np.unique(np.minimum(a[:, 0], a[:, 1]) * n + np.maximum(a[:, 0], a[:, 1]))

        self.S_T1, self.S_T2 = packset(t1, N), packset(t2, N)
        self.S_T4, self.S_CP = packset(t4, self.P), packset(cp, N)

    def pack(self, i, j):
        i = np.asarray(i, np.int64); j = np.asarray(j, np.int64)
        return np.minimum(i, j) * self.N + np.maximum(i, j)

    def tier(self, i, j):
        """Tier of each pair (i, j). Stronger tiers overwrite weaker ones, so the best one wins."""
        i = np.asarray(i, np.int64); j = np.asarray(j, np.int64)
        pi, pj = self.prot[i].astype(np.int64), self.prot[j].astype(np.int64)
        same_prot = pi == pj
        ann, exp, htp = self.ann, self.exp, self.htp
        t = np.full(len(i), 9, np.int8)
        t[ann[i] & ann[j] & (exp[i] | htp[i]) & (exp[j] | htp[j])] = 5
        t[~same_prot & isin_sorted(np.minimum(pi, pj) * self.P + np.maximum(pi, pj), self.S_T4)] = 4
        t[same_prot & ann[i] & ann[j]] = 3
        k = self.pack(i, j)
        t[isin_sorted(k, self.S_T2)] = 2
        t[isin_sorted(k, self.S_T1)] = 1
        return t

    def copeptide(self, i, j):
        return isin_sorted(self.pack(i, j), self.S_CP)


# ------------------------------------------------------------------------------------------------
# Matched null and monotonicity
# ------------------------------------------------------------------------------------------------

class MatchedNull:
    """Node-level matched permutation null, as in scripts/s15_background.py.

    Each event is binned on (modification, detection-frequency decile, annotation-density decile),
    coarsened to (modification, detection decile) and then (modification) when a bin holds fewer
    than 5 events. A permutation replaces both endpoints of every observed pair by a random event
    from its own bin and recomputes the tier.
    """

    def __init__(self, T, n_runs, n_perm=1000, max_sample=200_000, seed=42):
        self.T, self.n_perm, self.max_sample = T, n_perm, max_sample
        self.rng = np.random.default_rng(seed)

        def dec(x):
            r = pd.Series(x).rank(method="average", pct=True).to_numpy()
            return np.clip((r * 10).astype(int), 0, 9)

        mod = T.ev.unimod.to_numpy()
        levels = [[f"{m}|{a}|{b}" for m, a, b in zip(mod, dec(n_runs), dec(T.n_ann_on_protein))],
                  [f"{m}|{a}" for m, a in zip(mod, dec(n_runs))],
                  [f"{m}" for m in mod]]
        members = []
        for keys in levels:
            d = collections.defaultdict(list)
            for i, k in enumerate(keys):
                d[k].append(i)
            members.append(d)
        bins = []
        for i in range(T.N):
            for lvl, keys in enumerate(levels):
                b = members[lvl][keys[i]]
                if len(b) >= 5 or lvl == 2:
                    bins.append(b)
                    break
        self.bsize = np.array([len(b) for b in bins], np.int64)
        self.bstart = np.concatenate([[0], np.cumsum(self.bsize)[:-1]])
        self.bflat = np.concatenate([np.asarray(b, np.int64) for b in bins])

    def test(self, i, j):
        """Observed and null rates for the pairs (i, j), on a seeded sample of at most max_sample."""
        i = np.asarray(i, np.int64); j = np.asarray(j, np.int64)
        if len(i) > self.max_sample:
            pick = np.sort(self.rng.choice(len(i), self.max_sample, replace=False))
            i, j = i[pick], j[pick]
        m = len(i)
        ot = self.T.tier(i, j)
        o14, o12 = float((ot <= 4).mean()), float((ot <= 2).mean())
        n14, n12 = np.empty(self.n_perm), np.empty(self.n_perm)
        s0, z0, s1, z1 = self.bstart[i], self.bsize[i], self.bstart[j], self.bsize[j]
        for p in range(self.n_perm):
            si = self.bflat[s0 + (self.rng.random(m) * z0).astype(np.int64)]
            sj = self.bflat[s1 + (self.rng.random(m) * z1).astype(np.int64)]
            keep = si != sj
            tt = self.T.tier(si[keep], sj[keep])
            n14[p], n12[p] = (tt <= 4).mean(), (tt <= 2).mean()

        def pvals(o, nul):
            up = (1 + np.sum(nul >= o)) / (1 + len(nul))
            lo = (1 + np.sum(nul <= o)) / (1 + len(nul))
            return up, lo, min(1.0, 2 * min(up, lo))

        up14, lo14, two14 = pvals(o14, n14)
        up12, _, _ = pvals(o12, n12)
        return dict(m_tested=m, obs_T1_4=o14, null_T1_4=n14.mean(), null_sd_T1_4=n14.std(),
                    ratio_T1_4=o14 / max(n14.mean(), 1e-12), p_up_T1_4=up14, p_lo_T1_4=lo14,
                    p_2s_T1_4=two14, obs_T1_2=o12, null_T1_2=n12.mean(),
                    ratio_T1_2=o12 / max(n12.mean(), 1e-12), p_up_T1_2=up12)


def spearman_perm(x, y, n_mc=200_000, seed=42):
    """Spearman rho with a two-sided permutation p-value, exact up to 8 points (scripts/s24)."""
    rx = pd.Series(x).rank().to_numpy(float).copy(); rx -= rx.mean()
    ry = pd.Series(y).rank().to_numpy(float).copy(); ry -= ry.mean()
    denom = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    if denom == 0:
        return float("nan"), float("nan")
    rho, obs = float(rx @ ry / denom), abs(rx @ ry) - 1e-9
    if math.factorial(len(x)) <= 40_320:
        P = np.array(list(itertools.permutations(ry)))
        return rho, float((np.abs(P @ rx) >= obs).mean())
    P = np.random.default_rng(seed).permuted(np.tile(ry, (n_mc, 1)), axis=1)
    return rho, (1 + int((np.abs(P @ rx) >= obs).sum())) / (1 + n_mc)


# ------------------------------------------------------------------------------------------------
# Inputs
# ------------------------------------------------------------------------------------------------

def _source(path):
    p = pathlib.Path(path).as_posix()
    return f"read_parquet('{p}')" if p.endswith(".parquet") else f"read_csv_auto('{p}', header=true)"


def load_pairs(associations, score_col, qvalue_col, cache, memory="8GB", threads=8):
    """Association list -> (node names, i, j, score, q), cached as integer-indexed parquet."""
    pairs_pq, nodes_pq = cache / "pairs.parquet", cache / "nodes.parquet"
    if not (pairs_pq.exists() and nodes_pq.exists()):
        log(f"reading {pathlib.Path(associations).name} (score '{score_col}', q-value '{qvalue_col}')")
        t0 = time.time()
        tmp = cache / "duckdb_tmp"
        con = duckdb.connect()
        con.execute(f"PRAGMA threads={threads}; PRAGMA memory_limit='{memory}'; "
                    f"PRAGMA temp_directory='{tmp.as_posix()}';")
        q = f'CAST("{qvalue_col}" AS DOUBLE)' if qvalue_col else "CAST(0 AS DOUBLE)"
        con.execute(f"""CREATE TEMP TABLE assoc AS SELECT nodeA, nodeB,
                        CAST("{score_col}" AS DOUBLE) AS score, {q} AS q
                        FROM {_source(associations)} WHERE nodeA <> nodeB""")
        con.execute("""CREATE TEMP TABLE nodes AS SELECT name, (row_number() OVER (ORDER BY name) - 1)::INTEGER AS idx
                       FROM (SELECT nodeA AS name FROM assoc UNION SELECT nodeB FROM assoc)""")
        con.execute(f"""COPY (SELECT a.idx AS i, b.idx AS j, r.score, r.q FROM assoc r
                        JOIN nodes a ON a.name = r.nodeA JOIN nodes b ON b.name = r.nodeB)
                        TO '{pairs_pq.as_posix()}' (FORMAT PARQUET, COMPRESSION ZSTD)""")
        con.execute(f"COPY (SELECT name FROM nodes ORDER BY idx) TO '{nodes_pq.as_posix()}' (FORMAT PARQUET)")
        con.close()
        log(f"  cached in {time.time() - t0:.0f} s")
    names = pq.read_table(nodes_pq).column("name").to_pylist()
    t = pq.read_table(pairs_pq)
    return (names, t.column("i").to_numpy(), t.column("j").to_numpy(),
            t.column("score").to_numpy(), t.column("q").to_numpy())


def load_detection(path):
    """PTM event name -> number of runs it was detected in.

    Accepts the MoDPA input matrix as a pickle (events x runs, NaN = not detected) or
    N-runs-per-ptm.csv(.gz) with the columns UniAcc, ptm_loc, ptm_res, ptm_name and n_runs.
    """
    path = pathlib.Path(path)
    if ".pkl" in path.suffixes:
        m = pd.read_pickle(path)
        return {norm_name(n): int(c) for n, c in m.notna().sum(axis=1).items()}
    d = pd.read_csv(path)
    mod = d.ptm_name.str.extract(r"^\[(\d+)\]")[0]
    keys = d.UniAcc + "|" + d.ptm_loc.astype(str) + "|" + d.ptm_res + "|" + mod
    return dict(zip(keys, d.n_runs.astype(int)))


def find_networks(grid, kinds, tag=None):
    """List the networks of one grid search, as keyword dicts for run_network.

    grid   folder of the grid search. It is searched recursively, so it covers the model run
           folders below it and the baseline networks in the folder itself.
    kinds  {network prefix: (association list glob, score column)}. The prefix is the --prefix
           given to build_modpa_network.py. Every <prefix>-filtered-distances.csv under grid is
           paired with the one association list matching the glob in the same folder, and with
           <prefix>-Leiden-clusters.csv when that file exists.
    tag    first word of every run name, which keeps grid searches apart in work_dir. Defaults to
           the name of the grid folder.

    Run names are "<tag> <model> <kind>": model is the last part of the run folder name, or
    "baseline" for a network in the grid folder itself, and kind is "SDC" for the score column
    Score and the score column otherwise. A network whose folder has no matching association list,
    or more than one, is skipped with a message.
    """
    grid = pathlib.Path(grid)
    tag = grid.name if tag is None else tag
    nets = []
    for prefix, (pattern, score_col) in kinds.items():
        for net in sorted(grid.rglob(f"{prefix}-filtered-distances.csv")):
            folder = net.parent
            lists = sorted(folder.glob(pattern))
            if len(lists) != 1:
                log(f"skipped {net.relative_to(grid).as_posix()}: "
                    f"{len(lists)} association lists match {pattern!r}")
                continue
            model = "baseline" if folder == grid else folder.name.split("-")[-1]
            kind = "SDC" if score_col == "Score" else score_col
            clusters = folder / f"{prefix}-Leiden-clusters.csv"
            nets.append(dict(name=" ".join(x for x in (tag, model, kind) if x),
                             associations=lists[0], score_col=score_col, network=net,
                             clusters=clusters if clusters.exists() else None))
    dup = [n for n, c in collections.Counter(n["name"] for n in nets).items() if c > 1]
    if dup:
        raise ValueError(f"run names are not unique, which would mix their outputs: {dup}")
    return nets


# ------------------------------------------------------------------------------------------------
# One network
# ------------------------------------------------------------------------------------------------

def run_dir(work_dir, name):
    """Output folder of the run called `name`."""
    return pathlib.Path(work_dir) / re.sub(r"[^\w.-]+", "_", name)


def run_network(name, associations, network, clusters=None, *, detection, sprot,
                score_col="Score", qvalue_col="qvalue", alpha=0.05, work_dir=None,
                n_perm=1000, max_sample=200_000, seed=42, taxid=9606, min_cluster_edges=20,
                strata_significant_only=False, memory="8GB", threads=8, force=False):
    """Run the literature search on one network and return its summary as a dict.

    Parameters
    ----------
    name          label of the run, also the name of its output folder under work_dir
    associations  full association list: SDC .csv.gz from calculate_sdcorr.py or cosine .parquet
                  from calculate_cosine_null.py
    network       <prefix>-filtered-distances.csv, the edges of the network (nodeA, nodeB)
    clusters      <prefix>-Leiden-clusters.csv (name, LeidenCluster); None skips cluster metrics
    detection     MoDPA input matrix (.pkl.gz) or N-runs-per-ptm.csv.gz, for the matched null
    sprot         Swiss-Prot flat file, e.g. uniprot_2026_03_sprot.dat.gz
    score_col     score column of the association list ('Score' for SDC, 'cosine' for cosine)
    qvalue_col    q-value column; None treats every pair as significant
    alpha         significance threshold on the q-value
    n_perm        permutations per null test; max_sample caps the pairs per test
    strata_significant_only
                  False (default) builds the |score| strata from every tested pair, True from the
                  significant pairs only, as the published report did. The default keeps networks
                  comparable: q < 0.05 keeps 97% of an SDC list but only the pairs above about 0.6
                  of a cosine list, which would leave the lower strata empty.

    Writes to work_dir/name: summary.json, strata.csv, tiers.csv, clusters.csv and
    network_edges.csv. The summary is reused on later calls unless force=True; the parsed
    association list is cached as pairs.parquet and nodes.parquet regardless.
    """
    work_dir = pathlib.Path(work_dir) if work_dir else HERE / "work"
    out = run_dir(work_dir, name)
    out.mkdir(parents=True, exist_ok=True)
    if (out / "summary.json").exists() and not force:
        log(f"{name}: summary exists, reusing (force=True to recompute)")
        return json.loads((out / "summary.json").read_text())
    t_start = time.time()
    log(f"=== {name} ===")
    settings = dict(name=name, associations=str(associations), network=str(network),
                    clusters=str(clusters) if clusters else None, detection=str(detection),
                    sprot=str(sprot), score_col=score_col, qvalue_col=qvalue_col, alpha=alpha,
                    n_perm=n_perm, max_sample=max_sample, seed=seed, taxid=taxid,
                    strata_significant_only=strata_significant_only)

    # ---- inputs
    names, I, J, score, q = load_pairs(associations, score_col, qvalue_col, out, memory, threads)
    N = len(names)
    idx = {n: k for k, n in enumerate(names)}
    parts = [n.split("|") for n in names]
    ev = pd.DataFrame({"name": names, "acc": [p[0] for p in parts],
                       "pos": [int(p[1]) for p in parts], "res": [p[2] for p in parts],
                       "unimod": [int(re.match(r"\[?(\d+)", p[3]).group(1)) for p in parts]})
    log(f"  {len(I):,} pairs over {N:,} PTM events on {ev.acc.nunique():,} proteins")
    if len(I) != N * (N - 1) // 2:
        log(f"  note: {N * (N - 1) // 2:,} pairs expected for a complete upper triangle")

    det = load_detection(detection)
    n_runs = np.array([det.get(norm_name(n), np.nan) for n in names], float)
    no_det = int(np.isnan(n_runs).sum())
    if no_det:
        log(f"  {no_det} events have no detection count; they share the lowest detection decile")
        n_runs = np.nan_to_num(n_runs, nan=0.0)

    E = Evidence(parse_sprot(sprot, work_dir / "_shared", taxid), set(ev.acc))
    T = Tiers(ev, E)

    # positional QC: the stated residue must sit at the stated 1-based position of the sequence
    def qc(row):
        s = E.seq.get(E.prim.get(row.acc, ""), "")
        allowed = UNIMOD.get(row.unimod, (None, None))[1]
        return (0 < row.pos <= len(s) and s[row.pos - 1] == row.res
                and (allowed is None or row.res in allowed))
    qc_ok = np.array([qc(r) for r in ev.itertuples()])
    no_seq = int(sum(E.prim.get(a) is None for a in ev.acc.unique()))
    log(f"  positional QC: {int((~qc_ok).sum())} of {N:,} events fail; "
        f"{no_seq} proteins not in Swiss-Prot")

    net = pd.read_csv(network, usecols=["nodeA", "nodeB"])
    ni, nj = net.nodeA.map(idx), net.nodeB.map(idx)
    ok = ni.notna() & nj.notna()
    net_missing = int((~ok).sum())
    if net_missing:
        log(f"  WARNING: {net_missing} network edges have an endpoint absent from the association list")
    S_NET = np.unique(T.pack(ni[ok].astype(int).to_numpy(), nj[ok].astype(int).to_numpy()))

    lab = np.full(N, -1, np.int64)
    n_clusters = None
    if clusters:
        cl = pd.read_csv(clusters, usecols=["name", "LeidenCluster"])
        k = cl.name.map(idx)
        lab[k.dropna().astype(int).to_numpy()] = cl.LeidenCluster[k.notna()].to_numpy()
        n_clusters = int(cl.LeidenCluster.nunique())

    # ---- tier, flags and stratum of every pair, in chunks
    log("  assigning tiers")
    n = len(I)
    tier = np.empty(n, np.int8); cop = np.empty(n, bool); innet = np.empty(n, bool)
    for a in range(0, n, 5_000_000):
        b = min(n, a + 5_000_000)
        tier[a:b] = T.tier(I[a:b], J[a:b])
        cop[a:b] = T.copeptide(I[a:b], J[a:b])
        innet[a:b] = isin_sorted(T.pack(I[a:b], J[a:b]), S_NET)
    sig = (q < alpha) if qvalue_col else np.ones(n, bool)
    in_strata = sig if strata_significant_only else np.ones(n, bool)
    stratum = np.searchsorted(STRATA_EDGES, np.abs(score), side="right").astype(np.int8)
    pos = score >= 0
    sup = tier <= 4

    # ---- tier table: significant pairs, network edges, retention
    rows = []
    for t in (1, 2, 3, 4, 5, 9):
        s_t, n_t = sig & (tier == t), innet & (tier == t)
        rows.append(dict(tier=TIER_LABEL[t], significant=int(s_t.sum()), network=int(n_t.sum()),
                         network_copeptide=int((n_t & cop).sum()),
                         significant_in_network=int((s_t & innet).sum())))
    tiers = pd.DataFrame(rows)
    tiers["retained_pct"] = 100 * tiers.significant_in_network / tiers.significant.replace(0, np.nan)
    tiers.to_csv(out / "tiers.csv", index=False)

    # ---- strata: exact rates over every cell, matched null where the cell holds >= 20 pairs
    log(f"  matched null ({n_perm} permutations per test)")
    null = MatchedNull(T, n_runs, n_perm=n_perm, max_sample=max_sample, seed=seed)
    rows = []
    for sg, smask in (("pos", pos), ("neg", ~pos)):
        for k, lbl in enumerate(STRATA):
            cell = np.flatnonzero(in_strata & smask & (stratum == k))
            r = dict(stratum=lbl, sign=sg, n=len(cell))
            if len(cell):
                tt = tier[cell]
                r.update(exact_T1_4=float((tt <= 4).mean()), exact_T1_2=float((tt <= 2).mean()),
                         exact_T1_5=float((tt <= 5).mean()), copeptide=float(cop[cell].mean()),
                         in_network=int(innet[cell].sum()))
            if len(cell) >= 20:
                r.update(null.test(I[cell], J[cell]))
            rows.append(r)
    strata = pd.DataFrame(rows)

    net_cells = np.flatnonzero(innet)
    net_test = null.test(I[net_cells], J[net_cells]) if len(net_cells) >= 20 else {}
    nocop = net_cells[~cop[net_cells]]
    strata.to_csv(out / "strata.csv", index=False)

    mono = {}
    for sg in ("pos", "neg"):
        s = strata[(strata.sign == sg) & (strata.n >= 20)]
        if len(s) >= 4:
            mono[sg] = spearman_perm(np.arange(len(s)), s.exact_T1_4.to_numpy())

    # ---- clusters: capture of supported edges and per-cluster enrichment
    csum = {}
    if clusters:
        within = net_cells[(lab[I[net_cells]] >= 0) & (lab[I[net_cells]] == lab[J[net_cells]])]
        c = pd.DataFrame({"cluster": lab[I[within]], "supported": sup[within]})
        ct = c.groupby("cluster").agg(edges_within=("supported", "size"), supported=("supported", "sum"))
        ct["n_nodes"] = pd.Series(lab[lab >= 0]).value_counts()
        g = ct.supported.sum() / max(ct.edges_within.sum(), 1)
        ct["frac_supported"] = ct.supported / ct.edges_within
        ct["enrichment"] = ct.frac_supported / g if g > 0 else np.nan
        test = ct.edges_within >= min_cluster_edges
        ct["p"], ct["q"] = np.nan, np.nan
        if test.any() and g > 0:
            ct.loc[test, "p"] = [binomtest(int(s), int(e), g).pvalue
                                 for s, e in zip(ct.supported[test], ct.edges_within[test])]
            ct.loc[test, "q"] = false_discovery_control(ct.loc[test, "p"].to_numpy())
        ct.sort_values("edges_within", ascending=False).to_csv(out / "clusters.csv")
        sup_net = sup[net_cells]
        csum = dict(
            n_clusters=n_clusters,
            net_within_cluster_pct=100 * len(within) / max(len(net_cells), 1),
            net_supported_within_cluster_pct=100 * float(np.isin(net_cells[sup_net], within).mean())
            if sup_net.any() else float("nan"),
            within_cluster_supported_pct=100 * g,
            clusters_tested=int(test.sum()),
            clusters_enriched=int(((ct.q < 0.05) & (ct.enrichment > 1)).sum()),
            clusters_depleted=int(((ct.q < 0.05) & (ct.enrichment < 1)).sum()))

    # ---- network edge table
    e = pd.DataFrame({"nodeA": [names[x] for x in I[net_cells]], "nodeB": [names[x] for x in J[net_cells]],
                      "score": score[net_cells], "qvalue": q[net_cells] if qvalue_col else np.nan,
                      "tier": tier[net_cells], "copeptide": cop[net_cells],
                      "clusterA": lab[I[net_cells]], "clusterB": lab[J[net_cells]]})
    e.sort_values(["tier", "score"], ascending=[True, False]).to_csv(out / "network_edges.csv", index=False)

    # ---- summary
    pct = lambda x: 100 * float(np.mean(x)) if len(x) else float("nan")
    top = strata[(strata.sign == "pos") & strata.ratio_T1_4.notna()] if "ratio_T1_4" in strata else strata.iloc[:0]
    tn = {int(t): int(c) for t, c in zip(*np.unique(tier[net_cells], return_counts=True))}
    summary = dict(
        **settings,
        events=N, proteins=int(ev.acc.nunique()), pairs=int(n), significant=int(sig.sum()),
        significant_pct=pct(sig), events_failing_qc=int((~qc_ok).sum()),
        proteins_not_in_sprot=no_seq, events_without_detection=no_det,
        net_edges=int(len(net_cells)), net_edges_unmatched=net_missing,
        net_edges_not_significant=int((innet & ~sig).sum()),
        net_nodes=int(len(np.unique(np.concatenate([I[net_cells], J[net_cells]])))),
        **{f"net_T{t}": tn.get(t, 0) for t in (1, 2, 3, 4, 5, 9)},
        net_T1_4_pct=pct(sup[net_cells]),
        net_T1_2_pct=pct(tier[net_cells] <= 2),
        net_T1_4_pct_copeptide_dropped=pct(sup[nocop]),
        net_copeptide_pct=pct(cop[net_cells]),
        net_null_T1_4_pct=100 * net_test.get("null_T1_4", np.nan),
        net_ratio_T1_4=net_test.get("ratio_T1_4", np.nan),
        net_p_up_T1_4=net_test.get("p_up_T1_4", np.nan),
        net_ratio_T1_2=net_test.get("ratio_T1_2", np.nan),
        net_p_up_T1_2=net_test.get("p_up_T1_2", np.nan),
        all_T1_4_pct=pct(sup),
        sig_T1_4_pct=pct(sup[sig]),
        sig_T1_4_retained_pct=100 * int((sup & sig & innet).sum()) / max(int((sup & sig).sum()), 1),
        sig_T1_retained=f"{int(((tier == 1) & sig & innet).sum())} of {int(((tier == 1) & sig).sum())}",
        top_pos_stratum=top.stratum.iloc[-1] if len(top) else None,
        top_pos_stratum_ratio_T1_4=float(top.ratio_T1_4.iloc[-1]) if len(top) else float("nan"),
        mono_pos_rho=mono.get("pos", (np.nan, np.nan))[0], mono_pos_p=mono.get("pos", (np.nan, np.nan))[1],
        mono_neg_rho=mono.get("neg", (np.nan, np.nan))[0], mono_neg_p=mono.get("neg", (np.nan, np.nan))[1],
        **csum,
        runtime_s=round(time.time() - t_start),
        finished=f"{datetime.datetime.now():%Y-%m-%d %H:%M:%S}")
    summary = {k: (None if isinstance(v, float) and math.isnan(v) else v) for k, v in summary.items()}
    (out / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
    null_txt = (f"{summary['net_ratio_T1_4']:.2f}x the matched null (p = {summary['net_p_up_T1_4']:.2E})"
                if summary["net_ratio_T1_4"] is not None
                else f"no null test (fewer than 20 edges)" if summary["net_edges"] < 20 else "no null test")
    pct_txt = f"{summary['net_T1_4_pct']:.2f}%" if summary["net_T1_4_pct"] is not None else "n/a"
    log(f"  network: {summary['net_edges']:,} edges, {pct_txt} supported, {null_txt}; "
        f"done in {summary['runtime_s']:.0f} s")
    return summary


def compare(summaries):
    """Summaries of several runs as one table, one column per network."""
    return pd.DataFrame(summaries).set_index("name").T


def main():
    ap = argparse.ArgumentParser(description="UniProt literature search for one MoDPA network.")
    ap.add_argument("name", help="label of the run and name of its output folder")
    ap.add_argument("associations", help="full association list (.csv.gz or .parquet)")
    ap.add_argument("network", help="<prefix>-filtered-distances.csv")
    ap.add_argument("--clusters", help="<prefix>-Leiden-clusters.csv")
    ap.add_argument("--detection", required=True,
                    help="MoDPA input matrix (.pkl.gz) or N-runs-per-ptm.csv.gz")
    ap.add_argument("--sprot", required=True, help="Swiss-Prot flat file (.dat.gz)")
    ap.add_argument("--score-col", default="Score", help="'Score' for SDC lists, 'cosine' for cosine lists")
    ap.add_argument("--qvalue-col", default="qvalue", help="q-value column; 'none' treats every pair as significant")
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--work-dir", default=None, help="output root, default work/ next to this file")
    ap.add_argument("--n-perm", type=int, default=1000)
    ap.add_argument("--max-sample", type=int, default=200_000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--strata-significant-only", action="store_true",
                    help="build the |score| strata from significant pairs only")
    ap.add_argument("--memory", default="8GB", help="duckdb memory limit while reading the list")
    ap.add_argument("--force", action="store_true", help="recompute even if summary.json exists")
    a = ap.parse_args()
    s = run_network(a.name, a.associations, a.network, a.clusters, detection=a.detection,
                    sprot=a.sprot, score_col=a.score_col,
                    qvalue_col=None if a.qvalue_col.lower() == "none" else a.qvalue_col,
                    alpha=a.alpha, work_dir=a.work_dir, n_perm=a.n_perm, max_sample=a.max_sample,
                    seed=a.seed, strata_significant_only=a.strata_significant_only,
                    memory=a.memory, force=a.force)
    print(json.dumps(s, indent=1, default=float))


if __name__ == "__main__":
    main()
