"""
Offline Reactome over-representation analysis for a pinned Reactome release.

Why this exists
---------------
The Reactome Analysis Service (used by 20260901-reactome-enrichment.ipynb through
reactome2py) only serves the current release, and Reactome publishes no archived service
for recent releases (the stand-alone Docker images stop at Release 77). To rerun the ORA
on a specific release, e.g. v97 to match the pathway hierarchy used by the notebook, this
module rebuilds the test from that release's flat files:

    https://download.reactome.org/<version>/UniProt2Reactome_All_Levels.txt
    https://download.reactome.org/<version>/ReactomePathways.txt

Only the Homo sapiens rows are kept and cached in reactome-files/v<version>/ next to this
file (about 5 MB per release), so later runs are offline and deterministic.

Method
------
Counting follows the Analysis Service, which counts entities, not submitted identifiers:
a submitted canonical accession (e.g. P02545) matches every isoform entity of that protein
present in the pathway (P02545, P02545-1, P02545-2). For each pathway with at least one
match:

    S = number of human UniProt entities annotated in Reactome (isoforms counted separately)
    K = number of UniProt entities annotated to the pathway
    n = number of UniProt entities matched by the submitted accessions anywhere in Reactome
    k = number of UniProt entities in the pathway matched by the submitted accessions
    p = P(X >= k), X ~ Hypergeometric(S, K, n)

and p-values are Benjamini-Hochberg corrected over all pathways with k >= 1 (the set the
Analysis Service reports with pValue=1).

Differences from the live Analysis Service, measured against the service's v98 results for
the three 2026-11-08 cosine runs (92 clusters; those live-service runs are archived in
superseded-2026-11-08.zip):
- the tested pathways and k (entities_found) are identical;
- K counts UniProt entities only. The service's pathway totals with resource=TOTAL also
  contain small molecules and other entities that the flat files do not fully describe, so
  its p-values differ somewhat;
- the service uses a binomial approximation; a hypergeometric test is used here. The two
  agree closely (pooled Jaccard of the
  FDR<0.01 calls vs the service: 0.879 hypergeometric, 0.877 binomial);
- median per-cluster Spearman correlation of the FDRs with the service: 0.968. Pooled
  FDR<0.01 calls: 4440 live, 4599 local, 4228 shared.
- reactions_found / reactions_tot are not computed (NaN); no downstream step uses them.

Usage
-----
    from reactome_local_ora import LocalReactome, matrix_proteins
    reactome = LocalReactome(97)
    table = reactome.run_ora(["P02545", "P49792", ...])   # same columns as the notebook's run_ora
    detected = matrix_proteins("../2-VAE-code/2026-11-17-CombinedFractions2/original.pkl.gz")
    table = reactome.run_ora(cluster_proteins, background=detected)   # detected-protein background
    sizes = reactome.background_sizes(proteins)           # {stId: entities found}, like the
                                                          # service's entities.found
    counts = reactome.protein_counts(proteins)            # pd.Series {stId: distinct proteins}
"""
import os

import numpy as np
import pandas as pd
from scipy import stats

BASE = os.path.dirname(os.path.abspath(__file__))
CACHE_ROOT = os.path.join(BASE, "reactome-files")
DOWNLOAD_URL = "https://download.reactome.org/{version}/{name}"
ORA_COLS = ["stId", "name", "FDR", "entities_found", "entities_tot",
            "reactions_found", "reactions_tot", "token"]


def bh_adjust(pvals) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (no NaN handling: pass finite p-values only)."""
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    if m == 0:
        return p
    order = np.argsort(p)
    adj = p[order] * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.clip(adj, 0, 1)
    return out


def _cached_human_table(version: int, name: str, columns: list, usecols: list) -> pd.DataFrame:
    """Read the Homo sapiens rows of a Reactome flat file, downloading and caching on first use."""
    folder = os.path.join(CACHE_ROOT, f"v{version}")
    cache = os.path.join(folder, name.replace(".txt", "-human.tsv"))
    if os.path.isfile(cache):
        return pd.read_csv(cache, sep="\t", dtype=str)
    url = DOWNLOAD_URL.format(version=version, name=name)
    print(f"  downloading {url}")
    table = pd.read_csv(url, sep="\t", header=None, usecols=usecols, names=columns, dtype=str,
                        storage_options={"User-Agent": "MoDPA-local-reactome/1.0"})
    table = table[table.species == "Homo sapiens"].drop(columns="species").drop_duplicates()
    os.makedirs(folder, exist_ok=True)
    table.to_csv(cache, sep="\t", index=False)
    return table


class LocalReactome:
    """Reactome ORA on the flat files of one release (see the module docstring)."""

    def __init__(self, version: int):
        self.version = int(version)
        mapping = _cached_human_table(self.version, "UniProt2Reactome_All_Levels.txt",
                                      ["entity", "stId", "species"], [0, 1, 5])
        mapping = mapping.drop_duplicates(["entity", "stId"])
        mapping["accession"] = mapping.entity.str.replace(r"-\d+$", "", regex=True)
        self.mapping = mapping
        names = _cached_human_table(self.version, "ReactomePathways.txt",
                                    ["stId", "name", "species"], [0, 1, 2])
        self.names = dict(zip(names.stId, names.name))
        self.entities = mapping[["entity", "accession"]].drop_duplicates()
        self.species_total = len(self.entities)
        self.pathway_total = mapping.groupby("stId").entity.nunique()

    def _found(self, accessions) -> pd.Series:
        """Per pathway: number of UniProt entities matched by the accessions (entities_found)."""
        hits = self.mapping[self.mapping.accession.isin(set(accessions))]
        return hits.groupby("stId").entity.nunique()

    def run_ora(self, accessions, background=None) -> pd.DataFrame:
        """ORA of one accession list; returns every pathway with >= 1 match, sorted by FDR.

        Without `background`, the test is against every human UniProt entity in Reactome, as the
        Analysis Service does. With `background` (an iterable of UniProt accessions, e.g. the
        proteins detected in the experiment), the test is against that list instead; see
        run_ora_background.
        """
        if background is not None:
            return self.run_ora_background(accessions, background)
        accessions = set(accessions)
        found = self._found(accessions)
        if found.empty:
            return pd.DataFrame(columns=ORA_COLS)
        n = int(self.entities.accession.isin(accessions).sum())
        K = self.pathway_total.reindex(found.index).to_numpy()
        pvals = stats.hypergeom.sf(found.to_numpy() - 1, self.species_total, K, n)
        table = pd.DataFrame({
            "stId": found.index,
            "name": [self.names.get(s, s) for s in found.index],
            "FDR": bh_adjust(pvals),
            "entities_found": found.to_numpy(),
            "entities_tot": K,
            "reactions_found": np.nan,
            "reactions_tot": np.nan,
            "token": f"local-reactome-v{self.version}",
        })
        return table.sort_values(["FDR", "stId"]).reset_index(drop=True)[ORA_COLS]

    def run_ora_background(self, accessions, background) -> pd.DataFrame:
        """ORA of one accession list against a custom background of detected proteins.

        Every count is a number of distinct proteins (canonical accessions, isoforms merged),
        and only proteins with at least one Reactome annotation in this release take part, as
        in the whole-proteome test:

            N = background proteins annotated in Reactome
            n = query proteins annotated in Reactome
            K = background proteins annotated to the pathway
            k = query proteins annotated to the pathway
            p = P(X >= k), X ~ Hypergeometric(N, K, n)

        The pathways tested are those with k >= 1, as in run_ora, and the p-values are
        Benjamini-Hochberg corrected over them. The query must be a subset of the background;
        a query protein outside it raises ValueError. The output has the columns of run_ora,
        with entities_found = k and entities_tot = K (protein counts, not entity counts), and
        a token that records the release and N.
        """
        accessions, background = set(accessions), frozenset(background)
        outside = accessions - background
        if outside:
            raise ValueError(f"{len(outside)} query protein(s) are not in the background, "
                             f"e.g. {sorted(outside)[:5]}")
        annotated = set(self.entities.accession)
        query = accessions & annotated
        if not query:
            return pd.DataFrame(columns=ORA_COLS)
        if getattr(self, "_background_cache", (None,))[0] != background:
            universe = background & annotated
            self._background_cache = (background, len(universe), self.protein_counts(universe))
        _, N, K_all = self._background_cache
        found = self.protein_counts(query)
        K = K_all.reindex(found.index).to_numpy()
        pvals = stats.hypergeom.sf(found.to_numpy() - 1, N, K, len(query))
        table = pd.DataFrame({
            "stId": found.index,
            "name": [self.names.get(s, s) for s in found.index],
            "FDR": bh_adjust(pvals),
            "entities_found": found.to_numpy(),
            "entities_tot": K,
            "reactions_found": np.nan,
            "reactions_tot": np.nan,
            "token": f"local-reactome-v{self.version}-background-{N}",
        })
        return table.sort_values(["FDR", "stId"]).reset_index(drop=True)[ORA_COLS]

    def background_sizes(self, accessions) -> dict:
        """{stId: entities found} for a background list, as the service's entities.found."""
        return {k: int(v) for k, v in self._found(accessions).items()}

    def protein_counts(self, accessions) -> pd.Series:
        """Per pathway: number of distinct accessions (proteins, isoforms merged) annotated to it.

        Unlike entities_found, a protein with several annotated isoforms counts once. Only
        pathways with at least one annotated accession are returned.
        """
        hits = self.mapping[self.mapping.accession.isin(set(accessions))]
        return hits.groupby("stId").accession.nunique()


def matrix_proteins(path) -> list:
    """Distinct UniProt accessions of an input matrix (.pkl or .pkl.gz) whose index entries are
    'ACCESSION|position|residue|modification', i.e. every protein with a detected PTM event."""
    return sorted({name.split("|")[0] for name in pd.read_pickle(path).index})
