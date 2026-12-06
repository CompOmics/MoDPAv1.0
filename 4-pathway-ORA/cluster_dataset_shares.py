"""Which projects (PXD datasets) supply the detections of each network cluster.

Answers Reviewer 2's question whether a few enrichment or affinity datasets dominate the clusters.
For every cluster tested in the pathway analysis (at least MIN_PROTEINS distinct proteins), it
counts, per project, how many detections of the cluster's PTM events the project's runs hold, and
reports:

- top_project, top_share: the project with the most detections, and its share;
- n50, n80: the number of projects needed to cover 50% and 80% of the detections;
- eff_projects: the effective number of projects (inverse Simpson index of the project shares);
- share_<class>: the share of the detections from each enrichment class of Supplementary Data 1
  (column Enrichment_broad_category: Non-enriched, Peptide-level enrichment, Protein-level
  enrichment, Other);
- null_top_share, p_top_share, null_eff_projects, p_eff_projects: the same statistics for N_NULL
  random sets of network PTM events with the cluster's size and the cluster's composition by
  modification type and detection-frequency tertile, and the one-sided empirical p-values
  (top share at least as large, effective number at most as large, add-one correction).

The null matters because detections are concentrated in a few large projects across the whole
network, so any set of events has a dominant project.

    python cluster_dataset_shares.py <Leiden clusters csv> <input matrix .pkl.gz> <ORA folder>

Writes <ORA folder>/cluster-dataset-shares.csv and <ORA folder>/cluster-top-projects.csv (the five
largest projects of each cluster with their shares and class).
"""
import pathlib
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
SUPPDATA1 = ROOT / "SuppData1-Reprocessed-projects-20261202.csv"
MIN_PROTEINS = 20      # as MIN_PROTEINS in the notebook
N_NULL = 1000
SEED = 42


def node_name(matrix_name: str) -> str:
    """'P04637|15|S|[21]Phospho' -> 'P04637|15|S|21', the node names of the network files."""
    acc, pos, res, mod = matrix_name.split("|")
    return f"{acc}|{pos}|{res}|{mod.split(']')[0].lstrip('[')}"


def concentration(counts: np.ndarray):
    """Top share, N50, N80 and inverse Simpson index of a vector of detections per project."""
    s = np.sort(counts)[::-1] / counts.sum()
    cs = np.cumsum(s)
    return s[0], int(np.searchsorted(cs, 0.5) + 1), int(np.searchsorted(cs, 0.8) + 1), 1 / (s ** 2).sum()


def main(clusters_csv, matrix_path, ora_dir):
    ora_dir = pathlib.Path(ora_dir)
    m = pd.read_pickle(matrix_path)
    m.index = [node_name(n) for n in m.index]
    project = m.columns.str.split("_").str[0]
    detected = m.notna()
    D = detected.T.groupby(project).sum().T            # events x projects, detections
    classes = pd.read_csv(SUPPDATA1).set_index("PXD").Enrichment_broad_category.reindex(D.columns)
    if classes.isna().any():
        sys.exit(f"projects without an enrichment class in SuppData1: {list(classes[classes.isna()].index)}")

    cl = pd.read_csv(clusters_csv).set_index("name")
    missing = set(cl.index) - set(D.index)
    if missing:
        sys.exit(f"{len(missing)} network events are not in the matrix, e.g. {sorted(missing)[:3]}")
    D = D.loc[cl.index]
    n_runs = detected.sum(axis=1).loc[cl.index]
    stratum = (cl.UniModID.astype(str) + "|"
               + pd.qcut(n_runs.rank(method="first"), 3, labels=["low", "mid", "high"]).astype(str))
    pools = {s: np.flatnonzero(stratum.to_numpy() == s) for s in stratum.unique()}
    Dv = D.to_numpy()
    class_cols = {c: (classes == c).to_numpy() for c in sorted(classes.unique())}
    rng = np.random.default_rng(SEED)

    rows, tops = [], []
    sizes = cl.groupby("LeidenCluster").UniAcc.nunique()
    for c in sizes[sizes >= MIN_PROTEINS].index:
        idx = np.flatnonzero(cl.LeidenCluster.to_numpy() == c)
        counts = Dv[idx].sum(axis=0)
        top, n50, n80, eff = concentration(counts)
        need = stratum.iloc[idx].value_counts()
        null = np.empty((N_NULL, 2))
        for k in range(N_NULL):
            draw = np.concatenate([rng.choice(pools[s], n, replace=False) for s, n in need.items()])
            t, _, _, e = concentration(Dv[draw].sum(axis=0))
            null[k] = t, e
        row = dict(cluster=c, n_events=len(idx), n_proteins=int(sizes[c]), n_detections=int(counts.sum()),
                   n_projects=int((counts > 0).sum()), top_project=D.columns[counts.argmax()],
                   top_class=classes.iloc[counts.argmax()], top_share=top, n50=n50, n80=n80,
                   eff_projects=eff,
                   null_top_share=null[:, 0].mean(), p_top_share=(1 + (null[:, 0] >= top).sum()) / (N_NULL + 1),
                   null_eff_projects=null[:, 1].mean(), p_eff_projects=(1 + (null[:, 1] <= eff).sum()) / (N_NULL + 1))
        for name, mask in class_cols.items():
            row[f"share_{name}"] = counts[mask].sum() / counts.sum()
        rows.append(row)
        order = np.argsort(counts)[::-1][:5]
        tops += [dict(cluster=c, rank=r + 1, project=D.columns[j], share=counts[j] / counts.sum(),
                      enrichment_class=classes.iloc[j]) for r, j in enumerate(order)]

    t = pd.DataFrame(rows)
    t.to_csv(ora_dir / "cluster-dataset-shares.csv", index=False)
    pd.DataFrame(tops).to_csv(ora_dir / "cluster-top-projects.csv", index=False)
    whole = concentration(Dv.sum(axis=0))
    print(f"whole network: top share {whole[0]:.2f}, N50 {whole[1]}, N80 {whole[2]}, effective projects {whole[3]:.1f}")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
