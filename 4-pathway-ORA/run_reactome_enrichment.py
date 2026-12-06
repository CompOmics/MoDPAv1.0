"""Run the code cells of 20260901-reactome-enrichment.ipynb on a clustering, optionally with a pinned Reactome release.

Usage (from 4-pathway-ORA):

    python run_reactome_enrichment.py <nodes csv> <out dir> [Reactome release [input matrix]]

The 2026-11-08-*-Reactome-local-v97 folders were made with release 97, e.g.

    python run_reactome_enrichment.py \\
        ../2-VAE-code/2026-09-10-HumanOnly/128d-REF/20260910-2327-s1168567929-keen_raman/20261108-cosine-Leiden-clusters.csv \\
        2026-11-08-keen_raman-cosine-Reactome-local-v97 97

(It was followed by the background re-analysis of reactome_network_background_ora.py, removed on
2026-12-06).

The script makes these changes to the notebook code, all by text substitution, so the logic stays
the notebook's own:
- NODES_PATH and OUT_DIR are replaced by the command-line arguments;
- the line that writes the nodes table back over NODES_PATH is dropped, so the input file is
  left as build_modpa_network.py wrote it;
- cell 25 is skipped: its cluster list [12, 14, 24, ...] refers to the published partition;
- matplotlib uses the Agg backend, so plt.show() does nothing;
- with a third argument (e.g. 97), run_ora is replaced by reactome_local_ora.LocalReactome(97).run_ora
  (offline ORA on that release's flat files) and REACTOME_VERSION (pathway hierarchy) is set to the
  same release. Without it, the live Reactome Analysis Service is queried, i.e. the current release;
- with a fourth argument, an input matrix (.pkl or .pkl.gz), each cluster is tested against a
  background of the proteins detected in that matrix (every protein with at least one PTM event)
  instead of the whole Reactome proteome, with LocalReactome.run_ora_background. It needs the
  release argument. For example, the detected-protein background of the agitated_ramanujan network:

    python run_reactome_enrichment.py \\
        ../2-VAE-code/2026-11-17-CombinedFractions2/64d-REF/20261125-1032-s1595425048-agitated_ramanujan/20261123-cosine-Leiden-clusters.csv \\
        2026-11-26-agitated_ramanujan-Reactome-local-v97-detected-background 97 \\
        ../2-VAE-code/2026-11-17-CombinedFractions2/original.pkl.gz
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")

HERE = os.path.dirname(os.path.abspath(__file__))
NOTEBOOK = os.path.join(HERE, "20260901-reactome-enrichment.ipynb")
SKIP = {25}


def notebook_code(nodes_path: str, out_dir: str, release, background=None) -> str:
    nb = json.load(open(NOTEBOOK, encoding="utf-8"))
    code = []
    for i, cell in enumerate(nb["cells"]):
        if cell["cell_type"] != "code" or i in SKIP:
            continue
        src = "".join(cell["source"])
        if i == 3:
            lines = src.splitlines()
            lines = [f"NODES_PATH  = {nodes_path!r}" if l.startswith("NODES_PATH") else
                     f"OUT_DIR    = {out_dir!r}" if l.startswith("OUT_DIR") else l for l in lines]
            if release is not None:
                lines = [f"REACTOME_VERSION = {release}" if l.startswith("REACTOME_VERSION") else l
                         for l in lines]
            src = "\n".join(lines)
            assert repr(nodes_path) in src and repr(out_dir) in src
        if i == 7:
            assert "nodes.to_csv(NODES_PATH, index=False)" in src
            src = src.replace("nodes.to_csv(NODES_PATH, index=False)", "")
        if i == 15 and release is not None:
            assert "def run_ora(" in src
            src += ("\n\nfrom reactome_local_ora import LocalReactome\n"
                    f"_local = LocalReactome({release})\n"
                    "run_ora = lambda accessions: _local.run_ora(accessions)\n")
            if background is not None:
                src += ("from reactome_local_ora import matrix_proteins\n"
                        f"BACKGROUND = matrix_proteins({background!r})\n"
                        "print(f'ORA background: {len(BACKGROUND)} detected proteins')\n"
                        "run_ora = lambda accessions: _local.run_ora(accessions, background=BACKGROUND)\n")
        code.append(f"# --- notebook cell {i} ---\n{src}")
    return "\n\n".join(code)


def main():
    if len(sys.argv) not in (3, 4, 5):
        sys.exit(__doc__)
    nodes_path, out_dir = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    release = int(sys.argv[3]) if len(sys.argv) >= 4 else None
    background = os.path.abspath(sys.argv[4]) if len(sys.argv) == 5 else None
    os.chdir(HERE)  # the notebook's relative paths (hierarchy CSV, OUT_DIR) are relative to 4-pathway-ORA
    sys.path.insert(0, HERE)
    exec(compile(notebook_code(nodes_path, out_dir, release, background), "reactome-enrichment-notebook", "exec"),
         {"__name__": "__main__"})
    print("\nDone:", out_dir)


if __name__ == "__main__":
    main()
