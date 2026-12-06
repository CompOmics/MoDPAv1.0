"""Build the Cytoscape session of Supplementary Data 4 for the final MoDPA network.

Writes SuppData4-Clustered-network-min-cosine-0.6-noffpe.cys for the network of model
wonderful_greider (grid 2026-11-27-noffpe2, trained without the projects with FFPE samples).

The session mirrors SuppData4-Clustered-network-min-score-0.6.cys of the first resubmission:
- one network with every node and edge of the cosine >= 0.6 network;
- one subnetwork per cluster with at least one enriched Reactome pathway, named Cluster_<N>,
  with a star (Cluster_<N>*) when the cluster is discussed in the manuscript;
- the visual style of the old session: nodes coloured by PTM type (column PTM_name), node label
  = PTM event name, edge width scaled to the association score (column Score, here cosine).

Cytoscape (3.10 or later) must be running with CyREST on port 1234. The script starts a NEW
session, which closes whatever is open in Cytoscape without saving it.

    python make_suppdata4_cytoscape.py [output .cys]

The enriched clusters are read from the detected-background ORA folder, so the subnetworks match
Figure 4b of the revised manuscript.
"""
import os
import sys
import time

import pandas as pd
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
# Network of model wonderful_greider, grid trained without the ten projects with FFPE samples.
MODEL = os.path.join(HERE, os.pardir, "2-VAE-code", "2026-11-27-noffpe2", "64d-REF",
                     "20261127-1955-s546501087-wonderful_greider")
EDGES = os.path.join(MODEL, "20261127-cosine-filtered-distances.csv")
NODES = os.path.join(MODEL, "20261127-cosine-Leiden-clusters.csv")
ORA_DIR = os.path.join(HERE, "2026-11-28-wonderful_greider-noffpe-Reactome-local-v97-detected-background")
# Clusters interpreted in the Results text (20261128-pathway-results-draft.md). The other enriched
# clusters (13, 16, 18, 19) draw about half or more of their detections from one project.
DISCUSSED = {2, 10, 12, 17, 21}
OUT = os.path.join(HERE, "SuppData4-Clustered-network-min-cosine-0.6-noffpe.cys")
NETWORK_NAME = "Cosine >= 0.6"
COLLECTION = "MoDPA wonderful_greider cosine network (no FFPE projects)"
STYLE = "MoDPA"

API = "http://127.0.0.1:1234/v1"

# Colours of the old session's style (PTM_name -> node fill colour).
PTM_COLOURS = {
    "Citrullination": "#99FFCC", "Phosphorylation": "#99FF00", "Ubiquitination": "#FF99FF",
    "Trimethylation": "#0000CC", "Carboxylation": "#FF00CC", "Dimethylation": "#3399FF",
    "Acetylation": "#FF6600", "Succinylation": "#FF3333", "Dehydration": "#66CC00",
    "Methylation": "#99CCFF", "HNE": "#FFCCFF",
}
# Unimod accession -> PTM_name, for cluster tables that carry only UniModID (names as in the
# notebook's composition tables; Unimod 7 is deamidation, here on arginine, i.e. citrullination).
UNIMOD_NAMES = {1: "Acetylation", 7: "Citrullination", 21: "Phosphorylation", 23: "Dehydration",
                34: "Methylation", 36: "Dimethylation", 37: "Trimethylation", 53: "HNE",
                64: "Succinylation", 299: "Carboxylation", 535: "Ubiquitination"}


def command(cmd: str, **args):
    """Run a Cytoscape command through CyREST and return its JSON data."""
    ns, name = cmd.split(" ", 1)
    r = requests.post(f"{API}/commands/{ns}/{name}", json=args, timeout=3600)
    r.raise_for_status()
    body = r.json()
    if body.get("errors"):
        raise RuntimeError(f"{cmd}: {body['errors']}")
    return body.get("data")


def _clean(row):
    return {k: (None if pd.isna(v) else v.item() if hasattr(v, "item") else v) for k, v in row.items()}


def cyjs(nodes: pd.DataFrame, edges: pd.DataFrame) -> dict:
    """Cytoscape.js JSON for the network. Integer columns are left out: CyREST would import
    them as Double, so add_integer_columns() adds them afterwards with the right type."""
    nodes = nodes.drop(columns=int_columns(nodes))
    edges = edges.drop(columns=int_columns(edges))
    node_list = [{"data": {"id": r["name"], **_clean(r)}} for r in nodes.to_dict("records")]
    edge_list = [{"data": {"source": r["nodeA"], "target": r["nodeB"], "interaction": "interacts with",
                           "name": f"{r['nodeA']} (interacts with) {r['nodeB']}", **_clean(r)}}
                 for r in edges.to_dict("records")]
    return {"data": {"name": NETWORK_NAME}, "elements": {"nodes": node_list, "edges": edge_list}}


def int_columns(table: pd.DataFrame) -> list:
    return [c for c in table.columns if pd.api.types.is_integer_dtype(table[c])]


def add_integer_columns(suid: int, table: str, frame: pd.DataFrame, key: str):
    """Create the integer columns of `frame` as Integer columns of a Cytoscape table and fill
    them, matching rows on the `name` column."""
    cols = int_columns(frame)
    base = f"{API}/networks/{suid}/tables/{table}"
    for c in cols:
        requests.post(f"{base}/columns", json={"name": c, "type": "Integer", "immutable": False},
                      timeout=60).raise_for_status()
    data = [{"name": n, **{c: int(v) for c, v in zip(cols, vals) if not pd.isna(v)}}
            for n, *vals in frame[[key] + cols].itertuples(index=False)]
    requests.put(base, json={"key": "name", "dataKey": "name", "data": data},
                 timeout=600).raise_for_status()


def style(score_min: float, score_max: float) -> dict:
    return {
        "title": STYLE,
        "defaults": [
            {"visualProperty": "NODE_FILL_COLOR", "value": "#89D0F5"},
            {"visualProperty": "NODE_SHAPE", "value": "ELLIPSE"},
            {"visualProperty": "NODE_WIDTH", "value": 100.0},
            {"visualProperty": "NODE_HEIGHT", "value": 35.0},
            {"visualProperty": "NODE_BORDER_WIDTH", "value": 0.0},
            {"visualProperty": "NODE_LABEL_FONT_SIZE", "value": 12},
            {"visualProperty": "EDGE_WIDTH", "value": 2.0},
            {"visualProperty": "EDGE_STROKE_UNSELECTED_PAINT", "value": "#848484"},
            {"visualProperty": "NETWORK_BACKGROUND_PAINT", "value": "#FFFFFF"},
        ],
        "mappings": [
            {"mappingType": "discrete", "mappingColumn": "PTM_name", "mappingColumnType": "String",
             "visualProperty": "NODE_FILL_COLOR",
             "map": [{"key": k, "value": v} for k, v in PTM_COLOURS.items()]},
            {"mappingType": "passthrough", "mappingColumn": "name", "mappingColumnType": "String",
             "visualProperty": "NODE_LABEL"},
            {"mappingType": "continuous", "mappingColumn": "Score", "mappingColumnType": "Double",
             "visualProperty": "EDGE_WIDTH",
             "points": [{"value": score_min, "lesser": "1.0", "equal": "1.0", "greater": "1.0"},
                        {"value": score_max, "lesser": "10.0", "equal": "10.0", "greater": "10.0"}]},
        ],
    }


def main():
    out = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else OUT
    nodes = pd.read_csv(NODES).rename(columns={"PTM": "PTM_name"})
    if "PTM_name" not in nodes:
        nodes["PTM_name"] = nodes.UniModID.map(UNIMOD_NAMES)
        assert nodes.PTM_name.notna().all(), "Unimod accession without a name in UNIMOD_NAMES"
    edges = pd.read_csv(EDGES)
    edges["position_gap"] = edges.position_gap.astype("Int64")   # empty for different-protein pairs
    assert set(edges.nodeA) | set(edges.nodeB) <= set(nodes.name), "edge endpoints missing from the node table"
    enriched = sorted(pd.read_csv(os.path.join(ORA_DIR, "enrichment-all-clusters.csv")).cluster.unique())
    print(f"{len(nodes)} nodes, {len(edges)} edges; enriched clusters: {enriched}")

    print("Cytoscape", requests.get(f"{API}/version", timeout=10).json()["cytoscapeVersion"])
    command("session new")

    r = requests.post(f"{API}/networks", params={"collection": COLLECTION, "format": "cyjs"},
                      json=cyjs(nodes, edges), timeout=3600)
    r.raise_for_status()
    suid = r.json()["networkSUID"]
    print("network SUID", suid)
    add_integer_columns(suid, "defaultnode", nodes, "name")
    add_integer_columns(suid, "defaultedge",
                        edges.assign(name=edges.nodeA + " (interacts with) " + edges.nodeB), "name")
    # cyjs import adds these as columns; nodeA, nodeB and name already hold the same information
    requests.delete(f"{API}/networks/{suid}/tables/defaultnode/columns/id", timeout=60)
    for c in ("source", "target"):
        requests.delete(f"{API}/networks/{suid}/tables/defaultedge/columns/{c}", timeout=60)

    requests.post(f"{API}/styles", json=style(float(edges.Score.min()), float(edges.Score.max())),
                  timeout=60).raise_for_status()
    # As in the old session: node width and height are set separately (100 x 35 ellipses).
    requests.put(f"{API}/styles/{STYLE}/dependencies",
                 json=[{"visualPropertyDependency": "nodeSizeLocked", "enabled": False}],
                 timeout=60).raise_for_status()

    t = time.time()
    command("layout force-directed", network=f"SUID:{suid}")
    command("vizmap apply", styles=STYLE)
    print(f"  full network laid out ({time.time() - t:.0f} s)")

    for c in enriched:
        name = f"Cluster_{c}{'*' if c in DISCUSSED else ''}"
        sub = command("network create", source=f"SUID:{suid}", nodeList=f"LeidenCluster:{c}",
                      excludeEdges=False, networkName=name)
        sub_suid = sub["network"] if isinstance(sub, dict) else sub
        command("layout force-directed", network=f"SUID:{sub_suid}")
        command("vizmap apply", styles=STYLE)
        n = requests.get(f"{API}/networks/{sub_suid}/nodes/count").json()["count"]
        e = requests.get(f"{API}/networks/{sub_suid}/edges/count").json()["count"]
        print(f"  {name}: {n} nodes, {e} edges")

    command("session save as", file=out, overwrite=True)
    print("Saved", out)


if __name__ == "__main__":
    main()
