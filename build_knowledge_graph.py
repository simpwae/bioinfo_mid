"""
Step 4.1 — Build Knowledge Graph (NetworkX)
Loads nodes and edges into a MultiDiGraph, computes statistics, exports GraphML.
Output: output/toxicokg.graphml
"""

import pandas as pd
import networkx as nx
import json
import os

from config import BASE, OUT

print("=" * 60)
print("STEP 4.1 — Build Knowledge Graph (NetworkX MultiDiGraph)")
print("=" * 60)

nodes_df = pd.read_csv(os.path.join(OUT, "toxicokg_nodes.csv"), low_memory=False)
edges_df = pd.read_csv(os.path.join(OUT, "toxicokg_edges.csv"), low_memory=False)

print(f"Nodes loaded: {len(nodes_df):,}")
print(f"Edges loaded: {len(edges_df):,}")

# Build MultiDiGraph
G = nx.MultiDiGraph()

print("Adding nodes...")
node_records = []
for _, row in nodes_df.iterrows():
    node_id = str(row["node_id"])
    attrs = {
        "node_type": str(row.get("node_type", "")),
        "node_name": str(row.get("node_name", "")),
    }
    try:
        extra = json.loads(str(row.get("attributes_json", "{}")))
        for k, v in extra.items():
            attrs[k] = str(v)
    except (json.JSONDecodeError, TypeError):
        pass
    node_records.append((node_id, attrs))
G.add_nodes_from(node_records)
print(f"  Nodes in graph: {G.number_of_nodes():,}")

print("Adding edges...")
edge_records = list(zip(
    edges_df["source_id"].astype(str),
    edges_df["target_id"].astype(str),
    edges_df[["edge_type", "data_source", "confidence_score", "evidence_count"]].to_dict(orient="records")
))
G.add_edges_from(edge_records)
print(f"  Edges in graph: {G.number_of_edges():,}")

# ─── Summary Statistics ───────────────────────────────────────────────────────
print("\n" + "=" * 60)
print("GRAPH SUMMARY STATISTICS")
print("=" * 60)

print(f"Total nodes:  {G.number_of_nodes():,}")
print(f"Total edges:  {G.number_of_edges():,}")

# Node counts per type
node_type_counts = nodes_df["node_type"].value_counts()
print("\nNodes per type:")
for ntype, cnt in node_type_counts.items():
    print(f"  {ntype:<30} {cnt:>10,}")

# Edge counts per type
edge_type_counts = edges_df["edge_type"].value_counts()
print("\nEdges per type:")
for etype, cnt in edge_type_counts.items():
    print(f"  {etype:<40} {cnt:>10,}")

# ─── Export GraphML ───────────────────────────────────────────────────────────
print("\nExporting to GraphML...")
graphml_out = os.path.join(OUT, "toxicokg.graphml")
nx.write_graphml(G, graphml_out)
print(f"Saved → {graphml_out}")

# Also export a lightweight summary JSON
summary = {
    "total_nodes": G.number_of_nodes(),
    "total_edges": G.number_of_edges(),
    "node_types": node_type_counts.to_dict(),
    "edge_types": edge_type_counts.to_dict()
}
summary_out = os.path.join(OUT, "toxicokg_summary.json")
with open(summary_out, "w") as f:
    json.dump(summary, f, indent=2)
print(f"Saved summary → {summary_out}")
print("DONE.\n")
