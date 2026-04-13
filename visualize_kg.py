"""
Step 5.1 — Visualize the ToxicoKG
Produces 7 outputs saved to output/:
  1. schema_diagram.png
  2. subgraph_acetaminophen.png
  3. degree_distribution.png
  4. node_type_distribution.png
  5. edge_type_distribution.png
  6. interactive_kg.html (pyvis, capped at 500 nodes)
  7. chemical_disease_heatmap.png
"""

import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")  # non-interactive backend
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import json
import os
import shutil

from config import BASE, OUT

print("=" * 60)
print("STEP 5.1 — ToxicoKG Visualization")
print("=" * 60)

# Load data
nodes_df = pd.read_csv(os.path.join(OUT, "toxicokg_nodes.csv"), low_memory=False)
edges_df = pd.read_csv(os.path.join(OUT, "toxicokg_edges.csv"), low_memory=False)

# Node type color palette
TYPE_COLORS = {
    "Chemical":           "#E74C3C",
    "Gene":               "#2ECC71",
    "Protein":            "#3498DB",
    "Disease":            "#9B59B6",
    "SideEffect":         "#F39C12",
    "BiologicalProcess":  "#1ABC9C",
    "MolecularFunction":  "#16A085",
    "CellularComponent":  "#27AE60",
    "Pathway":            "#E67E22",
}
DEFAULT_COLOR = "#95A5A6"

def node_color(ntype):
    return TYPE_COLORS.get(ntype, DEFAULT_COLOR)

# ─── 1. Schema Diagram ───────────────────────────────────────────────────────
print("[1] Schema diagram...")
fig, ax = plt.subplots(figsize=(14, 10))
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")
ax.set_title("ToxicoKG Schema — Node Types and Edge Types", fontsize=14, fontweight="bold", pad=20)

# Position node types in a circle
import math
ntypes = list(TYPE_COLORS.keys())
n = len(ntypes)
cx, cy, r = 5, 5, 3.5
positions = {}
for i, nt in enumerate(ntypes):
    angle = 2 * math.pi * i / n - math.pi / 2
    x = cx + r * math.cos(angle)
    y = cy + r * math.sin(angle)
    positions[nt] = (x, y)
    circle = plt.Circle((x, y), 0.45, color=TYPE_COLORS[nt], zorder=3)
    ax.add_patch(circle)
    ax.text(x, y, nt.replace("Biological", "Bio.\n").replace("Molecular", "Mol.\n").replace("Cellular", "Cell.\n"),
            ha="center", va="center", fontsize=7, fontweight="bold", color="white", zorder=4)

# Draw schema edges (simplified — show key edge types)
SCHEMA_EDGES = [
    ("Chemical", "Disease",          "assoc."),
    ("Chemical", "Gene",             "interacts"),
    ("Chemical", "SideEffect",       "causes"),
    ("Protein", "Protein",           "PPI"),
    ("Gene", "Disease",              "assoc."),
    ("Gene", "Protein",              "encodes"),
    ("Protein", "BiologicalProcess", "has BP"),
    ("Protein", "MolecularFunction", "has MF"),
    ("Protein", "CellularComponent", "located"),
    ("Protein", "Pathway",           "in pathway"),
    ("Chemical", "Chemical",         "is_a"),
]
for (src, tgt, label) in SCHEMA_EDGES:
    if src not in positions or tgt not in positions:
        continue
    x0, y0 = positions[src]
    x1, y1 = positions[tgt]
    if src == tgt:
        # Self-loop
        ax.annotate("", xy=(x0 + 0.3, y0 + 0.3), xytext=(x0 - 0.3, y0 + 0.3),
                    arrowprops=dict(arrowstyle="-|>", color="#555", lw=0.8,
                                   connectionstyle="arc3,rad=0.8"))
    else:
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", color="#555", lw=0.8,
                                   connectionstyle="arc3,rad=0.1"))
    mx, my = (x0 + x1) / 2, (y0 + y1) / 2
    ax.text(mx, my, label, fontsize=6, color="#333", ha="center",
            bbox=dict(boxstyle="round,pad=0.1", fc="white", alpha=0.7))

plt.tight_layout()
schema_out = os.path.join(OUT, "schema_diagram.png")
plt.savefig(schema_out, dpi=150, bbox_inches="tight")
plt.close()
print(f"  Saved → {schema_out}")

# ─── 2. Subgraph around Acetaminophen ────────────────────────────────────────
print("[2] Acetaminophen subgraph...")
# Find Acetaminophen node (Paracetamol / Acetaminophen)
acet_candidates = nodes_df[nodes_df["node_name"].str.contains(
    "Acetaminophen|Paracetamol|APAP", case=False, na=False)]

G_sub_edges = []
center_node = None
if len(acet_candidates) > 0:
    center_node = acet_candidates.iloc[0]["node_id"]
    # 1-hop neighbors
    src_edges = edges_df[edges_df["source_id"] == center_node]
    tgt_edges = edges_df[edges_df["target_id"] == center_node]
    neighbor_ids = set(src_edges["target_id"]) | set(tgt_edges["source_id"])
    # Limit to 50 neighbors for readability
    neighbor_ids = set(list(neighbor_ids)[:50])
    neighbor_ids.add(center_node)
    G_sub_edges = pd.concat([
        src_edges[src_edges["target_id"].isin(neighbor_ids)],
        tgt_edges[tgt_edges["source_id"].isin(neighbor_ids)]
    ], ignore_index=True)

if center_node and len(G_sub_edges) > 0:
    SG = nx.DiGraph()
    sub_node_types = dict(zip(nodes_df["node_id"], nodes_df["node_type"]))
    sub_node_names = dict(zip(nodes_df["node_id"], nodes_df["node_name"]))

    for nid in neighbor_ids:
        SG.add_node(nid,
                    node_type=sub_node_types.get(nid, ""),
                    node_name=sub_node_names.get(nid, nid))

    for _, row in G_sub_edges.iterrows():
        SG.add_edge(row["source_id"], row["target_id"], edge_type=row["edge_type"])

    fig, ax = plt.subplots(figsize=(14, 10))
    pos = nx.spring_layout(SG, seed=42, k=2)
    node_colors = [node_color(SG.nodes[n].get("node_type", "")) for n in SG.nodes]
    # Center node larger
    node_sizes = [800 if n == center_node else 200 for n in SG.nodes]
    node_labels = {n: SG.nodes[n].get("node_name", n)[:20] for n in SG.nodes}
    nx.draw_networkx_nodes(SG, pos, node_color=node_colors, node_size=node_sizes, ax=ax, alpha=0.9)
    nx.draw_networkx_edges(SG, pos, ax=ax, alpha=0.5, arrows=True, arrowsize=10)
    nx.draw_networkx_labels(SG, pos, labels=node_labels, font_size=6, ax=ax)
    # Legend
    patches = [mpatches.Patch(color=c, label=t) for t, c in TYPE_COLORS.items()]
    ax.legend(handles=patches, loc="upper left", fontsize=7, ncol=2)
    ax.set_title(f"ToxicoKG Subgraph: {sub_node_names.get(center_node, 'Acetaminophen')} neighborhood "
                 f"({SG.number_of_nodes()} nodes, {SG.number_of_edges()} edges)", fontsize=12)
    ax.axis("off")
    plt.tight_layout()
    sub_out = os.path.join(OUT, "subgraph_acetaminophen.png")
    plt.savefig(sub_out, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved → {sub_out}")
else:
    print("  Acetaminophen node not found — skipping subgraph")

# ─── 3. Degree Distribution ──────────────────────────────────────────────────
print("[3] Degree distribution...")
# Compute degree from edge table (combined in+out degree)
from collections import Counter
deg = Counter()
for src, tgt in zip(edges_df["source_id"], edges_df["target_id"]):
    deg[src] += 1
    deg[tgt] += 1

degrees = list(deg.values())
if degrees:
    deg_counts = Counter(degrees)
    xs = sorted(deg_counts.keys())
    ys = [deg_counts[x] for x in xs]

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(xs, ys, s=10, alpha=0.7, color="#2C3E50")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Degree (log)", fontsize=12)
    ax.set_ylabel("Count (log)", fontsize=12)
    ax.set_title("ToxicoKG Degree Distribution (log-log)", fontsize=13)
    ax.grid(True, which="both", ls="--", alpha=0.3)
    plt.tight_layout()
    deg_out = os.path.join(OUT, "degree_distribution.png")
    plt.savefig(deg_out, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved → {deg_out}")

# ─── 4. Node Type Distribution ───────────────────────────────────────────────
print("[4] Node type distribution...")
nt_counts = nodes_df["node_type"].value_counts()
fig, ax = plt.subplots(figsize=(10, 6))
colors = [node_color(t) for t in nt_counts.index]
ax.bar(nt_counts.index, nt_counts.values, color=colors, edgecolor="white")
ax.set_xlabel("Node Type", fontsize=12)
ax.set_ylabel("Count", fontsize=12)
ax.set_title("ToxicoKG — Node Count by Type", fontsize=13)
plt.xticks(rotation=30, ha="right")
for i, (idx, v) in enumerate(nt_counts.items()):
    ax.text(i, v + 50, f"{v:,}", ha="center", va="bottom", fontsize=8)
plt.tight_layout()
nt_out = os.path.join(OUT, "node_type_distribution.png")
plt.savefig(nt_out, dpi=150, bbox_inches="tight")
plt.close()
print(f"  Saved → {nt_out}")

# ─── 5. Edge Type Distribution ───────────────────────────────────────────────
print("[5] Edge type distribution...")
et_counts = edges_df["edge_type"].value_counts()
fig, ax = plt.subplots(figsize=(12, 6))
ax.barh(et_counts.index[::-1], et_counts.values[::-1], color="#3498DB", edgecolor="white")
ax.set_xlabel("Count", fontsize=12)
ax.set_title("ToxicoKG — Edge Count by Type", fontsize=13)
for i, v in enumerate(et_counts.values[::-1]):
    ax.text(v + 10, i, f"{v:,}", va="center", fontsize=8)
plt.tight_layout()
et_out = os.path.join(OUT, "edge_type_distribution.png")
plt.savefig(et_out, dpi=150, bbox_inches="tight")
plt.close()
print(f"  Saved → {et_out}")

# ─── 6. Interactive PyVis HTML ────────────────────────────────────────────────
print("[6] Interactive pyvis graph (capped at 500 nodes)...")
try:
    from pyvis.network import Network

    # Sample 500 nodes evenly across types
    sample_nodes = []
    per_type = max(1, 500 // len(TYPE_COLORS))
    for ntype in TYPE_COLORS:
        subset = nodes_df[nodes_df["node_type"] == ntype].head(per_type)
        sample_nodes.append(subset)
    sample_df = pd.concat(sample_nodes, ignore_index=True).head(500)
    sample_ids = set(sample_df["node_id"])

    sample_edges = edges_df[
        edges_df["source_id"].isin(sample_ids) & edges_df["target_id"].isin(sample_ids)
    ].head(2000)

    net = Network(height="750px", width="100%", directed=True,
                  bgcolor="#1a1a2e", font_color="white")
    net.set_options("""
    {
      "physics": {
        "forceAtlas2Based": {"gravitationalConstant": -50, "springLength": 100},
        "minVelocity": 0.75,
        "solver": "forceAtlas2Based"
      },
      "edges": {"smooth": {"type": "continuous"}}
    }
    """)

    type_id_map = dict(zip(nodes_df["node_id"], nodes_df["node_type"]))
    name_id_map = dict(zip(nodes_df["node_id"], nodes_df["node_name"]))

    for nid in sample_ids:
        ntype = type_id_map.get(nid, "")
        color = node_color(ntype)
        label = str(name_id_map.get(nid, nid))[:30]
        net.add_node(nid, label=label, color=color, title=f"{ntype}: {label}", size=15)

    for _, row in sample_edges.iterrows():
        net.add_edge(str(row["source_id"]), str(row["target_id"]),
                     title=row["edge_type"], color="#aaaaaa")

    html_out = os.path.join(OUT, "interactive_kg.html")
    net.write_html(html_out)
    print(f"  Saved → {html_out}")
    # Copy the lib/ assets into output/ so the HTML's relative paths resolve
    lib_src = os.path.join(BASE, "lib")
    lib_dst = os.path.join(OUT, "lib")
    if os.path.isdir(lib_src) and not os.path.isdir(lib_dst):
        shutil.copytree(lib_src, lib_dst)
        print(f"  Copied lib/ → {lib_dst}")
except Exception as e:
    print(f"  PyVis error: {e} — skipping interactive graph")

# ─── 7. Chemical-Disease Heatmap ─────────────────────────────────────────────
print("[7] Chemical-Disease heatmap...")
ctd_cd = pd.read_csv(os.path.join(OUT, "extracted_ctd_chem_disease.csv"), low_memory=False)

if len(ctd_cd) > 0:
    # Top 20 chemicals by association count
    top_chems = ctd_cd["ChemicalName"].value_counts().head(20).index.tolist()
    top_diss = ctd_cd["DiseaseName"].value_counts().head(20).index.tolist()

    matrix = (
        ctd_cd[ctd_cd["ChemicalName"].isin(top_chems) & ctd_cd["DiseaseName"].isin(top_diss)]
        .groupby(["ChemicalName", "DiseaseName"])
        .size()
        .unstack(fill_value=0)
    )

    if matrix.shape[0] > 0 and matrix.shape[1] > 0:
        import seaborn as sns
        fig, ax = plt.subplots(figsize=(16, 10))
        sns.heatmap(matrix, ax=ax, cmap="YlOrRd",
                    linewidths=0.3, linecolor="white",
                    cbar_kws={"label": "Association Count"})
        ax.set_title("ToxicoKG — Chemical-Disease Association Density\n(Top 20 Chemicals × Top 20 Diseases)",
                     fontsize=13)
        ax.set_xlabel("Disease", fontsize=10)
        ax.set_ylabel("Chemical", fontsize=10)
        plt.xticks(rotation=45, ha="right", fontsize=7)
        plt.yticks(fontsize=7)
        plt.tight_layout()
        heat_out = os.path.join(OUT, "chemical_disease_heatmap.png")
        plt.savefig(heat_out, dpi=150, bbox_inches="tight")
        plt.close()
        print(f"  Saved → {heat_out}")
    else:
        print("  Not enough data for heatmap — skipping")
else:
    print("  CTD chemical-disease data empty — skipping heatmap")

print("\nAll visualizations complete.")
print("DONE.\n")
