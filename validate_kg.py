"""
Step 6.1 — Validate the ToxicoKG
Seven validation checks with printed pass/fail + counts.
"""

import pandas as pd
import json
import os
from collections import Counter

from config import BASE, OUT

print("=" * 60)
print("STEP 6.1 — ToxicoKG Validation")
print("=" * 60)

nodes_df = pd.read_csv(os.path.join(OUT, "toxicokg_nodes.csv"), low_memory=False)
edges_df = pd.read_csv(os.path.join(OUT, "toxicokg_edges.csv"), low_memory=False)

node_id_to_type = dict(zip(nodes_df["node_id"].astype(str), nodes_df["node_type"].astype(str)))
node_id_to_name = dict(zip(nodes_df["node_id"].astype(str), nodes_df["node_name"].astype(str)))
valid_node_ids = set(node_id_to_type.keys())

RESULTS = []

# ─── Check 1: Schema Validation ──────────────────────────────────────────────
print("\n[1] Schema Validation")
print("    Checking all edge (source_type, edge_type, target_type) triples are allowed...")

ALLOWED_TRIPLES = {
    ("Chemical", "chemical_associated_with_disease", "Disease"),
    ("Chemical", "chemical_interacts_with_gene",     "Gene"),
    ("Chemical", "chemical_causes_side_effect",      "SideEffect"),
    ("Protein",  "protein_interacts_with_protein",   "Protein"),
    ("Gene",     "gene_associated_with_disease",     "Disease"),
    ("Gene",     "gene_encodes_protein",             "Protein"),
    ("Protein",  "protein_has_biological_process",   "BiologicalProcess"),
    ("Protein",  "protein_has_molecular_function",   "MolecularFunction"),
    ("Protein",  "protein_located_in_component",     "CellularComponent"),
    ("Protein",  "protein_participates_in_pathway",  "Pathway"),
    ("Chemical", "chemical_is_a",                    "Chemical"),
    ("BiologicalProcess",  "go_term_is_a",  "BiologicalProcess"),
    ("MolecularFunction",  "go_term_is_a",  "MolecularFunction"),
    ("CellularComponent",  "go_term_is_a",  "CellularComponent"),
    ("BiologicalProcess",  "go_term_part_of", "BiologicalProcess"),
    ("MolecularFunction",  "go_term_part_of", "MolecularFunction"),
    ("CellularComponent",  "go_term_part_of", "CellularComponent"),
}

src_type_col = edges_df["source_id"].astype(str).map(node_id_to_type).fillna("UNKNOWN")
tgt_type_col = edges_df["target_id"].astype(str).map(node_id_to_type).fillna("UNKNOWN")
triples_series = list(zip(src_type_col, edges_df["edge_type"].astype(str), tgt_type_col))
bad_mask = [t not in ALLOWED_TRIPLES for t in triples_series]
violations = sum(bad_mask)
violation_samples = [t for t, b in zip(triples_series, bad_mask) if b][:5]

if violations == 0:
    print(f"    PASS — All {len(edges_df):,} edges conform to allowed schema triples")
    RESULTS.append(("Schema Validation", "PASS", f"All {len(edges_df):,} edges valid"))
else:
    print(f"    WARN — {violations:,} edges have unrecognized schema triples")
    print(f"    Sample violations: {violation_samples}")
    RESULTS.append(("Schema Validation", "WARN", f"{violations:,} schema violations"))

# ─── Check 2: Referential Integrity ──────────────────────────────────────────
print("\n[2] Referential Integrity")
print("    Checking all edge endpoints exist as nodes...")

missing_src = edges_df[~edges_df["source_id"].astype(str).isin(valid_node_ids)]
missing_tgt = edges_df[~edges_df["target_id"].astype(str).isin(valid_node_ids)]

print(f"    Edges with missing source: {len(missing_src):,}")
print(f"    Edges with missing target: {len(missing_tgt):,}")

if len(missing_src) == 0 and len(missing_tgt) == 0:
    print(f"    PASS — 100% referential integrity")
    RESULTS.append(("Referential Integrity", "PASS", "100% endpoints valid"))
else:
    print(f"    FAIL — {len(missing_src) + len(missing_tgt):,} orphan edge endpoints")
    RESULTS.append(("Referential Integrity", "FAIL",
                    f"{len(missing_src):,} missing src, {len(missing_tgt):,} missing tgt"))

# ─── Check 3: Cross-Reference Spot Check ─────────────────────────────────────
print("\n[3] Cross-Reference Spot Check")
print("    Sampling 50 gene nodes — verifying gene symbols appear in UniProt lookup...")

gene_lookup = pd.read_csv(os.path.join(OUT, "uniprot_gene_lookup.csv"), low_memory=False)
uniprot_syms = set(gene_lookup["gene_symbol"].str.upper())

gene_nodes = nodes_df[nodes_df["node_type"] == "Gene"].head(50)
matched = sum(1 for _, r in gene_nodes.iterrows()
              if str(r["node_name"]).upper() in uniprot_syms)
pct = 100 * matched / len(gene_nodes) if len(gene_nodes) > 0 else 0
print(f"    Matched {matched}/{len(gene_nodes)} sample genes in UniProt ({pct:.1f}%)")
status = "PASS" if pct >= 50 else "WARN"
print(f"    {status}")
RESULTS.append(("Gene Symbol Cross-Ref", status, f"{pct:.1f}% of sample in UniProt"))

# ─── Check 4: Connected Component Analysis ───────────────────────────────────
print("\n[4] Connected Component Analysis")

# Build undirected adjacency for component analysis (lightweight, no full graph load)
from collections import defaultdict
adj = defaultdict(set)
for s, t in zip(edges_df["source_id"].astype(str), edges_df["target_id"].astype(str)):
    adj[s].add(t)
    adj[t].add(s)

# BFS for components
visited = set()
components = []
for node in valid_node_ids:
    if node in visited:
        continue
    comp = set()
    queue = [node]
    while queue:
        n = queue.pop()
        if n in visited:
            continue
        visited.add(n)
        comp.add(n)
        for nb in adj.get(n, []):
            if nb not in visited:
                queue.append(nb)
    components.append(comp)

largest = max(len(c) for c in components)
total = len(valid_node_ids)
pct_largest = 100 * largest / total if total > 0 else 0
print(f"    Total connected components: {len(components):,}")
print(f"    Largest component:          {largest:,} nodes ({pct_largest:.1f}% of all nodes)")
status = "PASS" if pct_largest >= 10 else "INFO"
print(f"    {status}")
RESULTS.append(("Connected Components", status,
                f"{len(components):,} components; largest={pct_largest:.1f}%"))

# ─── Check 5: Degree Distribution ────────────────────────────────────────────
print("\n[5] Degree Distribution (scale-free check)")

deg = Counter()
for node_id in edges_df["source_id"].astype(str):
    deg[node_id] += 1
for node_id in edges_df["target_id"].astype(str):
    deg[node_id] += 1

degrees = list(deg.values())
if degrees:
    import math
    deg_counts = Counter(degrees)
    # Log-log linear regression (power law check)
    xs = [math.log10(k) for k in deg_counts if k > 0]
    ys = [math.log10(v) for v in deg_counts.values() if v > 0]
    if len(xs) >= 2:
        n = len(xs)
        mean_x = sum(xs) / n
        mean_y = sum(ys) / n
        ss_xy = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
        ss_xx = sum((x - mean_x) ** 2 for x in xs)
        slope = ss_xy / ss_xx if ss_xx != 0 else 0
        ss_res = sum((y - (mean_y + slope * (x - mean_x))) ** 2 for x, y in zip(xs, ys))
        ss_tot = sum((y - mean_y) ** 2 for y in ys)
        r2 = 1 - ss_res / ss_tot if ss_tot != 0 else 0
        print(f"    Power-law slope (γ):  {-slope:.2f}  (expected 2-3 for scale-free)")
        print(f"    R² of log-log fit:    {r2:.4f}  (>0.8 suggests scale-free)")
        status = "PASS" if r2 > 0.7 else "WARN"
        print(f"    {status}")
        RESULTS.append(("Degree Distribution", status,
                        f"γ={-slope:.2f}, R²={r2:.4f}"))
    else:
        print("    Insufficient data for power-law fit")
        RESULTS.append(("Degree Distribution", "INFO", "Insufficient data"))

# ─── Check 6: Known Relationship Verification ────────────────────────────────
print("\n[6] Known Relationship Spot Checks")

# Check known pairs
known_checks = [
    ("Acetaminophen", "chemical_associated_with_disease", "liver"),
    ("Aspirin",       "chemical_associated_with_disease", "pain"),
    ("Aspirin",       "chemical_interacts_with_gene",     "PTGS"),
]

passed_known = 0
for chem_name, etype, partial_target in known_checks:
    chem_nodes = nodes_df[nodes_df["node_name"].str.contains(chem_name, case=False, na=False)]
    if len(chem_nodes) == 0:
        print(f"    [{chem_name}] not found in node table")
        continue
    chem_id = chem_nodes.iloc[0]["node_id"]
    chem_edges = edges_df[
        (edges_df["source_id"] == chem_id) & (edges_df["edge_type"] == etype)
    ]
    if len(chem_edges) > 0:
        # Check if any target name contains partial_target
        target_names = [node_id_to_name.get(str(t), "") for t in chem_edges["target_id"]]
        found = any(partial_target.lower() in n.lower() for n in target_names)
        if found:
            print(f"    PASS: {chem_name} --{etype}--> *{partial_target}* found")
            passed_known += 1
        else:
            print(f"    WARN: {chem_name} --{etype}--> edges exist but no target matching '{partial_target}'")
    else:
        print(f"    WARN: {chem_name} --{etype}--> no edges found")

RESULTS.append(("Known Relationship Check", "PASS" if passed_known > 0 else "WARN",
                f"{passed_known}/{len(known_checks)} known pairs verified"))

# ─── Check 7: Duplicate Detection ────────────────────────────────────────────
print("\n[7] Duplicate Detection")
dup_edges = edges_df[edges_df.duplicated(subset=["source_id", "target_id", "edge_type"], keep=False)]
dup_nodes = nodes_df[nodes_df.duplicated(subset=["node_id"], keep=False)]

if len(dup_edges) == 0 and len(dup_nodes) == 0:
    print("    PASS — No duplicate nodes or edges")
    RESULTS.append(("Duplicate Detection", "PASS", "No duplicates"))
else:
    print(f"    Duplicate edge triples: {len(dup_edges):,}")
    print(f"    Duplicate node IDs:     {len(dup_nodes):,}")
    RESULTS.append(("Duplicate Detection", "WARN",
                    f"{len(dup_edges):,} dup edges, {len(dup_nodes):,} dup nodes"))

# ─── Final Report ─────────────────────────────────────────────────────────────
print("\n" + "=" * 60)
print("VALIDATION SUMMARY REPORT")
print("=" * 60)
print(f"{'Check':<35} {'Status':<8} {'Detail'}")
print("-" * 70)
for name, status, detail in RESULTS:
    print(f"{name:<35} {status:<8} {detail}")
print("=" * 60)

fatal = sum(1 for _, s, _ in RESULTS if s == "FAIL")
warns = sum(1 for _, s, _ in RESULTS if s == "WARN")
passes = sum(1 for _, s, _ in RESULTS if s == "PASS")
print(f"PASS: {passes}  WARN: {warns}  FAIL: {fatal}")

if fatal == 0:
    print("\nKnowledge graph passed all critical validation checks.")
else:
    print(f"\nWARNING: {fatal} critical check(s) FAILED — review above.")

# Save report
report_out = os.path.join(OUT, "validation_report.txt")
with open(report_out, "w", encoding="utf-8") as f:
    f.write("ToxicoKG Validation Report\n")
    f.write("=" * 60 + "\n")
    f.write(f"Total nodes: {len(nodes_df):,}\n")
    f.write(f"Total edges: {len(edges_df):,}\n\n")
    f.write(f"{'Check':<35} {'Status':<8} {'Detail'}\n")
    f.write("-" * 70 + "\n")
    for name, status, detail in RESULTS:
        f.write(f"{name:<35} {status:<8} {detail}\n")
    f.write(f"\nPASS: {passes}  WARN: {warns}  FAIL: {fatal}\n")
print(f"\nReport saved → {report_out}")
print("DONE.\n")
