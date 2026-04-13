"""
Step 3.3 — Build Unified Edge Table
Constructs all 13 edge types, deduplicates, validates endpoints against node table.
Output: output/toxicokg_edges.csv
Schema: source_id, target_id, edge_type, data_source, confidence_score, evidence_count
"""

import pandas as pd
import os

from config import BASE, OUT

print("=" * 60)
print("STEP 3.3 — Build Edge Table")
print("=" * 60)

# Load node set for referential integrity check
nodes_df = pd.read_csv(os.path.join(OUT, "toxicokg_nodes.csv"), low_memory=False)
valid_node_ids = set(nodes_df["node_id"].astype(str))
print(f"Valid node IDs loaded: {len(valid_node_ids):,}")

frames = []

# ─── Edge 1: chemical_associated_with_disease (CTD) ────────────────────────
print("\n[1] chemical_associated_with_disease (CTD)")
ctd_cd = pd.read_csv(os.path.join(OUT, "extracted_ctd_chem_disease.csv"),
                     usecols=["ChemicalID", "DiseaseID", "DirectEvidence", "InferenceScore"],
                     low_memory=False)
ctd_cd = ctd_cd.dropna(subset=["ChemicalID", "DiseaseID"])
ctd_cd["source_id"] = "Chemical:MESH:" + ctd_cd["ChemicalID"].astype(str).str.strip()
ctd_cd["target_id"] = "Disease:" + ctd_cd["DiseaseID"].astype(str).str.strip()
ctd_cd["confidence_score"] = pd.to_numeric(ctd_cd["InferenceScore"], errors="coerce").fillna(1.0)
ctd_cd["edge_type"] = "chemical_associated_with_disease"
ctd_cd["data_source"] = "CTD"
ctd_cd["evidence_count"] = 1
frames.append(ctd_cd[["source_id", "target_id", "edge_type", "data_source", "confidence_score", "evidence_count"]])
print(f"  Edges: {len(ctd_cd):,}")

# ─── Edge 2: chemical_interacts_with_gene (CTD) ─────────────────────────────
print("[2] chemical_interacts_with_gene (CTD)")
ctd_cg = pd.read_csv(os.path.join(OUT, "extracted_ctd_chem_gene.csv"),
                     usecols=["ChemicalID", "GeneSymbol"], low_memory=False)
ctd_cg = ctd_cg.dropna(subset=["ChemicalID", "GeneSymbol"])
ctd_cg["source_id"] = "Chemical:MESH:" + ctd_cg["ChemicalID"].astype(str).str.strip()
ctd_cg["target_id"] = "Gene:" + ctd_cg["GeneSymbol"].astype(str).str.strip().str.upper()
ctd_cg["edge_type"] = "chemical_interacts_with_gene"
ctd_cg["data_source"] = "CTD"
ctd_cg["confidence_score"] = 1.0
ctd_cg["evidence_count"] = 1
frames.append(ctd_cg[["source_id", "target_id", "edge_type", "data_source", "confidence_score", "evidence_count"]])
print(f"  Edges: {len(ctd_cg):,}")

# ─── Edge 3: chemical_causes_side_effect (SIDER) ────────────────────────────
print("[3] chemical_causes_side_effect (SIDER)")
sider = pd.read_csv(os.path.join(OUT, "extracted_sider.csv"), low_memory=False)
sider["stereo_compound_id"] = sider["stereo_compound_id"].fillna("").astype(str).str.strip()
sider["flat_compound_id"] = sider["flat_compound_id"].fillna("").astype(str).str.strip()
sider["stitch_id"] = sider["stereo_compound_id"].where(
    sider["stereo_compound_id"] != "", sider["flat_compound_id"]
)
sider = sider[sider["stitch_id"] != ""].dropna(subset=["umls_id_meddra"])
sider["umls_id_meddra"] = sider["umls_id_meddra"].astype(str).str.strip()
sider = sider[sider["umls_id_meddra"] != ""]
sider["source_id"] = "Chemical:STITCH:" + sider["stitch_id"]
sider["target_id"] = "SideEffect:" + sider["umls_id_meddra"]
sider["edge_type"] = "chemical_causes_side_effect"
sider["data_source"] = "SIDER"
sider["confidence_score"] = 1.0
sider["evidence_count"] = 1
frames.append(sider[["source_id", "target_id", "edge_type", "data_source", "confidence_score", "evidence_count"]])
print(f"  Edges: {len(sider):,}")

# ─── Edge 4: protein_interacts_with_protein (STRING) ────────────────────────
print("[4] protein_interacts_with_protein (STRING)")
string_ppi = pd.read_csv(os.path.join(OUT, "extracted_string_ppi.csv"),
                         usecols=["protein1_clean", "protein2_clean", "combined_score"],
                         low_memory=False)
string_ppi = string_ppi.dropna(subset=["protein1_clean", "protein2_clean"])
string_ppi["source_id"] = "Protein:ENSP:" + string_ppi["protein1_clean"].astype(str).str.strip()
string_ppi["target_id"] = "Protein:ENSP:" + string_ppi["protein2_clean"].astype(str).str.strip()
string_ppi["confidence_score"] = pd.to_numeric(string_ppi["combined_score"], errors="coerce").fillna(700) / 1000.0
string_ppi["edge_type"] = "protein_interacts_with_protein"
string_ppi["data_source"] = "STRING"
string_ppi["evidence_count"] = 1
frames.append(string_ppi[["source_id", "target_id", "edge_type", "data_source", "confidence_score", "evidence_count"]])
print(f"  Edges: {len(string_ppi):,}")

# ─── Edge 5: gene_associated_with_disease (DisGeNET) ────────────────────────
print("[5] gene_associated_with_disease (DisGeNET)")
disgenet = pd.read_csv(os.path.join(OUT, "extracted_disgenet.csv"), low_memory=False)
if len(disgenet) > 0 and "geneSymbol" in disgenet.columns and "diseaseId" in disgenet.columns:
    disgenet = disgenet.dropna(subset=["geneSymbol", "diseaseId"])
    disgenet["source_id"] = "Gene:" + disgenet["geneSymbol"].astype(str).str.strip().str.upper()
    disgenet["target_id"] = "Disease:" + disgenet["diseaseId"].astype(str).str.strip()
    disgenet["confidence_score"] = pd.to_numeric(disgenet.get("score", pd.Series([0.0]*len(disgenet))), errors="coerce").fillna(0.0)
    disgenet["edge_type"] = "gene_associated_with_disease"
    disgenet["data_source"] = "DisGeNET"
    disgenet["evidence_count"] = 1
    frames.append(disgenet[["source_id", "target_id", "edge_type", "data_source", "confidence_score", "evidence_count"]])
    print(f"  Edges: {len(disgenet):,}")
else:
    print("  DisGeNET data not available — 0 edges")

# ─── Edge 6: gene_encodes_protein (UniProt) ─────────────────────────────────
print("[6] gene_encodes_protein (UniProt)")
gene_lookup = pd.read_csv(os.path.join(OUT, "uniprot_gene_lookup.csv"), low_memory=False)
gene_lookup = gene_lookup.dropna(subset=["gene_symbol", "uniprot_id"])
gene_lookup["gene_symbol"] = gene_lookup["gene_symbol"].astype(str).str.strip().str.upper()
gene_lookup["uniprot_id"] = gene_lookup["uniprot_id"].astype(str).str.strip()
gene_lookup = gene_lookup[(gene_lookup["gene_symbol"] != "") & (gene_lookup["uniprot_id"] != "")]
gene_lookup["source_id"] = "Gene:" + gene_lookup["gene_symbol"]
gene_lookup["target_id"] = "Protein:" + gene_lookup["uniprot_id"]
gene_lookup["edge_type"] = "gene_encodes_protein"
gene_lookup["data_source"] = "UniProt"
gene_lookup["confidence_score"] = 1.0
gene_lookup["evidence_count"] = 1
frames.append(gene_lookup[["source_id", "target_id", "edge_type", "data_source", "confidence_score", "evidence_count"]])
print(f"  Edges: {len(gene_lookup):,}")

# ─── Edges 7-9: Protein → GO (skipped — GAF file not present) ───────────────
print("[7-9] protein→GO annotation edges: skipped (GAF file not present)")

# ─── Edge 10: protein_participates_in_pathway (Reactome) ────────────────────
print("[10] protein_participates_in_pathway (Reactome)")
reactome = pd.read_csv(os.path.join(OUT, "extracted_reactome.csv"), low_memory=False)
if len(reactome) > 0 and "UniProt_ID" in reactome.columns and "Reactome_ID" in reactome.columns:
    reactome = reactome.dropna(subset=["UniProt_ID", "Reactome_ID"])
    reactome["UniProt_ID"] = reactome["UniProt_ID"].astype(str).str.strip()
    reactome["Reactome_ID"] = reactome["Reactome_ID"].astype(str).str.strip()
    reactome = reactome[(reactome["UniProt_ID"] != "") & (reactome["Reactome_ID"] != "")]
    reactome["source_id"] = "Protein:" + reactome["UniProt_ID"]
    reactome["target_id"] = "Pathway:" + reactome["Reactome_ID"]
    reactome["edge_type"] = "protein_participates_in_pathway"
    reactome["data_source"] = "Reactome"
    reactome["confidence_score"] = 1.0
    reactome["evidence_count"] = 1
    frames.append(reactome[["source_id", "target_id", "edge_type", "data_source", "confidence_score", "evidence_count"]])
    print(f"  Edges: {len(reactome):,}")
else:
    print("  Reactome data not available — 0 edges")

# ─── Edge 11: chemical_is_a (ChEBI hierarchy) ───────────────────────────────
print("[11] chemical_is_a (ChEBI hierarchy)")
chebi_hier_path = os.path.join(OUT, "extracted_chebi_hierarchy.csv")
if os.path.exists(chebi_hier_path):
    chebi_hier = pd.read_csv(chebi_hier_path, low_memory=False)
    chebi_hier = chebi_hier.dropna(subset=["child_chebi_id", "parent_chebi_id"])
    chebi_hier["child_chebi_id"] = chebi_hier["child_chebi_id"].astype(str).str.strip()
    chebi_hier["parent_chebi_id"] = chebi_hier["parent_chebi_id"].astype(str).str.strip()
    chebi_hier = chebi_hier[(chebi_hier["child_chebi_id"] != "") & (chebi_hier["parent_chebi_id"] != "")]
    chebi_hier["source_id"] = "Chemical:" + chebi_hier["child_chebi_id"]
    chebi_hier["target_id"] = "Chemical:" + chebi_hier["parent_chebi_id"]
    chebi_hier["edge_type"] = "chemical_is_a"
    chebi_hier["data_source"] = "ChEBI"
    chebi_hier["confidence_score"] = 1.0
    chebi_hier["evidence_count"] = 1
    frames.append(chebi_hier[["source_id", "target_id", "edge_type", "data_source", "confidence_score", "evidence_count"]])
    print(f"  Edges: {len(chebi_hier):,}")
else:
    print("  ChEBI hierarchy file not yet available — skipping")

# ─── Edges 12-13: GO hierarchy (is_a and part_of) ────────────────────────────
print("[12-13] go_term_is_a and go_term_part_of (GO hierarchy)")
go_rels = pd.read_csv(os.path.join(OUT, "extracted_go_relations.csv"), low_memory=False)
go_rels = go_rels.dropna(subset=["source_go_id", "target_go_id"])
go_rels["source_go_id"] = go_rels["source_go_id"].astype(str).str.strip()
go_rels["target_go_id"] = go_rels["target_go_id"].astype(str).str.strip()
go_rels = go_rels[(go_rels["source_go_id"] != "") & (go_rels["target_go_id"] != "")]
go_rels["source_id"] = "GO:" + go_rels["source_go_id"]
go_rels["target_id"] = "GO:" + go_rels["target_go_id"]
go_rels["edge_type"] = go_rels["relation_type"].apply(
    lambda r: "go_term_is_a" if str(r).strip() == "is_a" else "go_term_part_of"
)
go_rels["data_source"] = "GO"
go_rels["confidence_score"] = 1.0
go_rels["evidence_count"] = 1
frames.append(go_rels[["source_id", "target_id", "edge_type", "data_source", "confidence_score", "evidence_count"]])
print(f"  Edges: {len(go_rels):,}")

# ─── Combine all edges ───────────────────────────────────────────────────────
print("\nCombining all edge frames...")
edges_df = pd.concat(frames, ignore_index=True)
print(f"  Total raw edges: {len(edges_df):,}")

# ─── Deduplication ───────────────────────────────────────────────────────────
print("Deduplicating edges...")
before = len(edges_df)
# Group by (source_id, target_id, edge_type) and aggregate
edges_df = (
    edges_df
    .groupby(["source_id", "target_id", "edge_type", "data_source"], as_index=False)
    .agg(confidence_score=("confidence_score", "max"), evidence_count=("evidence_count", "sum"))
)
print(f"  Before dedup: {before:,}  After: {len(edges_df):,}  (dropped {before - len(edges_df):,})")

# ─── Referential integrity check ─────────────────────────────────────────────
print("\nReferential integrity check...")
src_valid = edges_df["source_id"].isin(valid_node_ids)
tgt_valid = edges_df["target_id"].isin(valid_node_ids)
both_valid = src_valid & tgt_valid

print(f"  Edges with missing source node: {(~src_valid).sum():,}")
print(f"  Edges with missing target node: {(~tgt_valid).sum():,}")

invalid_edges = edges_df[~both_valid]
if len(invalid_edges) > 0:
    print(f"  Dropping {len(invalid_edges):,} edges with orphan endpoints:")
    print(f"  Orphan edge types: {invalid_edges['edge_type'].value_counts().to_dict()}")
edges_df = edges_df[both_valid].copy()
print(f"  Edges after integrity filter: {len(edges_df):,}")

# ─── Edge type distribution ───────────────────────────────────────────────────
print(f"\nEdge type distribution:\n{edges_df['edge_type'].value_counts().to_string()}")

# ─── Save ─────────────────────────────────────────────────────────────────────
outfile = os.path.join(OUT, "toxicokg_edges.csv")
edges_df.to_csv(outfile, index=False)
print(f"\nSaved {len(edges_df):,} edges → {outfile}")
print("DONE.\n")
