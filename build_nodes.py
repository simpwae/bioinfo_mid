"""
Step 3.2 — Build Unified Node Table
Collects all unique node IDs from all datasets and merges their attributes.
Output: output/toxicokg_nodes.csv
Schema: node_id, node_type, node_name, attributes_json
"""

import pandas as pd
import os

from config import BASE, OUT

print("=" * 60)
print("STEP 3.2 — Build Node Table")
print("=" * 60)

frames = []  # list of DataFrames with columns: node_id, node_type, node_name, attributes_json


def _esc(series):
    """Vectorized JSON-safe escaping for a pandas Series of strings."""
    return (series.fillna("").astype(str)
            .str.replace('\\', '\\\\', regex=False)
            .str.replace('"', '\\"', regex=False))


# ─── 1. Chemical nodes from CTD ────────────────────────────────────────────
print("[1] Chemical nodes (CTD)")
chem_map = pd.read_csv(os.path.join(OUT, "id_map_chemicals.csv"), low_memory=False)
ctd_chem = chem_map.copy()
ctd_chem["node_id"] = ctd_chem["unified_chemical_id"].fillna("").astype(str).str.strip()
ctd_chem = ctd_chem[ctd_chem["node_id"] != ""]
ctd_chem["node_type"] = "Chemical"
ctd_chem["node_name"] = _esc(ctd_chem["chemical_name"])
ctd_chem["attributes_json"] = (
    '{"ctd_chemical_id": "' + _esc(ctd_chem.get("ctd_chemical_id", pd.Series([""] * len(ctd_chem), index=ctd_chem.index))) +
    '", "cas_rn": "' + _esc(ctd_chem.get("cas_rn", pd.Series([""] * len(ctd_chem), index=ctd_chem.index))) +
    '", "chembl_id": "' + _esc(ctd_chem.get("chembl_id", pd.Series([""] * len(ctd_chem), index=ctd_chem.index))) + '"}'
)
frames.append(ctd_chem[["node_id", "node_type", "node_name", "attributes_json"]])
print(f"  CTD chemical nodes: {len(ctd_chem):,}")

# NOTE: ChEMBL-only nodes (not in CTD) are intentionally skipped.
# Those ~2.85 M compounds have no edges in this graph (all chemical edges
# use MESH or STITCH IDs), so they would only create isolated nodes.

# ─── 1c. SIDER chemical nodes (Chemical:STITCH:<id>) ──────────────────────
print("[1c] Chemical nodes (SIDER STITCH IDs)")
sider = pd.read_csv(os.path.join(OUT, "extracted_sider.csv"), low_memory=False)
sider["stereo_compound_id"] = sider["stereo_compound_id"].fillna("").astype(str).str.strip()
sider["flat_compound_id"] = sider["flat_compound_id"].fillna("").astype(str).str.strip()
# Primary ID is stereo; fall back to flat
sider["stitch_id"] = sider["stereo_compound_id"].where(
    sider["stereo_compound_id"] != "", sider["flat_compound_id"]
)
sider_chems = sider[sider["stitch_id"] != ""][["stitch_id"]].drop_duplicates()
sider_chems["node_id"] = "Chemical:STITCH:" + sider_chems["stitch_id"]
sider_chems["node_type"] = "Chemical"
sider_chems["node_name"] = sider_chems["stitch_id"]
sider_chems["attributes_json"] = '{"stitch_id": "' + sider_chems["stitch_id"] + '", "source": "SIDER"}'
frames.append(sider_chems[["node_id", "node_type", "node_name", "attributes_json"]])
print(f"  SIDER STITCH chemical nodes: {len(sider_chems):,}")

# ─── 2. Gene nodes (from CTD chem-gene + DisGeNET) ──────────────────────────
print("[2] Gene nodes")
ctd_cg = pd.read_csv(os.path.join(OUT, "extracted_ctd_chem_gene.csv"),
                     usecols=["GeneSymbol", "GeneID"], low_memory=False)
disgenet = pd.read_csv(os.path.join(OUT, "extracted_disgenet.csv"), low_memory=False)

ctd_cg["GeneSymbol"] = ctd_cg["GeneSymbol"].fillna("").astype(str).str.strip().str.upper()
ctd_cg = ctd_cg[ctd_cg["GeneSymbol"] != ""]
gene_info = ctd_cg[["GeneSymbol", "GeneID"]].drop_duplicates(subset=["GeneSymbol"])
gene_info["GeneID"] = gene_info["GeneID"].fillna("").astype(str)

if "geneSymbol" in disgenet.columns:
    dg_syms = disgenet["geneSymbol"].dropna().astype(str).str.strip().str.upper()
    dg_syms = dg_syms[dg_syms != ""].drop_duplicates().to_frame(name="GeneSymbol")
    dg_syms["GeneID"] = ""
    gene_info = pd.concat([gene_info, dg_syms], ignore_index=True).drop_duplicates(subset=["GeneSymbol"])

gene_info["node_id"] = "Gene:" + gene_info["GeneSymbol"]
gene_info["node_type"] = "Gene"
gene_info["node_name"] = gene_info["GeneSymbol"]
gene_info["attributes_json"] = (
    '{"gene_symbol": "' + gene_info["GeneSymbol"] +
    '", "entrez_gene_id": "' + gene_info["GeneID"].fillna("").astype(str) +
    '", "organism": "Homo sapiens"}'
)
frames.append(gene_info[["node_id", "node_type", "node_name", "attributes_json"]])
print(f"  Gene nodes: {len(gene_info):,}")

# ─── 3. Protein nodes (from UniProt) ────────────────────────────────────────
print("[3] Protein nodes (UniProt)")
uniprot = pd.read_csv(os.path.join(OUT, "extracted_uniprot.csv"), low_memory=False)
uniprot["uniprot_id"] = uniprot["uniprot_id"].fillna("").astype(str).str.strip()
uniprot = uniprot[uniprot["uniprot_id"] != ""]
uniprot["node_id"] = "Protein:" + uniprot["uniprot_id"]
uniprot["node_type"] = "Protein"
uniprot["node_name"] = _esc(uniprot["protein_name"].fillna(uniprot["uniprot_id"]))
uniprot["attributes_json"] = (
    '{"uniprot_id": "' + uniprot["uniprot_id"] +
    '", "entry_name": "' + _esc(uniprot["entry_name"] if "entry_name" in uniprot.columns else pd.Series([""] * len(uniprot), index=uniprot.index)) +
    '", "gene_names": "' + _esc(uniprot["gene_names"] if "gene_names" in uniprot.columns else pd.Series([""] * len(uniprot), index=uniprot.index)) +
    '", "sequence_length": "' + (uniprot["sequence_length"].fillna("").astype(str) if "sequence_length" in uniprot.columns else pd.Series([""] * len(uniprot), index=uniprot.index)) + '"}'
)
frames.append(uniprot[["node_id", "node_type", "node_name", "attributes_json"]])
print(f"  UniProt protein nodes: {len(uniprot):,}")

# ─── 4. STRING ENSP Protein nodes ────────────────────────────────────────────
print("[4] Protein nodes (STRING ENSP)")
ensp_df = pd.read_csv(os.path.join(OUT, "string_ensp_ids.csv"), low_memory=False)
gene_lookup = pd.read_csv(os.path.join(OUT, "uniprot_gene_lookup.csv"), low_memory=False)
ensp_df["ensp_id"] = ensp_df["ensp_id"].fillna("").astype(str).str.strip()
ensp_df = ensp_df[ensp_df["ensp_id"] != ""]
ensp_df["node_id"] = "Protein:ENSP:" + ensp_df["ensp_id"]
ensp_df["node_type"] = "Protein"
ensp_df["node_name"] = ensp_df["ensp_id"]
ensp_df["attributes_json"] = '{"ensp_id": "' + ensp_df["ensp_id"] + '", "source": "STRING"}'
frames.append(ensp_df[["node_id", "node_type", "node_name", "attributes_json"]])
print(f"  STRING ENSP protein nodes: {len(ensp_df):,}")

# ─── 5. Disease nodes ──────────────────────────────────────────────────────
print("[5] Disease nodes")
ctd_cd = pd.read_csv(os.path.join(OUT, "extracted_ctd_chem_disease.csv"),
                     usecols=["DiseaseID", "DiseaseName", "OmimIDs"], low_memory=False)
ctd_cd["DiseaseID"] = ctd_cd["DiseaseID"].fillna("").astype(str).str.strip()
ctd_cd = ctd_cd[ctd_cd["DiseaseID"] != ""]
diseases = ctd_cd.drop_duplicates(subset=["DiseaseID"]).copy()

if "diseaseId" in disgenet.columns and "diseaseName" in disgenet.columns:
    dg_dis = disgenet[["diseaseId", "diseaseName"]].copy()
    dg_dis = dg_dis.rename(columns={"diseaseId": "DiseaseID", "diseaseName": "DiseaseName"})
    dg_dis["DiseaseID"] = dg_dis["DiseaseID"].fillna("").astype(str).str.strip()
    dg_dis = dg_dis[dg_dis["DiseaseID"] != ""]
    dg_dis["OmimIDs"] = ""
    diseases = pd.concat([diseases, dg_dis], ignore_index=True).drop_duplicates(subset=["DiseaseID"])

diseases["node_id"] = "Disease:" + diseases["DiseaseID"]
diseases["node_type"] = "Disease"
diseases["node_name"] = _esc(diseases["DiseaseName"].fillna(""))
diseases["attributes_json"] = (
    '{"disease_name": "' + _esc(diseases["DiseaseName"].fillna("")) +
    '", "mesh_id": "' + diseases["DiseaseID"] +
    '", "omim_ids": "' + _esc(diseases["OmimIDs"].fillna("") if "OmimIDs" in diseases.columns else pd.Series([""] * len(diseases), index=diseases.index)) + '"}'
)
frames.append(diseases[["node_id", "node_type", "node_name", "attributes_json"]])
print(f"  Disease nodes: {len(diseases):,}")

# ─── 6. Side Effect nodes ────────────────────────────────────────────────────
print("[6] Side Effect nodes")
sider["umls_id_meddra"] = sider["umls_id_meddra"].fillna("").astype(str).str.strip()
se_df = sider[sider["umls_id_meddra"] != ""][["umls_id_meddra", "side_effect_name"]].drop_duplicates(subset=["umls_id_meddra"])
se_df["node_id"] = "SideEffect:" + se_df["umls_id_meddra"]
se_df["node_type"] = "SideEffect"
se_df["node_name"] = _esc(se_df["side_effect_name"].fillna(se_df["umls_id_meddra"]))
se_df["attributes_json"] = (
    '{"umls_cui": "' + se_df["umls_id_meddra"] +
    '", "meddra_term": "' + _esc(se_df["side_effect_name"].fillna("")) +
    '", "term_type": "PT"}'
)
frames.append(se_df[["node_id", "node_type", "node_name", "attributes_json"]])
print(f"  Side Effect nodes: {len(se_df):,}")

# ─── 7. GO Term nodes ────────────────────────────────────────────────────────
print("[7] GO Term nodes")
go_terms = pd.read_csv(os.path.join(OUT, "extracted_go_terms.csv"), low_memory=False)
NS_MAP = {
    "biological_process": "BiologicalProcess",
    "molecular_function": "MolecularFunction",
    "cellular_component": "CellularComponent"
}
go_terms["go_id"] = go_terms["go_id"].fillna("").astype(str).str.strip()
go_terms = go_terms[go_terms["go_id"] != ""]
go_terms["node_id"] = "GO:" + go_terms["go_id"]
go_terms["node_type"] = go_terms["namespace"].map(NS_MAP).fillna("BiologicalProcess")
go_terms["node_name"] = _esc(go_terms["go_name"].fillna(go_terms["go_id"]))
go_terms["attributes_json"] = (
    '{"go_id": "' + go_terms["go_id"] +
    '", "go_name": "' + _esc(go_terms["go_name"].fillna("")) +
    '", "namespace": "' + go_terms["namespace"].fillna("").astype(str) + '"}'
)
frames.append(go_terms[["node_id", "node_type", "node_name", "attributes_json"]])
print(f"  GO Term nodes: {len(go_terms):,}")

# ─── 8. ChEBI Chemical nodes (ontology terms — hierarchy only) ─────────────
print("[8] ChEBI Chemical classification nodes")
chebi_terms_path = os.path.join(OUT, "extracted_chebi_terms.csv")
if os.path.exists(chebi_terms_path):
    chebi_terms = pd.read_csv(chebi_terms_path, low_memory=False)
    chebi_terms["chebi_id"] = chebi_terms["chebi_id"].fillna("").astype(str).str.strip()
    chebi_terms = chebi_terms[chebi_terms["chebi_id"] != ""]
    chebi_terms["node_id"] = "Chemical:" + chebi_terms["chebi_id"]
    chebi_terms["node_type"] = "Chemical"
    chebi_terms["node_name"] = chebi_terms["chebi_name"].fillna(chebi_terms["chebi_id"]).astype(str)
    chebi_terms["attributes_json"] = '{"chebi_id": "' + chebi_terms["chebi_id"] + '", "source": "ChEBI"}'
    frames.append(chebi_terms[["node_id", "node_type", "node_name", "attributes_json"]])
    print(f"  ChEBI chemical nodes: {len(chebi_terms):,}")
else:
    print("  ChEBI terms file not yet available — skipping (re-run after extract_chebi.py completes)")

# ─── 9. Reactome Pathway nodes ───────────────────────────────────────────────
print("[9] Pathway nodes")
reactome = pd.read_csv(os.path.join(OUT, "extracted_reactome.csv"), low_memory=False)
if len(reactome) > 0 and "Reactome_ID" in reactome.columns:
    pathways = reactome.drop_duplicates(subset=["Reactome_ID"]).copy()
    pathways["Reactome_ID"] = pathways["Reactome_ID"].fillna("").astype(str).str.strip()
    pathways = pathways[pathways["Reactome_ID"] != ""]
    pathways["node_id"] = "Pathway:" + pathways["Reactome_ID"]
    pathways["node_type"] = "Pathway"
    pathways["node_name"] = pathways["Pathway_name"].fillna(pathways["Reactome_ID"]).astype(str)
    pathways["attributes_json"] = (
        '{"reactome_id": "' + pathways["Reactome_ID"] +
        '", "pathway_name": "' + _esc(pathways["Pathway_name"].fillna("") if "Pathway_name" in pathways.columns else pd.Series([""] * len(pathways), index=pathways.index)) +
        '", "species": "Homo sapiens"}'
    )
    frames.append(pathways[["node_id", "node_type", "node_name", "attributes_json"]])
    print(f"  Pathway nodes: {len(pathways):,}")
else:
    print("  Reactome data not available — 0 pathway nodes added")

# ─── Deduplicate and save ────────────────────────────────────────────────────
print("\nDeduplicating nodes...")
nodes_df = pd.concat(frames, ignore_index=True)
before = len(nodes_df)
nodes_df = nodes_df.drop_duplicates(subset=["node_id"])
print(f"  Before dedup: {before:,}  After: {len(nodes_df):,}  (dropped {before - len(nodes_df):,})")

print(f"\nNode type distribution:\n{nodes_df['node_type'].value_counts().to_string()}")

outfile = os.path.join(OUT, "toxicokg_nodes.csv")
nodes_df.to_csv(outfile, index=False)
print(f"\nSaved {len(nodes_df):,} nodes → {outfile}")
print("DONE.\n")
