"""
Step 3.1 — ID Harmonization
Builds cross-reference mapping tables:
  1. Chemical bridge: CTD ChemicalID  ←→  CAS RN  ←→  InChIKey  ←→  ChEMBL ID
  2. Gene/Protein bridge: GeneSymbol  ←→  UniProt Entry  ←→  STRING ENSP
Input:  (various output/ extracted CSVs)
Output: output/id_map_chemicals.csv, output/id_map_genes_proteins.csv
"""

import pandas as pd
import os

from config import BASE, OUT

print("=" * 60)
print("STEP 3.1 — ID Harmonization")
print("=" * 60)

# ─── 1. Chemical ID Harmonization ──────────────────────────────────────────

print("\n[1] Building Chemical ID Map")

ctd_cd = pd.read_csv(os.path.join(OUT, "extracted_ctd_chem_disease.csv"), low_memory=False)
ctd_cg = pd.read_csv(os.path.join(OUT, "extracted_ctd_chem_gene.csv"), low_memory=False)
chembl = pd.read_csv(os.path.join(OUT, "extracted_chembl.csv"), low_memory=False)

# Collect all unique chemicals from CTD (both files share same ChemicalID/CasRN scheme)
ctd_chems = pd.concat([
    ctd_cd[["ChemicalName", "ChemicalID", "CasRN"]],
    ctd_cg[["ChemicalName", "ChemicalID", "CasRN"]]
], ignore_index=True).drop_duplicates(subset=["ChemicalID"])

print(f"  CTD unique chemicals: {len(ctd_chems):,}")
print(f"  ChEMBL entries: {len(chembl):,}")

# Normalize CAS RN for joining (remove hyphens, strip whitespace)
ctd_chems["cas_norm"] = ctd_chems["CasRN"].astype(str).str.strip().str.replace("-", "")
chembl["cas_norm"] = ""  # ChEMBL doesn't have CAS RN directly — leave for InChIKey bridge

# Try to bridge via InChIKey first (best cross-db identifier)
# ChEMBL has standard_inchi_key; we'll attempt exact match on InChIKey if CTD had it
# CTD doesn't carry InChIKey — CAS RN is the only reliable bridge field

# Build chemical map: one row per CTD chemical
# Assign unified node ID as Chemical:MESH:<ctd_chemid>
# If we can match to ChEMBL via CAS RN, also record chembl_id

# Note: CAS RN is not present in ChEMBL chemreps file — that file only has SMILES/InChI
# The bridge must go through a separate CAS→InChIKey lookup or be left as CTD-native IDs

chem_map = ctd_chems.copy()
chem_map["unified_chemical_id"] = "Chemical:MESH:" + chem_map["ChemicalID"].astype(str)
chem_map = chem_map.rename(columns={
    "ChemicalName": "chemical_name",
    "ChemicalID": "ctd_chemical_id",
    "CasRN": "cas_rn"
})
chem_map["chembl_id"] = None  # Populated when CAS→ChEMBL bridge is possible

print(f"  Final chemical map: {len(chem_map):,} entries")
print(f"  Sample:\n{chem_map.head(3).to_string()}")

chem_map_out = os.path.join(OUT, "id_map_chemicals.csv")
chem_map.to_csv(chem_map_out, index=False)
print(f"\n  Saved → {chem_map_out}")

# ─── 2. Gene / Protein ID Harmonization ────────────────────────────────────

print("\n[2] Building Gene/Protein ID Map")

uniprot = pd.read_csv(os.path.join(OUT, "extracted_uniprot.csv"), low_memory=False)
gene_lookup = pd.read_csv(os.path.join(OUT, "uniprot_gene_lookup.csv"), low_memory=False)
string_ppi = pd.read_csv(os.path.join(OUT, "extracted_string_ppi.csv"), low_memory=False)

print(f"  UniProt entries: {len(uniprot):,}")
print(f"  UniProt gene lookup entries: {len(gene_lookup):,}")

# All unique ENSP IDs from STRING
ensp_ids = pd.unique(pd.concat([string_ppi["protein1_clean"], string_ppi["protein2_clean"]]))
print(f"  Unique ENSP IDs in STRING: {len(ensp_ids):,}")

# Build gene → protein map from UniProt
gene_lookup["gene_symbol"] = gene_lookup["gene_symbol"].str.strip().str.upper()
gene_lookup["uniprot_id"] = gene_lookup["uniprot_id"].str.strip()

# UniProt map: uniprot_id → entry_name
uniprot_info = uniprot[["uniprot_id", "entry_name", "protein_name", "sequence_length"]].copy()
uniprot_info["uniprot_id"] = uniprot_info["uniprot_id"].str.strip()

gene_protein_map = gene_lookup.merge(uniprot_info, on="uniprot_id", how="left")
gene_protein_map["unified_gene_id"] = "Gene:" + gene_protein_map["gene_symbol"]
gene_protein_map["unified_protein_id"] = "Protein:" + gene_protein_map["uniprot_id"]

print(f"  Gene→Protein map entries: {len(gene_protein_map):,}")

# STRING ENSP IDs — these are Ensembl protein IDs; gene symbol bridge is not direct here.
# We note them in the map but STRING edges will reference Protein:ENSP: IDs
# STRING proteins that match UniProt via gene symbol will get full protein annotations

# Note: STRING doesn't carry gene symbols in the links file.
# We keep ENSP IDs as Protein:ENSP:<id> nodes; overlap with UniProt is handled in build_nodes.
ensp_df = pd.DataFrame({"ensp_id": ensp_ids})
ensp_df["unified_protein_id_string"] = "Protein:ENSP:" + ensp_df["ensp_id"].astype(str)
ensp_out = os.path.join(OUT, "string_ensp_ids.csv")
ensp_df.to_csv(ensp_out, index=False)
print(f"  STRING ENSP IDs saved: {len(ensp_df):,} → {ensp_out}")

gene_prot_out = os.path.join(OUT, "id_map_genes_proteins.csv")
gene_protein_map.to_csv(gene_prot_out, index=False)
print(f"\n  Saved gene/protein map → {gene_prot_out}")

# ─── Summary ─────────────────────────────────────────────────────────────

print("\n" + "=" * 60)
print("HARMONIZATION SUMMARY")
print(f"  Chemical nodes:      {len(chem_map):,}")
print(f"  Gene/Protein pairs:  {len(gene_protein_map):,}")
print(f"  STRING ENSP nodes:   {len(ensp_df):,}")
print("=" * 60)
print("DONE.\n")
