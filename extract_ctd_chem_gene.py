"""
Step 2.2 — Extract CTD Chemical-Gene Interactions
Input:  CTD_chem_gene_ixns.csv.gz  (29 # comment lines, no header row)
Output: output/extracted_ctd_chem_gene.csv
Filter: Homo sapiens only (OrganismID == 9606)
"""

import pandas as pd
import os

from config import BASE, OUT

COLUMNS = [
    "ChemicalName", "ChemicalID", "CasRN", "GeneSymbol", "GeneID",
    "GeneForms", "Organism", "OrganismID", "Interaction",
    "InteractionActions", "PubMedIDs"
]

INFILE = os.path.join(BASE, "CTD_chem_gene_ixns.csv.gz")

print("=" * 60)
print("STEP 2.2 — CTD Chemical-Gene Interactions Extraction")
print("=" * 60)
print(f"Reading: {INFILE}")

df = pd.read_csv(
    INFILE,
    comment="#",
    header=None,
    names=COLUMNS,
    compression="gzip",
    low_memory=False
)

print(f"Rows loaded (raw): {len(df):,}")
print(f"Organisms present: {df['Organism'].value_counts().head(5).to_dict()}")

# Filter to human only
before = len(df)
df["OrganismID"] = pd.to_numeric(df["OrganismID"], errors="coerce")
df = df[df["OrganismID"] == 9606]
print(f"Rows after human filter (OrganismID==9606): {len(df):,}  (dropped {before - len(df):,})")

# Strip whitespace on key ID columns
for col in ["ChemicalName", "ChemicalID", "CasRN", "GeneSymbol"]:
    df[col] = df[col].astype(str).str.strip()

# Drop rows with missing GeneSymbol or ChemicalID
before = len(df)
df = df.dropna(subset=["GeneSymbol", "ChemicalID"])
df = df[df["GeneSymbol"] != "nan"]
print(f"Rows after dropping null GeneSymbol/ChemicalID: {len(df):,}  (dropped {before - len(df):,})")

print(df.head(3).to_string())

outfile = os.path.join(OUT, "extracted_ctd_chem_gene.csv")
df.to_csv(outfile, index=False)
print(f"\nSaved {len(df):,} rows → {outfile}")
print("DONE.\n")
