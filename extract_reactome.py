"""
Step 2.10 — Extract Reactome Protein-Pathway Mappings
Input:  UniProt2Reactome_All_Levels.txt (tab-separated, NO header)
        Must be manually downloaded from https://reactome.org/download/current/UniProt2Reactome_All_Levels.txt
Output: output/extracted_reactome.csv
Filter: Homo sapiens only
Gracefully skips if file is absent.
"""

import pandas as pd
import os

from config import BASE, OUT

INFILE = os.path.join(BASE, "UniProt2Reactome_All_Levels.txt")

COLUMNS = [
    "UniProt_ID", "Reactome_ID", "URL", "Pathway_name", "Evidence_code", "Species"
]

print("=" * 60)
print("STEP 2.10 — Reactome Protein-Pathway Extraction")
print("=" * 60)

if not os.path.exists(INFILE):
    print(f"WARNING: Reactome file not found: {INFILE}")
    print("Please download from: https://reactome.org/download/current/UniProt2Reactome_All_Levels.txt")
    print("Skipping Reactome extraction — creating empty placeholder file.")
    empty = pd.DataFrame(columns=COLUMNS)
    out = os.path.join(OUT, "extracted_reactome.csv")
    empty.to_csv(out, index=False)
    print(f"Empty placeholder saved → {out}")
    print("DONE (skipped).\n")
    exit(0)

print(f"Reading: {INFILE}")

df = pd.read_csv(
    INFILE,
    sep="\t",
    header=None,
    names=COLUMNS,
    low_memory=False
)

print(f"Rows loaded (raw): {len(df):,}")
print(f"Species present (top 5): {df['Species'].value_counts().head(5).to_dict()}")

# Filter to Homo sapiens
before = len(df)
df = df[df["Species"] == "Homo sapiens"]
print(f"Rows after Homo sapiens filter: {len(df):,}  (dropped {before - len(df):,})")

before = len(df)
df = df.dropna(subset=["UniProt_ID", "Reactome_ID", "Pathway_name"])
print(f"Rows after dropping nulls: {len(df):,}  (dropped {before - len(df):,})")

# Strip whitespace
df["UniProt_ID"] = df["UniProt_ID"].astype(str).str.strip()
df["Reactome_ID"] = df["Reactome_ID"].astype(str).str.strip()
df["Pathway_name"] = df["Pathway_name"].astype(str).str.strip()

print(df.head(3).to_string())

outfile = os.path.join(OUT, "extracted_reactome.csv")
df.to_csv(outfile, index=False)
print(f"\nSaved {len(df):,} rows → {outfile}")
print("DONE.\n")
