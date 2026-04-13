"""
Step 2.9 — Extract DisGeNET Gene-Disease Associations
Input:  curated_gene_disease_associations.tsv (tab-separated, has header)
        Must be manually downloaded from disgenet.org
Output: output/extracted_disgenet.csv
Gracefully skips if file is absent.
"""

import pandas as pd
import os

from config import BASE, OUT

INFILE = os.path.join(BASE, "curated_gene_disease_associations.tsv")

print("=" * 60)
print("STEP 2.9 — DisGeNET Gene-Disease Associations Extraction")
print("=" * 60)

if not os.path.exists(INFILE):
    print(f"WARNING: DisGeNET file not found: {INFILE}")
    print("Please download 'curated_gene_disease_associations.tsv' from https://www.disgenet.org/downloads")
    print("Skipping DisGeNET extraction — creating empty placeholder file.")
    empty = pd.DataFrame(columns=[
        "geneId", "geneSymbol", "diseaseId", "diseaseName",
        "score", "EI", "YearInitial", "YearFinal", "NofPmids", "NofSnps", "source"
    ])
    out = os.path.join(OUT, "extracted_disgenet.csv")
    empty.to_csv(out, index=False)
    print(f"Empty placeholder saved → {out}")
    print("DONE (skipped).\n")
    exit(0)

print(f"Reading: {INFILE}")

df = pd.read_csv(INFILE, sep="\t", low_memory=False)
print(f"Rows loaded (raw): {len(df):,}")
print(f"Columns: {list(df.columns)}")
print(df.head(3).to_string())

# Keep key columns (handle both old and new DisGeNET column naming)
col_map = {}
for c in df.columns:
    cl = c.lower()
    if "geneid" in cl or "gene_id" in cl:
        col_map[c] = "geneId"
    elif "genesymbol" in cl or "gene_symbol" in cl:
        col_map[c] = "geneSymbol"
    elif "diseaseid" in cl or "disease_id" in cl:
        col_map[c] = "diseaseId"
    elif "diseasename" in cl or "disease_name" in cl:
        col_map[c] = "diseaseName"
    elif cl == "score":
        col_map[c] = "score"

df = df.rename(columns=col_map)

# Filter: require geneSymbol and diseaseId
needed = ["geneSymbol", "diseaseId"]
for n in needed:
    if n not in df.columns:
        print(f"WARNING: column '{n}' not found — check DisGeNET file format")

before = len(df)
df = df.dropna(subset=[c for c in needed if c in df.columns])
print(f"Rows after dropping nulls: {len(df):,}  (dropped {before - len(df):,})")

# Normalize
if "geneSymbol" in df.columns:
    df["geneSymbol"] = df["geneSymbol"].astype(str).str.strip().str.upper()
if "diseaseId" in df.columns:
    df["diseaseId"] = df["diseaseId"].astype(str).str.strip()

outfile = os.path.join(OUT, "extracted_disgenet.csv")
df.to_csv(outfile, index=False)
print(f"\nSaved {len(df):,} rows → {outfile}")
print("DONE.\n")
