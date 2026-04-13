"""
Step 2.5 — Extract UniProt Human Proteins
Input:  uniprotkb_reviewed_true_AND_organism_id_2026_04_11.tsv.gz (tab-sep, has header)
Output: output/extracted_uniprot.csv
         output/uniprot_gene_lookup.csv  (one row per gene symbol → UniProt entry)
"""

import pandas as pd
import os
import glob

from config import BASE, OUT
pattern = os.path.join(BASE, "uniprotkb_reviewed_true_AND_organism_id_*.tsv.gz")
matches = glob.glob(pattern)
if not matches:
    raise FileNotFoundError(f"No UniProt file matching: {pattern}")
INFILE = matches[0]

print("=" * 60)
print("STEP 2.5 — UniProt Human Proteins Extraction")
print("=" * 60)
print(f"Reading: {INFILE}")

df = pd.read_csv(
    INFILE,
    sep="\t",
    compression="gzip",
    low_memory=False
)

print(f"Rows loaded (raw): {len(df):,}")
print(f"Columns: {list(df.columns)}")

# Rename for consistency
rename = {
    "Entry": "uniprot_id",
    "Entry Name": "entry_name",
    "Protein names": "protein_name",
    "Gene Names": "gene_names",
    "Organism": "organism",
    "Length": "sequence_length"
}
df = df.rename(columns={k: v for k, v in rename.items() if k in df.columns})

# Keep relevant columns
keep = ["uniprot_id", "entry_name", "protein_name", "gene_names", "organism", "sequence_length"]
keep = [c for c in keep if c in df.columns]
df = df[keep]

before = len(df)
df = df.dropna(subset=["uniprot_id"])
print(f"Rows after dropping null uniprot_id: {len(df):,}  (dropped {before - len(df):,})")

# Strip whitespace
df["uniprot_id"] = df["uniprot_id"].astype(str).str.strip()
df["entry_name"] = df["entry_name"].astype(str).str.strip()

print(df.head(3).to_string())

outfile = os.path.join(OUT, "extracted_uniprot.csv")
df.to_csv(outfile, index=False)
print(f"\nSaved main table: {len(df):,} rows → {outfile}")

# Build gene-symbol → UniProt lookup (one row per gene symbol)
rows = []
for _, row in df.iterrows():
    gnames = str(row.get("gene_names", "") or "")
    if not gnames or gnames == "nan":
        continue
    # Gene names may be space-separated (primary first, then synonyms)
    symbols = [g.strip() for g in gnames.split() if g.strip()]
    for sym in symbols:
        rows.append({"gene_symbol": sym.upper(), "uniprot_id": row["uniprot_id"]})

lookup = pd.DataFrame(rows).drop_duplicates(subset=["gene_symbol"])
lookup_file = os.path.join(OUT, "uniprot_gene_lookup.csv")
lookup.to_csv(lookup_file, index=False)
print(f"Saved gene lookup: {len(lookup):,} entries → {lookup_file}")
print("DONE.\n")
