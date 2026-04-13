"""
Step 2.4 — Extract STRING Protein-Protein Interactions (Human)
Input:  9606.protein.links.v12.0.txt.gz  (space-separated, has header)
Output: output/extracted_string_ppi.csv
Filter: combined_score >= 700 (high confidence)
"""

import pandas as pd
import os

from config import BASE, OUT

INFILE = os.path.join(BASE, "9606.protein.links.v12.0.txt.gz")
SCORE_THRESHOLD = 700

print("=" * 60)
print("STEP 2.4 — STRING PPI Extraction")
print("=" * 60)
print(f"Reading: {INFILE}")

df = pd.read_csv(
    INFILE,
    sep=" ",
    compression="gzip",
    low_memory=False
)

print(f"Rows loaded (raw): {len(df):,}")
print(f"Score range: {df['combined_score'].min()} – {df['combined_score'].max()}")
print(f"Columns: {list(df.columns)}")

# Filter by confidence score
before = len(df)
df = df[df["combined_score"] >= SCORE_THRESHOLD]
print(f"Rows with combined_score >= {SCORE_THRESHOLD}: {len(df):,}  (dropped {before - len(df):,})")

# Strip the "9606." prefix from protein IDs for cleaner downstream mapping
df["protein1_clean"] = df["protein1"].str.replace("9606.", "", regex=False)
df["protein2_clean"] = df["protein2"].str.replace("9606.", "", regex=False)

print(df.head(3).to_string())

outfile = os.path.join(OUT, "extracted_string_ppi.csv")
df.to_csv(outfile, index=False)
print(f"\nSaved {len(df):,} rows → {outfile}")
print("DONE.\n")
