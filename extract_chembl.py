"""
Step 2.3 — Extract ChEMBL Chemical Representations
Input:  chembl_36_chemreps.txt.gz  (tab-separated, has header)
Output: output/extracted_chembl.csv
Strategy: chunked reading (100k rows at a time) to handle large file
"""

import pandas as pd
import os

from config import BASE, OUT

INFILE = os.path.join(BASE, "chembl_36_chemreps.txt.gz")
CHUNKSIZE = 100_000

print("=" * 60)
print("STEP 2.3 — ChEMBL Chemical Representations Extraction")
print("=" * 60)
print(f"Reading (chunked, {CHUNKSIZE:,} rows/chunk): {INFILE}")

chunks = []
total_raw = 0

try:
    reader = pd.read_csv(
        INFILE,
        sep="\t",
        compression="gzip",
        chunksize=CHUNKSIZE,
        low_memory=False
    )

    for i, chunk in enumerate(reader):
        total_raw += len(chunk)
        # Drop rows with null inchi_key (needed for cross-referencing)
        chunk = chunk.dropna(subset=["standard_inchi_key"])
        # Keep only needed columns
        keep = ["chembl_id", "canonical_smiles", "standard_inchi", "standard_inchi_key"]
        keep = [c for c in keep if c in chunk.columns]
        chunk = chunk[keep]
        chunks.append(chunk)
        print(f"  Chunk {i+1}: {len(chunk):,} valid rows (after dropping null InChIKey)")

except Exception as e:
    print(f"ERROR reading ChEMBL file: {e}")
    raise

df = pd.concat(chunks, ignore_index=True)
print(f"\nTotal rows loaded (raw): {total_raw:,}")

# Deduplicate on chembl_id
before = len(df)
df = df.drop_duplicates(subset=["chembl_id"])
print(f"After dedup on chembl_id: {len(df):,}  (dropped {before - len(df):,})")

# Strip whitespace
df["chembl_id"] = df["chembl_id"].astype(str).str.strip()
df["standard_inchi_key"] = df["standard_inchi_key"].astype(str).str.strip()

print(df.head(3).to_string())

outfile = os.path.join(OUT, "extracted_chembl.csv")
df.to_csv(outfile, index=False)
print(f"\nSaved {len(df):,} rows → {outfile}")
print("DONE.\n")
