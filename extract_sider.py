"""
Step 2.8 — Extract SIDER Side Effects
Input:  meddra_all_se.tsv.gz  (tab-separated, NO header)
Output: output/extracted_sider.csv
Filter: meddra_type == 'PT' (preferred terms only)
"""

import pandas as pd
import os

from config import BASE, OUT

INFILE = os.path.join(BASE, "meddra_all_se.tsv.gz")

COLUMNS = [
    "flat_compound_id",
    "stereo_compound_id",
    "umls_id_label",
    "meddra_type",
    "umls_id_meddra",
    "side_effect_name"
]

print("=" * 60)
print("STEP 2.8 — SIDER Side Effects Extraction")
print("=" * 60)
print(f"Reading: {INFILE}")

df = pd.read_csv(
    INFILE,
    sep="\t",
    header=None,
    names=COLUMNS,
    compression="gzip",
    low_memory=False
)

print(f"Rows loaded (raw): {len(df):,}")
print(f"meddra_type distribution:\n{df['meddra_type'].value_counts().to_string()}")

# Filter to Preferred Terms only (avoids LLT duplicates)
before = len(df)
df = df[df["meddra_type"] == "PT"]
print(f"Rows after PT filter: {len(df):,}  (dropped {before - len(df):,})")

# Strip whitespace
for col in ["flat_compound_id", "stereo_compound_id", "umls_id_meddra", "side_effect_name"]:
    df[col] = df[col].astype(str).str.strip()

# Drop rows with null side_effect_name
before = len(df)
df = df.dropna(subset=["side_effect_name"])
df = df[df["side_effect_name"] != "nan"]
print(f"Rows after dropping null side_effect_name: {len(df):,}  (dropped {before - len(df):,})")

print(df.head(3).to_string())

outfile = os.path.join(OUT, "extracted_sider.csv")
df.to_csv(outfile, index=False)
print(f"\nSaved {len(df):,} rows → {outfile}")
print("DONE.\n")
