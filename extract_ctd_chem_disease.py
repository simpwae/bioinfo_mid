"""
Step 2.1 — Extract CTD Chemicals-Diseases
Input:  CTD_chemicals_diseases.csv  (29 # comment lines, no header row)
Output: output/extracted_ctd_chem_disease.csv
"""

import pandas as pd
import os

from config import BASE, OUT

COLUMNS = [
    "ChemicalName", "ChemicalID", "CasRN", "DiseaseName", "DiseaseID",
    "DirectEvidence", "InferenceGeneSymbol", "InferenceScore", "OmimIDs", "PubMedIDs"
]

INFILE = os.path.join(BASE, "CTD_chemicals_diseases.csv")

print("=" * 60)
print("STEP 2.1 — CTD Chemicals-Diseases Extraction")
print("=" * 60)
print(f"Reading: {INFILE}")

df = pd.read_csv(
    INFILE,
    comment="#",
    header=None,
    names=COLUMNS,
    low_memory=False
)

print(f"Rows loaded (raw): {len(df):,}")
print(df.head(3).to_string())

# Keep only curated DirectEvidence rows (marker/mechanism, therapeutic, causal).
# These are verified, PubMed-backed associations. Inferred rows are excluded to keep
# the dataset scientifically rigorous and computationally manageable (~109K rows).
before = len(df)
valid_evidence = {"therapeutic", "marker/mechanism", "causal"}
df = df[df["DirectEvidence"].astype(str).str.strip().str.lower().isin(valid_evidence)]
print(f"Rows after DirectEvidence-only filter: {len(df):,}  (dropped {before - len(df):,})")
print(f"DirectEvidence breakdown:\n{df['DirectEvidence'].value_counts().to_string()}")

# Strip whitespace
for col in ["ChemicalName", "ChemicalID", "CasRN", "DiseaseName", "DiseaseID"]:
    df[col] = df[col].astype(str).str.strip()

# Normalize DiseaseID — strip leading spaces
df["DiseaseID"] = df["DiseaseID"].str.replace(r"\s+", "", regex=True)

# Normalize ChemicalID
df["ChemicalID"] = df["ChemicalID"].str.strip()

outfile = os.path.join(OUT, "extracted_ctd_chem_disease.csv")
df.to_csv(outfile, index=False)
print(f"\nSaved {len(df):,} rows → {outfile}")
print("DONE.\n")
