"""
Step 2.7 — Extract ChEBI Chemical Ontology Terms and Hierarchy
Input:  chebi.owl/chebi.owl  (OWL/RDF-XML format — D:/Bioinformatics/)
Output: output/extracted_chebi_terms.csv
        output/extracted_chebi_hierarchy.csv
Uses rdflib for streaming; capped at 200k terms to avoid memory issues.
"""

import os
import time
import pandas as pd
import rdflib
from rdflib.namespace import OWL, RDFS, RDF

from config import BASE, OUT

INFILE = os.path.join(BASE, "chebi.owl", "chebi.owl")
MAX_TERMS = 200_000

print("=" * 60)
print("STEP 2.7 — ChEBI Ontology Extraction")
print("=" * 60)
print(f"Reading: {INFILE}")
print(f"Term cap: {MAX_TERMS:,}")
print("Note: ChEBI OWL is large (~500MB) — this may take 10-20 minutes...")

t0 = time.time()
g = rdflib.Graph()
g.parse(INFILE, format="xml")
elapsed = time.time() - t0
print(f"RDF graph loaded in {elapsed:.1f}s — {len(g):,} triples")

if elapsed > 120:
    print("WARNING: Load took >2 minutes. Continuing...")

CHEBI_NS = "http://purl.obolibrary.org/obo/CHEBI_"
OBO_NS = "http://purl.obolibrary.org/obo/"

print("Extracting ChEBI terms...")
terms = []
seen = set()
count = 0

for subj in g.subjects(RDF.type, OWL.Class):
    subj_str = str(subj)
    if not subj_str.startswith(CHEBI_NS):
        continue
    if subj_str in seen:
        continue
    seen.add(subj_str)

    chebi_id = subj_str.replace(OBO_NS, "").replace("_", ":")

    labels = list(g.objects(subj, RDFS.label))
    chebi_name = str(labels[0]) if labels else ""

    # Skip obsolete
    deprecated = list(g.objects(subj, OWL.deprecated))
    if deprecated and str(deprecated[0]).lower() == "true":
        continue

    terms.append({"chebi_id": chebi_id, "chebi_name": chebi_name})
    count += 1

    if count >= MAX_TERMS:
        print(f"WARNING: Reached term cap ({MAX_TERMS:,}). Truncating.")
        break

print(f"Terms extracted: {len(terms):,}")

# Extract is_a hierarchy (subClassOf between CHEBI terms)
print("Extracting ChEBI subClassOf hierarchy...")
relations = []
for subj, pred, obj in g.triples((None, RDFS.subClassOf, None)):
    subj_str = str(subj)
    obj_str = str(obj)
    if subj_str.startswith(CHEBI_NS) and obj_str.startswith(CHEBI_NS):
        relations.append({
            "child_chebi_id": subj_str.replace(OBO_NS, "").replace("_", ":"),
            "parent_chebi_id": obj_str.replace(OBO_NS, "").replace("_", ":"),
            "relation_type": "is_a"
        })

print(f"Hierarchy relations extracted: {len(relations):,}")

terms_df = pd.DataFrame(terms)
rels_df = pd.DataFrame(relations)

terms_out = os.path.join(OUT, "extracted_chebi_terms.csv")
rels_out = os.path.join(OUT, "extracted_chebi_hierarchy.csv")

terms_df.to_csv(terms_out, index=False)
rels_df.to_csv(rels_out, index=False)

print(f"\nSaved ChEBI terms: {len(terms_df):,} → {terms_out}")
print(f"Saved ChEBI hierarchy: {len(rels_df):,} → {rels_out}")
print("DONE.\n")
