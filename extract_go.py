"""
Step 2.6 — Extract Gene Ontology Terms and Relationships
Input:  go.owl  (OWL/RDF-XML format at root of D:/Bioinformatics)
Output: output/extracted_go_terms.csv
        output/extracted_go_relations.csv
Uses rdflib for RDF/OWL parsing.
"""

import os
import time
import pandas as pd
import rdflib
from rdflib.namespace import OWL, RDFS, RDF

from config import BASE, OUT

INFILE = os.path.join(BASE, "go.owl")

print("=" * 60)
print("STEP 2.6 — Gene Ontology Extraction (rdflib)")
print("=" * 60)
print(f"Reading: {INFILE}")
print("Note: OWL loading may take 1-5 minutes...")

t0 = time.time()
g = rdflib.Graph()
g.parse(INFILE, format="xml")
elapsed = time.time() - t0
print(f"RDF graph loaded in {elapsed:.1f}s — {len(g):,} triples")

if elapsed > 60:
    print("WARNING: OWL load took >60s — this is expected for large ontologies")

GO_NS = "http://purl.obolibrary.org/obo/GO_"
OBO_NS = "http://purl.obolibrary.org/obo/"
has_namespace = rdflib.URIRef("http://www.geneontology.org/formats/oboInOwl#hasOBONamespace")

print("Extracting GO terms...")
terms = []
for subj in g.subjects(RDF.type, OWL.Class):
    subj_str = str(subj)
    if not subj_str.startswith(GO_NS):
        continue
    go_id = subj_str.replace(OBO_NS, "").replace("_", ":")
    labels = list(g.objects(subj, RDFS.label))
    go_name = str(labels[0]) if labels else ""
    ns_vals = list(g.objects(subj, has_namespace))
    namespace = str(ns_vals[0]) if ns_vals else ""
    deprecated = list(g.objects(subj, OWL.deprecated))
    if deprecated and str(deprecated[0]).lower() == "true":
        continue
    terms.append({"go_id": go_id, "go_name": go_name, "namespace": namespace})

print(f"Terms extracted: {len(terms):,}")

print("Extracting GO relationships (is_a and part_of)...")
relations = []
for subj, pred, obj in g.triples((None, RDFS.subClassOf, None)):
    subj_str = str(subj)
    obj_str = str(obj)
    if not subj_str.startswith(GO_NS):
        continue
    if obj_str.startswith(GO_NS):
        relations.append({
            "source_go_id": subj_str.replace(OBO_NS, "").replace("_", ":"),
            "target_go_id": obj_str.replace(OBO_NS, "").replace("_", ":"),
            "relation_type": "is_a"
        })
    else:
        rest_type = list(g.objects(obj, RDF.type))
        if OWL.Restriction in rest_type:
            on_prop = list(g.objects(obj, OWL.onProperty))
            some_vals = list(g.objects(obj, OWL.someValuesFrom))
            if on_prop and some_vals:
                prop_uri = str(on_prop[0])
                tgt_str = str(some_vals[0])
                if "BFO_0000050" in prop_uri and tgt_str.startswith(GO_NS):
                    relations.append({
                        "source_go_id": subj_str.replace(OBO_NS, "").replace("_", ":"),
                        "target_go_id": tgt_str.replace(OBO_NS, "").replace("_", ":"),
                        "relation_type": "part_of"
                    })

print(f"Relationships extracted: {len(relations):,}")

terms_df = pd.DataFrame(terms)
rels_df = pd.DataFrame(relations)

terms_out = os.path.join(OUT, "extracted_go_terms.csv")
rels_out = os.path.join(OUT, "extracted_go_relations.csv")
terms_df.to_csv(terms_out, index=False)
rels_df.to_csv(rels_out, index=False)

print(f"\nSaved GO terms: {len(terms_df):,} → {terms_out}")
print(f"Saved GO relations: {len(rels_df):,} → {rels_out}")
print(f"Namespace breakdown:\n{terms_df['namespace'].value_counts().to_string()}")
print("DONE.\n")

