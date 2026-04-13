"""
run_pipeline.py — ToxicoKG full pipeline orchestrator.

Runs every stage in dependency order. Stop on first failure.

Usage:
    python run_pipeline.py              # full pipeline
    python run_pipeline.py --from 2    # start from stage 2 (skips Stage 1 extractions)
    python run_pipeline.py --only 4    # run a single stage by number
"""

import subprocess
import sys
import os
import argparse

from config import BASE

PYTHON = sys.executable

# Pipeline stages: (stage_number, label, script_filename)
# Stage 1 scripts are independent of each other; all later stages are sequential.
STAGES = [
    (1,  "Extract CTD Chem-Disease",       "extract_ctd_chem_disease.py"),
    (1,  "Extract CTD Chem-Gene",          "extract_ctd_chem_gene.py"),
    (1,  "Extract ChEMBL",                 "extract_chembl.py"),
    (1,  "Extract STRING PPI",             "extract_string_ppi.py"),
    (1,  "Extract UniProt",                "extract_uniprot.py"),
    (1,  "Extract SIDER",                  "extract_sider.py"),
    (1,  "Extract GO",                     "extract_go.py"),
    (1,  "Extract ChEBI (optional ~20 min)", "extract_chebi.py"),
    (1,  "Extract DisGeNET (optional)",    "extract_disgenet.py"),
    (1,  "Extract Reactome (optional)",    "extract_reactome.py"),
    (2,  "ID Harmonization",               "harmonize_ids.py"),
    (3,  "Build Nodes",                    "build_nodes.py"),
    (3,  "Build Edges",                    "build_edges.py"),
    (4,  "Assemble Knowledge Graph",       "build_knowledge_graph.py"),
    (5,  "Visualize KG",                   "visualize_kg.py"),
    (6,  "Validate KG",                    "validate_kg.py"),
]


def run_script(label, script, stage_num):
    script_path = os.path.join(BASE, script)
    if not os.path.isfile(script_path):
        print(f"  [SKIP] {script} not found — skipping.")
        return
    print(f"\n{'=' * 65}")
    print(f"  Stage {stage_num} — {label}")
    print(f"  Script : {script}")
    print(f"{'=' * 65}")
    result = subprocess.run([PYTHON, script_path], cwd=BASE)
    if result.returncode != 0:
        print(f"\n[ERROR] {script} exited with code {result.returncode}. Pipeline aborted.")
        sys.exit(result.returncode)


def main():
    parser = argparse.ArgumentParser(description="ToxicoKG pipeline runner")
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--from", dest="from_stage", type=int, metavar="N",
        help="Start from stage N (skip earlier stages)",
    )
    group.add_argument(
        "--only", dest="only_stage", type=int, metavar="N",
        help="Run only stage N scripts",
    )
    args = parser.parse_args()

    print("=" * 65)
    print("  ToxicoKG — Knowledge Graph Pipeline")
    print(f"  Base directory : {BASE}")
    print("=" * 65)

    for stage_num, label, script in STAGES:
        if args.only_stage is not None and stage_num != args.only_stage:
            continue
        if args.from_stage is not None and stage_num < args.from_stage:
            continue
        run_script(label, script, stage_num)

    print("\n" + "=" * 65)
    print("  Pipeline completed successfully.")
    print("=" * 65)


if __name__ == "__main__":
    main()
