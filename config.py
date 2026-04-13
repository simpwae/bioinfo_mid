"""
config.py — Centralized path configuration for the ToxicoKG pipeline.

To move the project to a different directory, update BASE here only.
All pipeline scripts import BASE and OUT from this module.
"""

import os

# ── Root project directory ──────────────────────────────────────────────────
BASE = r"D:\Bioinformatics"

# ── Output directory for all generated files ────────────────────────────────
OUT = os.path.join(BASE, "output")

# Ensure output directory exists on import
os.makedirs(OUT, exist_ok=True)
