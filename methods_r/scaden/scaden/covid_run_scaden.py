#!/usr/bin/env python3
"""Scaden deconvolution pipeline for the COVID dataset."""

import subprocess
from pathlib import Path

import pandas as pd
import scanpy as sc

# ── Paths ──────────────────────────────────────────────────────────────
SC_DIR      = Path("/home/ag_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/scaden_input")
BULK_RAW    = Path("/home/ag_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all/scaden_input_bulk")
BULK_CPM    = BULK_RAW / "cpm_normalized"
MODEL_DIR   = SC_DIR / "model"
OUTPUT_DIR  = Path("/home/ag_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/scaden_output_20Mär2026")

# ── Parameters ─────────────────────────────────────────────────────────
NUM_SAMPLES     = 1000
CELLS_PER_SAMPLE = 100
TRAIN_STEPS     = 5000


def run(cmd: list[str]) -> None:
    print(f"$ {' '.join(cmd)}")
    r = subprocess.run(cmd, check=True)


# ── 1. Simulate pseudobulk ─────────────────────────────────────────────
print("\n[1] Simulate pseudobulk")
if (SC_DIR / "sc.h5ad").exists():
    print("    sc.h5ad exists — skipping")
else:
    run(["scaden", "simulate",
         "--data", str(SC_DIR),
         "--out", str(SC_DIR),
         "--n_samples", str(NUM_SAMPLES),
         "--cells", str(CELLS_PER_SAMPLE),
         "--data-format", "txt"])

# ── 2. CPM-normalize pseudobulk ────────────────────────────────────────
print("\n[2] CPM-normalize pseudobulk")
adata = sc.read_h5ad(SC_DIR / "sc.h5ad")
sc.pp.normalize_total(adata, target_sum=1e6)
adata.write_h5ad(SC_DIR / "sc_cpm.h5ad")

# ── 3. CPM-normalize bulk files ────────────────────────────────────────
print("\n[3] CPM-normalize bulk files")
BULK_CPM.mkdir(parents=True, exist_ok=True)
for f in sorted(BULK_RAW.glob("*.txt")):
    df = pd.read_csv(f, sep="\t", index_col=0)
    cpm = df.div(df.sum(axis=0), axis=1) * 1e6
    cpm.to_csv(BULK_CPM / f.name, sep="\t")
    print(f"    {f.name}")

# ── 4. Process training data ───────────────────────────────────────────
print("\n[4] Process training data")
first_bulk = sorted(BULK_CPM.glob("*.txt"))[0]
processed = SC_DIR / "processed_train.h5ad"
run(["scaden", "process",
     str(SC_DIR / "sc_cpm.h5ad"),
     str(first_bulk),
     "--processed_path", str(processed)])

# ── 5. Train ───────────────────────────────────────────────────────────
print("\n[5] Train model")
MODEL_DIR.mkdir(parents=True, exist_ok=True)
run(["scaden", "train",
     str(processed),
     "--steps", str(TRAIN_STEPS),
     "--model_dir", str(MODEL_DIR)])

# ── 6. Predict ─────────────────────────────────────────────────────────
print("\n[6] Predict")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
for bulk in sorted(BULK_CPM.glob("*.txt")):
    out = OUTPUT_DIR / f"{bulk.stem}_scaden_predictions.txt"
    run(["scaden", "predict",
         str(bulk),
         "--model_dir", str(MODEL_DIR),
         "--outname", str(out)])

print(f"\nDone. Results in {OUTPUT_DIR}")


# python run_scaden_dengue.py
# python run_scaden_covid.py