#!/usr/bin/env python3
"""Scaden deconvolution pipeline for the COVID dataset."""

import subprocess
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────
SC_DIR      = Path("/home/ag_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/scaden_input_cpm")
BULK_RAW    = Path("/home/ag_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all/scaden_input_bulk")
MODEL_DIR   = SC_DIR / "model"
OUTPUT_DIR  = Path("/home/ag_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/scaden_output_20Mär2026")

# ── Parameters ─────────────────────────────────────────────────────────
NUM_SAMPLES      = 3000
CELLS_PER_SAMPLE = 500
TRAIN_STEPS      = 5000


def run(cmd: list[str]) -> None:
    print(f"$ {' '.join(cmd)}")
    subprocess.run(cmd, check=True)


# ── 1. Simulate pseudobulk ─────────────────────────────────────────────
print("\n[1] Simulate pseudobulk")
if (SC_DIR / "sc.h5ad").exists():
    print("    sc.h5ad exists — skipping")
else:
    run([
        "scaden", "simulate",
        "--data", str(SC_DIR),
        "--out", str(SC_DIR),
        "--n_samples", str(NUM_SAMPLES),
        "--cells", str(CELLS_PER_SAMPLE),
        "--data-format", "txt"
    ])

# ── 2. Process training data ───────────────────────────────────────────
print("\n[2] Process training data")
first_bulk = sorted(BULK_RAW.glob("*.txt"))[0]
processed = SC_DIR / "processed_train.h5ad"

run([
    "scaden", "process",
    str(SC_DIR / "sc.h5ad"),
    str(first_bulk),
    "--processed_path", str(processed)
])

# ── 3. Train ───────────────────────────────────────────────────────────
print("\n[3] Train model")
MODEL_DIR.mkdir(parents=True, exist_ok=True)

run([
    "scaden", "train",
    str(processed),
    "--steps", str(TRAIN_STEPS),
    "--model_dir", str(MODEL_DIR)
])

# ── 4. Predict ─────────────────────────────────────────────────────────
print("\n[4] Predict")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

for bulk in sorted(BULK_RAW.glob("*.txt")):
    out = OUTPUT_DIR / f"{bulk.stem}_scaden_predictions.txt"
    run([
        "scaden", "predict",
        str(bulk),
        "--model_dir", str(MODEL_DIR),
        "--outname", str(out)
    ])

print(f"\nDone. Results in {OUTPUT_DIR}")


# python run_scaden_covid.py
# python run_scaden_dengue.py