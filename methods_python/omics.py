"""
OmicsTweezer bulk deconvolution (cell-type fractions).

Same overall flow as the TAPE / DISSECT runners (loop over every test .h5ad,
train, predict proportions, save), but the method is OmicsTweezer
(Fry2024/OmicsTweezer; Cell Genomics 2025).

Two deviations from the stock OmicsTweezer `train_predict.train_predict`:

  1. No pseudobulk simulation. The stock helper calls
     `simulation.generate_simulated_data(reference, ...)` to build the source
     set. Here we instead use your already-simulated `train_bulk.h5ad`
     directly as the source (it already has per-cell-type proportions in
     `.obs`), so `generate_simulated_data` is never called.

  2. `scale=True` is applied (MinMax per gene, source and target separately),
     matching the stock helper's scaling branch.

Everything else mirrors the stock helper: the target gets dummy obs columns
for the cell types, and the final prediction is the mean of the three
OmicsTweezer ensemble models returned by `deconvolution.mian`.

Requirements: run from (or with PYTHONPATH pointing at) the cloned
OmicsTweezer repo, on a CUDA GPU (the OmicsTweezer model calls `.cuda()`
unconditionally).
"""

import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

import scanpy as sc
from sklearn.preprocessing import MinMaxScaler

# OmicsTweezer's deconvolution entry point (runs the 3-model ensemble).
from OmicsTweezer import deconvolution

warnings.filterwarnings("ignore")


# =============================================================================
# 0) Paths
# =============================================================================

DATA_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/data/data_derived/covid_immune_atlas/train_test_data"
)

TRAIN_PATH = DATA_ROOT / "train_bulk.h5ad"
TEST_DIR = DATA_ROOT / "test"

# Output root: sibling of the earlier dissect_covid folder. Created below.
OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/omics_cov"
)

OUT_PRED = OUTPUT_ROOT / "predictions"
OUT_PER_MODEL = OUTPUT_ROOT / "per_model"
OUT_LOG = OUTPUT_ROOT / "logs"

for d in (OUTPUT_ROOT, OUT_PRED, OUT_PER_MODEL, OUT_LOG):
    d.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1) Settings
# =============================================================================

SCALE = True          # MinMax scaling of source and target (per your request)
OT_WEIGHT = 1         # ratio of the optimal-transport loss (README default)
BATCH_SIZE = 128
EPOCHS = 30

# If train_bulk.uns has no 'cell_types', treat the numeric .obs columns as the
# per-cell-type proportions (same heuristic your TAPE script used).
CELLTYPE_UNS_KEY = "cell_types"


# =============================================================================
# 2) Helpers
# =============================================================================

def _densify(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def get_celltypes(train_adata):
    """Return the list of cell-type proportion columns for the source."""
    uns_ct = train_adata.uns.get(CELLTYPE_UNS_KEY, None)
    if uns_ct is not None and len(list(uns_ct)) > 0:
        return list(uns_ct)

    numeric = train_adata.obs.select_dtypes(include=[np.number])
    if numeric.shape[1] == 0:
        raise ValueError(
            "No numeric proportion columns found in train_bulk.h5ad .obs and "
            "no uns['cell_types']. Cannot determine cell types."
        )
    return list(numeric.columns)


def intersect_genes(train_adata, test_adata):
    """Subset both to shared genes, preserving the training gene order."""
    test_genes = set(map(str, test_adata.var_names))
    common = [g for g in map(str, train_adata.var_names) if g in test_genes]

    if len(common) == 0:
        raise ValueError("No intersecting genes between train and test.")

    train_sub = train_adata[:, common].copy()
    test_sub = test_adata[:, common].copy()
    return train_sub, test_sub, common


def attach_dummy_target_obs(test_sub, train_sub, celltypes):
    """
    Give the target the cell-type obs columns OmicsTweezer expects, by tiling
    the source obs to the target's number of rows (values are placeholders and
    do not affect the real prediction).
    """
    n = test_sub.n_obs
    reps = int(np.ceil(n / max(train_sub.n_obs, 1)))
    dummy = pd.concat([train_sub.obs] * reps, axis=0).iloc[:n].copy()
    dummy.index = test_sub.obs_names
    # Ensure the cell-type columns are present.
    for ct in celltypes:
        if ct not in dummy.columns:
            dummy[ct] = 0.0
    test_sub.obs = dummy
    return test_sub


def average_predictions(predict_output, index, columns):
    """Mean of the ensemble predictions -> a single proportions DataFrame."""
    # predict_output is a list/tuple of per-model DataFrames (3 by default).
    if isinstance(predict_output, (list, tuple)):
        frames = list(predict_output)
    else:
        frames = [predict_output]

    aligned = []
    for fr in frames:
        arr = np.asarray(fr)
        aligned.append(arr)
    mean_arr = sum(aligned) / len(aligned)

    mean_df = pd.DataFrame(mean_arr, columns=columns)
    mean_df.index = index

    # Renormalize rows to sum to 1 (guards against tiny drift).
    row_sums = mean_df.sum(axis=1).replace(0, np.nan)
    mean_df = mean_df.div(row_sums, axis=0).fillna(0.0)
    return mean_df, frames


# =============================================================================
# 3) Per-test-file run
# =============================================================================

def run_one_test_file(train_adata, test_path):
    test_path = Path(test_path)
    run_id = test_path.stem

    print("\n" + "=" * 80)
    print("Processing:", test_path)
    print("=" * 80)

    test_adata = sc.read_h5ad(test_path)
    test_adata.var_names_make_unique()

    # --- shared genes ----------------------------------------------------
    train_sub, test_sub, common = intersect_genes(train_adata, test_adata)
    print("Intersected gene number:", len(common))

    # --- cell types on the source ---------------------------------------
    celltypes = get_celltypes(train_sub)
    train_sub.uns[CELLTYPE_UNS_KEY] = list(celltypes)
    print("Cell types:", celltypes)

    # --- densify ---------------------------------------------------------
    train_sub.X = _densify(train_sub.X).astype(np.float32)
    test_sub.X = _densify(test_sub.X).astype(np.float32)

    # --- scaling (scale=True) -------------------------------------------
    if SCALE:
        print("MinMax scaling source and target")
        train_sub.X = MinMaxScaler().fit_transform(train_sub.X)
        test_sub.X = MinMaxScaler().fit_transform(test_sub.X)

    sample_names = list(test_sub.obs_names.astype(str))

    # --- dummy target obs (cell-type columns) ---------------------------
    test_sub = attach_dummy_target_obs(test_sub, train_sub, celltypes)

    # --- train + predict (3-model ensemble via OmicsTweezer) ------------
    print("Training + predicting with OmicsTweezer")
    predict_output, _ground_truth = deconvolution.mian(
        train_sub,
        test_sub,
        OT_WEIGHT,
        sep="\t",
        batch_size=BATCH_SIZE,
        epochs=EPOCHS,
    )

    pred, per_model_frames = average_predictions(
        predict_output, index=sample_names, columns=celltypes
    )

    # --- save ------------------------------------------------------------
    pred_file = OUT_PRED / f"{run_id}_omicstweezer_proportions.tsv"
    pred.to_csv(pred_file, sep="\t")
    print("Saved averaged proportions:", pred_file)

    per_model_dir = OUT_PER_MODEL / run_id
    per_model_dir.mkdir(parents=True, exist_ok=True)
    for i, fr in enumerate(per_model_frames):
        fr = pd.DataFrame(np.asarray(fr), columns=celltypes)
        fr.index = sample_names
        fr.to_csv(per_model_dir / f"model_{i}.tsv", sep="\t")

    return {
        "test_file": str(test_path),
        "prediction_file": str(pred_file),
        "n_train_samples": int(train_sub.n_obs),
        "n_test_samples": int(test_sub.n_obs),
        "n_genes": len(common),
        "n_celltypes": len(celltypes),
        "n_ensemble_models": len(per_model_frames),
        "scaled": SCALE,
        "ot_weight": OT_WEIGHT,
    }


# =============================================================================
# 4) Main loop
# =============================================================================

def main():
    if not TRAIN_PATH.exists():
        raise FileNotFoundError(f"Training file not found: {TRAIN_PATH}")
    if not TEST_DIR.exists():
        raise FileNotFoundError(f"Test directory not found: {TEST_DIR}")

    test_files = sorted(TEST_DIR.glob("*.h5ad"))
    if len(test_files) == 0:
        raise FileNotFoundError(f"No test .h5ad files found in: {TEST_DIR}")

    print("Training file:", TRAIN_PATH)
    print("Number of test files:", len(test_files))
    print("Output root:", OUTPUT_ROOT)

    train_adata = sc.read_h5ad(TRAIN_PATH)
    train_adata.var_names_make_unique()

    summaries = []
    for test_path in test_files:
        summaries.append(run_one_test_file(train_adata, test_path))

    summary_df = pd.DataFrame(summaries)
    summary_file = OUT_LOG / "run_summary.tsv"
    summary_df.to_csv(summary_file, sep="\t", index=False)

    print("\nFinished all test files.")
    print("Predictions saved in:", OUT_PRED)
    print("Per-model outputs saved in:", OUT_PER_MODEL)
    print("Summary saved in:", summary_file)


if __name__ == "__main__":
    main()