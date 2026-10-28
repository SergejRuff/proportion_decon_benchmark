

import os
import shutil
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

import anndata
import scanpy as sc


# =============================================================================
# IMPORTS -- Scaden entry points
# =============================================================================
_processing = None
_training = None
_prediction = None
_import_errors = []

try:
    from scaden.process import processing as _processing
except Exception as e:  # noqa: BLE001
    _import_errors.append(f"scaden.process.processing: {e}")

try:
    from scaden.train import training as _training
except Exception as e:  # noqa: BLE001
    _import_errors.append(f"scaden.train.training: {e}")

try:
    from scaden.predict import prediction as _prediction
except Exception as e:  # noqa: BLE001
    _import_errors.append(f"scaden.predict.prediction: {e}")

if _processing is None or _training is None or _prediction is None:
    raise ImportError(
        "Could not import Scaden's processing/training/prediction.\n"
        "Confirm the scaden package is installed and adjust the IMPORTS "
        "section if your version differs, e.g.:\n"
        "    from scaden.process import processing\n"
        "    from scaden.train import training\n"
        "    from scaden.predict import prediction\n\n"
        "Attempts:\n  " + "\n  ".join(_import_errors)
    )

processing = _processing
training = _training
prediction = _prediction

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

# Output root; all subfolders created below.
OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/scaden_cov"
)

OUT_INTERMEDIATE = OUTPUT_ROOT / "intermediate"
OUT_MODEL = OUTPUT_ROOT / "models"
OUT_PRED = OUTPUT_ROOT / "predictions"
OUT_LOG = OUTPUT_ROOT / "logs"

for d in (OUTPUT_ROOT, OUT_INTERMEDIATE, OUT_MODEL, OUT_PRED, OUT_LOG):
    d.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1) Settings (match the requested Scaden hyperparameters)
# =============================================================================

# Default: keep existing output files. Override with OVERWRITE=TRUE.
OVERWRITE = os.environ.get("OVERWRITE", "FALSE").strip().upper() == "TRUE"


def write_table(frame, path, **kwargs):
    """Preserve existing tables, including partially completed runs."""
    if Path(path).exists() and not OVERWRITE:
        return
    frame.to_csv(path, **kwargs)

VAR_CUTOFF = 0.1          # Scaden default gene variance cutoff
BATCH_SIZE = 128
LEARNING_RATE = 0.0001
NUM_STEPS = 5000
SEED = 0
TRAIN_DATASETS = ""       # "" -> use all datasets in the training file

# Set explicitly to the list of cell-type proportion columns to override the
# "numeric .obs columns" heuristic; leave None to infer.
CELLTYPES = None


# =============================================================================
# 2) Helpers
# =============================================================================

def _densify(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def infer_celltypes(train_adata):
    if CELLTYPES is not None:
        return list(CELLTYPES)

    uns_ct = train_adata.uns.get("cell_types", None)
    if uns_ct is not None and len(list(uns_ct)) > 0:
        return list(uns_ct)

    numeric = train_adata.obs.select_dtypes(include=[np.number])
    if numeric.shape[1] == 0:
        raise ValueError(
            "No numeric proportion columns in train_bulk.h5ad .obs and no "
            "uns['cell_types']. Set CELLTYPES explicitly."
        )
    return list(numeric.columns)


def prepare_training_h5ad(train_path, out_path):
    """
    Load the already-simulated training bulk and write a Scaden-ready copy that
    has .uns['cell_types'] set. Returns the list of cell types.
    """
    adata = sc.read_h5ad(train_path)
    adata.var_names_make_unique()

    celltypes = infer_celltypes(adata)

    # Sanity check: fractions should sum to ~1 per sample.
    frac = adata.obs[celltypes].to_numpy(dtype=float)
    row_sums = frac.sum(axis=1)
    if not np.allclose(row_sums, 1.0, atol=0.05):
        warnings.warn(
            "Training .obs cell-type fractions do not all sum to ~1 "
            f"(min={row_sums.min():.3f}, max={row_sums.max():.3f}). "
            "Check that CELLTYPES/obs columns are the proportions."
        )

    adata.uns["cell_types"] = list(celltypes)

    # Scaden expects a 'ds' (dataset) column to group training samples.
    if "ds" not in adata.obs.columns:
        adata.obs["ds"] = "train_bulk"

    if OVERWRITE or not Path(out_path).exists():
        adata.write_h5ad(out_path)
    return list(celltypes)


def h5ad_to_bulk_txt(test_path, out_txt):
    """
    Convert a test .h5ad (samples x genes) to Scaden's bulk format:
    a tab-separated txt with genes in rows and samples in columns.
    """
    adata = sc.read_h5ad(test_path)
    adata.var_names_make_unique()

    x = _densify(adata.X).astype(np.float32)
    df = pd.DataFrame(
        x,
        index=adata.obs_names.astype(str),   # samples
        columns=adata.var_names.astype(str),  # genes
    )
    # genes in rows, samples in columns
    df = df.T
    df.index.name = "gene"
    write_table(df, out_txt, sep="\t")
    return list(adata.obs_names.astype(str))


# =============================================================================
# 3) Per-test-file run
# =============================================================================

def prediction_path(test_path):
    run_id = Path(test_path).stem
    return OUT_PRED / f"{run_id}_scaden_predictions.txt"


def outputs_exist(test_path):
    return prediction_path(test_path).is_file()


def run_one_test_file(train_h5ad, test_path):
    test_path = Path(test_path)
    run_id = test_path.stem

    if not OVERWRITE and outputs_exist(test_path):
        print(f"Skipping {run_id}: predictions already exist.", flush=True)
        return {
            "test_file": str(test_path),
            "prediction_file": str(prediction_path(test_path)),
            "status": "skipped",
        }

    print("\n" + "=" * 80)
    print("Processing:", test_path)
    print("=" * 80)

    inter_dir = OUT_INTERMEDIATE / run_id
    inter_dir.mkdir(parents=True, exist_ok=True)

    model_dir = OUT_MODEL / run_id
    model_dir.mkdir(parents=True, exist_ok=True)

    # --- convert test bulk to Scaden txt (genes x samples) ---------------
    bulk_txt = inter_dir / f"{run_id}_bulk.txt"
    sample_names = h5ad_to_bulk_txt(test_path, bulk_txt)
    print("Wrote bulk txt:", bulk_txt, "| samples:", len(sample_names))

    processed_path = inter_dir / "processed.h5ad"
    out_name = prediction_path(test_path)

    # --- 1) process ------------------------------------------------------
    print("Scaden process")
    processing(
        data_path=str(bulk_txt),
        training_data=str(train_h5ad),
        processed_path=str(processed_path),
        var_cutoff=VAR_CUTOFF,
    )

    # --- 2) train --------------------------------------------------------
    print("Scaden train")
    training(
        data_path=str(processed_path),
        train_datasets=TRAIN_DATASETS,
        model_dir=str(model_dir),
        batch_size=BATCH_SIZE,
        learning_rate=LEARNING_RATE,
        num_steps=NUM_STEPS,
        seed=SEED,
    )

    # --- 3) predict ------------------------------------------------------
    print("Scaden predict")
    prediction(
        model_dir=str(model_dir),
        data_path=str(bulk_txt),
        out_name=str(out_name),
        seed=SEED,
    )
    print("Saved predictions:", out_name)

    return {
        "test_file": str(test_path),
        "bulk_txt": str(bulk_txt),
        "processed_file": str(processed_path),
        "model_dir": str(model_dir),
        "prediction_file": str(out_name),
        "n_test_samples": len(sample_names),
        "var_cutoff": VAR_CUTOFF,
        "num_steps": NUM_STEPS,
    }


# =============================================================================
# 4) Main loop
# =============================================================================

def main():
    print("Overwrite existing:", OVERWRITE, flush=True)
    if not TRAIN_PATH.exists():
        raise FileNotFoundError(f"Training file not found: {TRAIN_PATH}")
    if not TEST_DIR.exists():
        raise FileNotFoundError(f"Test directory not found: {TEST_DIR}")

    test_files = sorted(TEST_DIR.glob("*.h5ad"))
    if len(test_files) == 0:
        raise FileNotFoundError(f"No test .h5ad files found in: {TEST_DIR}")

    # Zero-based task index, matching --array=0-9. No index runs all files.
    task_arg = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("SLURM_ARRAY_TASK_ID")
    task_tag = ""
    if task_arg is not None:
        task_id = int(task_arg)
        if task_id < 0 or task_id >= len(test_files):
            raise IndexError(
                f"Array index {task_id} out of range for {len(test_files)} test files."
            )
        test_files = [test_files[task_id]]
        task_tag = f"_task{task_id}"
        print(f"Array task {task_id}: {test_files[0].name}")
    else:
        print("No array index set, processing all test files sequentially")

    print("Training file:", TRAIN_PATH)
    print("Number of test files:", len(test_files))
    print("Output root:", OUTPUT_ROOT)

    if not OVERWRITE:
        pending = []
        for test_path in test_files:
            if outputs_exist(test_path):
                print(f"Skipping {test_path.stem}: predictions already exist.", flush=True)
            else:
                pending.append(test_path)
        test_files = pending
    if not test_files:
        print("All selected predictions already exist; nothing to run.", flush=True)
        return

    # Each task prepares its own copy to avoid concurrent HDF5 writes.
    scaden_train_h5ad = OUT_INTERMEDIATE / f"scaden_train{task_tag}.h5ad"
    celltypes = prepare_training_h5ad(TRAIN_PATH, scaden_train_h5ad)
    print("Prepared training data:", scaden_train_h5ad)
    print("Cell types:", celltypes)

    summaries = []
    for test_path in test_files:
        summaries.append(run_one_test_file(scaden_train_h5ad, test_path))

    summary_df = pd.DataFrame(summaries)
    summary_file = OUT_LOG / f"run_summary{task_tag}.tsv"
    write_table(summary_df, summary_file, sep="\t", index=False)

    print("\nFinished selected test files.")
    print("Intermediate files in:", OUT_INTERMEDIATE)
    print("Models in:", OUT_MODEL)
    print("Predictions in:", OUT_PRED)
    print("Summary saved in:", summary_file)


if __name__ == "__main__":
    main()
