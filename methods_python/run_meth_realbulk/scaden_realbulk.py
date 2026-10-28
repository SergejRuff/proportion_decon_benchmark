import os
import sys
import shutil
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
    "bulk_deconvolution/data/data_derived/real_bulk/h5ad_files"
)

TRAIN_PATH = DATA_ROOT / "train_data" / "pbmc_healthy_pb.h5ad"
TEST_DIR = DATA_ROOT / "test_data"

# Default: keep existing output files. Override with OVERWRITE=TRUE.
OVERWRITE = os.environ.get("OVERWRITE", "FALSE").strip().upper() == "TRUE"


def write_table(frame, path, **kwargs):
    """Preserve existing tables, including partially completed runs."""
    if Path(path).exists() and not OVERWRITE:
        return
    frame.to_csv(path, **kwargs)

RUN_LABEL = "realdata"

OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/scaden_realdata"
)

OUT_INTERMEDIATE = OUTPUT_ROOT / "intermediate"
OUT_MODEL = OUTPUT_ROOT / "models"
OUT_PRED = OUTPUT_ROOT / "predictions"
OUT_LOG = OUTPUT_ROOT / "logs"

for d in (OUTPUT_ROOT, OUT_INTERMEDIATE, OUT_MODEL, OUT_PRED, OUT_LOG):
    d.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1) Settings
# =============================================================================

VAR_CUTOFF = 0.1
BATCH_SIZE = 128
LEARNING_RATE = 0.0001
NUM_STEPS = 5000
SEED = 0
TRAIN_DATASETS = ""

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
            "No numeric proportion columns in the training .obs and no "
            "uns['cell_types']. Set CELLTYPES explicitly."
        )
    return list(numeric.columns)


def prepare_training_h5ad(train_path, out_path):
    """
    Load the pseudo-bulk training reference and write a Scaden-ready copy that
    has .uns['cell_types'] set. Returns the list of cell types.
    """
    adata = sc.read_h5ad(train_path)
    adata.var_names_make_unique()

    celltypes = infer_celltypes(adata)

    frac = adata.obs[celltypes].to_numpy(dtype=float)
    row_sums = frac.sum(axis=1)
    if not np.allclose(row_sums, 1.0, atol=0.05):
        warnings.warn(
            "Training .obs cell-type fractions do not all sum to ~1 "
            f"(min={row_sums.min():.3f}, max={row_sums.max():.3f}). "
            "Check that CELLTYPES/obs columns are the proportions."
        )

    adata.uns["cell_types"] = list(celltypes)

    if "ds" not in adata.obs.columns:
        adata.obs["ds"] = "pbmc_healthy_pb"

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
        index=adata.obs_names.astype(str),
        columns=adata.var_names.astype(str),
    )
    df = df.T
    df.index.name = "gene"
    write_table(df, out_txt, sep="\t")
    return list(adata.obs_names.astype(str))


def save_test_truth(test_path, out_file):
    """
    Save the cytometry ground truth from the test .obs, if present.
    Never used for training -- kept alongside for downstream scoring.
    """
    adata = sc.read_h5ad(test_path)

    truth = adata.obs.select_dtypes(include=[np.number]).copy()
    if truth.shape[1] == 0:
        return None

    truth.index = adata.obs_names.astype(str)
    write_table(truth, out_file, sep="\t")
    return list(truth.columns)


# =============================================================================
# 3) Per-test-file run
# =============================================================================

def run_one_test_file(train_h5ad, test_path, celltypes):
    test_path = Path(test_path)
    run_id = test_path.stem

    pred_file = OUT_PRED / f"{run_id}_scaden_{RUN_LABEL}_predictions.txt"
    if pred_file.exists() and not OVERWRITE:
        print(f"Skipping {run_id}: prediction exists: {pred_file}", flush=True)
        return {
            "run_label": RUN_LABEL, "test_file": str(test_path),
            "run_id": run_id, "prediction_file": str(pred_file),
            "status": "skipped",
        }


    print("\n" + "=" * 80, flush=True)
    print("Processing:", test_path, flush=True)
    print("=" * 80, flush=True)

    inter_dir = OUT_INTERMEDIATE / run_id
    inter_dir.mkdir(parents=True, exist_ok=True)

    model_dir = OUT_MODEL / run_id
    model_dir.mkdir(parents=True, exist_ok=True)

    truth_cols = save_test_truth(test_path, inter_dir / "cytometry_truth.tsv")
    if truth_cols is None:
        print("No numeric truth columns found in test .obs", flush=True)
    else:
        print("Cytometry truth columns:", truth_cols, flush=True)
        missing = [c for c in truth_cols if c not in celltypes]
        extra = [c for c in celltypes if c not in truth_cols]
        if missing:
            print("WARNING: truth cell types absent from reference:", missing, flush=True)
        if extra:
            print("NOTE: reference cell types absent from truth:", extra, flush=True)

    bulk_txt = inter_dir / f"{run_id}_bulk.txt"
    sample_names = h5ad_to_bulk_txt(test_path, bulk_txt)
    print("Wrote bulk txt:", bulk_txt, "| samples:", len(sample_names), flush=True)

    processed_path = inter_dir / "processed.h5ad"
    out_name = OUT_PRED / f"{run_id}_scaden_{RUN_LABEL}_predictions.txt"

    print("Scaden process", flush=True)
    processing(
        data_path=str(bulk_txt),
        training_data=str(train_h5ad),
        processed_path=str(processed_path),
        var_cutoff=VAR_CUTOFF,
    )

    print("Scaden train", flush=True)
    training(
        data_path=str(processed_path),
        train_datasets=TRAIN_DATASETS,
        model_dir=str(model_dir),
        batch_size=BATCH_SIZE,
        learning_rate=LEARNING_RATE,
        num_steps=NUM_STEPS,
        seed=SEED,
    )

    print("Scaden predict", flush=True)
    prediction(
        model_dir=str(model_dir),
        data_path=str(bulk_txt),
        out_name=str(out_name),
        seed=SEED,
    )
    print("Saved predictions:", out_name, flush=True)

    return {
        "run_label": RUN_LABEL,
        "train_file": str(train_h5ad),
        "test_file": str(test_path),
        "run_id": run_id,
        "bulk_txt": str(bulk_txt),
        "processed_file": str(processed_path),
        "model_dir": str(model_dir),
        "prediction_file": str(out_name),
        "n_test_samples": len(sample_names),
        "has_truth": truth_cols is not None,
        "var_cutoff": VAR_CUTOFF,
        "num_steps": NUM_STEPS,
    }


# =============================================================================
# 4) Main
# =============================================================================

def list_test_files():
    test_files = sorted(TEST_DIR.glob("*.h5ad"))
    if len(test_files) != 8:
        raise ValueError(f"Expected 8 real-bulk .h5ad files in {TEST_DIR}, found {len(test_files)}")
    if len(test_files) == 0:
        raise FileNotFoundError(f"No test .h5ad files found in: {TEST_DIR}")
    return test_files


def main():
    print("Overwrite existing:", OVERWRITE, flush=True)
    if not TRAIN_PATH.exists():
        raise FileNotFoundError(f"Training file not found: {TRAIN_PATH}")
    if not TEST_DIR.exists():
        raise FileNotFoundError(f"Test directory not found: {TEST_DIR}")

    test_files = list_test_files()

    if len(sys.argv) > 1:
        task_id = int(sys.argv[1])
    elif "SLURM_ARRAY_TASK_ID" in os.environ:
        task_id = int(os.environ["SLURM_ARRAY_TASK_ID"])
    else:
        task_id = None

    if task_id is None:
        selected = test_files
        tag = "all"
    else:
        if task_id < 0 or task_id >= len(test_files):
            raise IndexError(
                f"Task id {task_id} out of range: {len(test_files)} test files found."
            )
        selected = [test_files[task_id]]
        tag = f"task{task_id}"

    print("Run label:", RUN_LABEL, flush=True)
    print("Training file:", TRAIN_PATH, flush=True)
    print("Total test files:", len(test_files), flush=True)
    print("This task processes:", [str(p) for p in selected], flush=True)
    print("Output root:", OUTPUT_ROOT, flush=True)

    scaden_train_h5ad = OUT_INTERMEDIATE / f"scaden_train_{tag}.h5ad"
    celltypes = None

    summaries = []
    for test_path in selected:
        pred_file = OUT_PRED / f"{test_path.stem}_scaden_{RUN_LABEL}_predictions.txt"
        if celltypes is None and (OVERWRITE or not pred_file.exists()):
            celltypes = prepare_training_h5ad(TRAIN_PATH, scaden_train_h5ad)
            print("Prepared training data:", scaden_train_h5ad, flush=True)
            print("Cell types:", celltypes, flush=True)
        summaries.append(run_one_test_file(scaden_train_h5ad, test_path, celltypes))

    summary_df = pd.DataFrame(summaries)
    summary_file = OUT_LOG / f"run_summary_{tag}.tsv"
    write_table(summary_df, summary_file, sep="\t", index=False)

    print("\nFinished.", flush=True)
    print("Summary saved in:", summary_file, flush=True)


if __name__ == "__main__":
    main()
