import os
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

# Default: preserve existing results. Set OVERWRITE=TRUE to rerun them.
OVERWRITE = os.environ.get("OVERWRITE", "FALSE").strip().upper() == "TRUE"


def write_table(frame, path, **kwargs):
    """Keep output files; append new seed records to existing progress logs."""
    path = Path(path)
    if path.exists() and not OVERWRITE:
        if path.name.startswith("run_summary"):
            try:
                previous = pd.read_csv(path, sep=kwargs.get("sep", "\t"))
            except Exception:
                print(f"Keeping unreadable existing summary: {path}")
                return
            if set(previous.columns) != set(frame.columns):
                print(f"Keeping existing summary with a different schema: {path}")
                return
            keys = [k for k in ("run_id", "test_file", "seed", "adaptation_mode", "status")
                    if k in frame.columns]
            if not keys:
                return
            old_keys = set(previous[keys].fillna("").astype(str).itertuples(index=False, name=None))
            new_keys = frame[keys].fillna("").astype(str).itertuples(index=False, name=None)
            pending = frame.loc[[key not in old_keys for key in new_keys], previous.columns]
            if not pending.empty:
                pending.to_csv(path, **dict(kwargs, mode="a", header=False))
        return
    frame.to_csv(path, **kwargs)


DATA_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/data/data_derived/covid_immune_atlas/train_test_data"
)

TRAIN_PATH = DATA_ROOT / "train_bulk.h5ad"
TEST_DIR = DATA_ROOT / "test"

OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/scaden_cov_10seeds"
)

OUT_INTERMEDIATE = OUTPUT_ROOT / "intermediate"
OUT_MODEL = OUTPUT_ROOT / "models"
OUT_PRED = OUTPUT_ROOT / "predictions"
OUT_LOG = OUTPUT_ROOT / "logs"

ARRAY_TASK_ID = os.environ.get("SLURM_ARRAY_TASK_ID", "")
SHARD_SUFFIX = f"_task{ARRAY_TASK_ID}" if ARRAY_TASK_ID else ""

for directory in (
    OUTPUT_ROOT,
    OUT_INTERMEDIATE,
    OUT_MODEL,
    OUT_PRED,
    OUT_LOG,
):
    directory.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1) Settings
# =============================================================================

VAR_CUTOFF = 0.1
BATCH_SIZE = 128
LEARNING_RATE = 0.0001
NUM_STEPS = 5000

# Ten independent Scaden runs per test dataset.
SEEDS = list(range(10))

TRAIN_DATASETS = ""

# Set explicitly to the cell-type proportion columns to override automatic
# inference from uns["cell_types"] or numeric obs columns.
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
    Load the already-simulated training bulk and write a Scaden-ready copy.
    """
    adata = sc.read_h5ad(train_path)
    adata.var_names_make_unique()

    celltypes = infer_celltypes(adata)

    fractions = adata.obs[celltypes].to_numpy(dtype=float)
    row_sums = fractions.sum(axis=1)

    if not np.allclose(row_sums, 1.0, atol=0.05):
        warnings.warn(
            "Training .obs cell-type fractions do not all sum to approximately "
            f"1 (min={row_sums.min():.3f}, max={row_sums.max():.3f}). "
            "Check that CELLTYPES or the inferred obs columns are proportions."
        )

    adata.uns["cell_types"] = list(celltypes)

    if "ds" not in adata.obs.columns:
        adata.obs["ds"] = "train_bulk"

    if OVERWRITE or not Path(out_path).exists():
        adata.write_h5ad(out_path)
    return list(celltypes)


def h5ad_to_bulk_txt(test_path, out_txt):
    """
    Convert samples x genes H5AD data to Scaden's genes x samples text format.
    """
    adata = sc.read_h5ad(test_path)
    adata.var_names_make_unique()

    expression = _densify(adata.X).astype(np.float32)

    bulk = pd.DataFrame(
        expression,
        index=adata.obs_names.astype(str),
        columns=adata.var_names.astype(str),
    ).T

    bulk.index.name = "gene"
    write_table(bulk, out_txt, sep="\t")

    return list(adata.obs_names.astype(str))


# =============================================================================
# 3) Per-test-file processing
# =============================================================================

def process_one_test_file(train_h5ad, test_path):
    """
    Process one target dataset once. The resulting processed file and bulk text
    are reused for all ten seeds.
    """
    test_path = Path(test_path)
    run_id = test_path.stem

    print("\n" + "=" * 80)
    print("Preparing:", test_path)
    print("=" * 80)

    intermediate_dir = OUT_INTERMEDIATE / run_id
    intermediate_dir.mkdir(parents=True, exist_ok=True)

    bulk_txt = intermediate_dir / f"{run_id}_bulk.txt"
    sample_names = h5ad_to_bulk_txt(test_path, bulk_txt)

    print("Wrote bulk txt:", bulk_txt)
    print("Number of target samples:", len(sample_names))

    processed_path = intermediate_dir / "processed.h5ad"

    print("Scaden process")
    if OVERWRITE or not processed_path.exists():
        processing(
            data_path=str(bulk_txt),
            training_data=str(train_h5ad),
            processed_path=str(processed_path),
            var_cutoff=VAR_CUTOFF,
        )

    return {
        "run_id": run_id,
        "test_file": str(test_path),
        "bulk_txt": bulk_txt,
        "processed_path": processed_path,
        "n_test_samples": len(sample_names),
    }


# =============================================================================
# 4) Per-seed training and prediction
# =============================================================================

def prediction_path(test_path, seed):
    return OUT_PRED / f"seed_{seed}" / f"{Path(test_path).stem}_scaden_predictions.txt"


def outputs_exist(test_path):
    return all(prediction_path(test_path, seed).exists() for seed in SEEDS)


def run_one_seed(processed, seed):
    run_id = processed["run_id"]
    if not OVERWRITE and prediction_path(run_id, seed).exists():
        print(f"Skipping {run_id}, seed {seed}: prediction already exists")
        return None
    seed_name = f"seed_{seed}"

    print("\n" + "-" * 80)
    print(f"Dataset: {run_id} | Seed: {seed}")
    print("-" * 80)

    model_dir = OUT_MODEL / seed_name / run_id

    # Replace model files only when explicitly requested.
    if model_dir.exists() and OVERWRITE:
        shutil.rmtree(model_dir)
    model_dir.mkdir(parents=True, exist_ok=True)

    prediction_dir = OUT_PRED / seed_name
    prediction_dir.mkdir(parents=True, exist_ok=True)

    prediction_file = (
        prediction_dir /
        f"{run_id}_scaden_predictions.txt"
    )

    print("Scaden train")
    required_models = ("m256", "m512", "m1024")

    model_complete = all(
        (model_dir / model / "genes.txt").is_file()
        and (model_dir / model / "saved_model.pb").is_file()
        for model in required_models
    )
    if OVERWRITE or not model_complete:
        training(
            data_path=str(processed["processed_path"]),
            train_datasets=TRAIN_DATASETS,
            model_dir=str(model_dir),
            batch_size=BATCH_SIZE,
            learning_rate=LEARNING_RATE,
            num_steps=NUM_STEPS,
            seed=int(seed),
        )

    print("Scaden predict")
    prediction(
        model_dir=str(model_dir),
        data_path=str(processed["bulk_txt"]),
        out_name=str(prediction_file),
        seed=int(seed),
    )

    print("Saved predictions:", prediction_file)

    return {
        "seed": int(seed),
        "test_file": processed["test_file"],
        "run_id": run_id,
        "bulk_txt": str(processed["bulk_txt"]),
        "processed_file": str(processed["processed_path"]),
        "model_dir": str(model_dir),
        "prediction_file": str(prediction_file),
        "n_test_samples": processed["n_test_samples"],
        "var_cutoff": VAR_CUTOFF,
        "batch_size": BATCH_SIZE,
        "learning_rate": LEARNING_RATE,
        "num_steps": NUM_STEPS,
    }


# =============================================================================
# 5) Main loop
# =============================================================================

def select_test_files(test_files):
    """Select one dataset per array task, keeping all seeds for that file."""
    if len(test_files) != 10:
        raise ValueError(f"Expected 10 pseudobulk files, found {len(test_files)}")
    if not ARRAY_TASK_ID:
        return test_files
    task_index = int(ARRAY_TASK_ID)
    if task_index < 0 or task_index >= len(test_files):
        raise IndexError(
            f"Array index {task_index} out of range for {len(test_files)} test files"
        )
    selected = test_files[task_index]
    print(f"Array task {task_index}: {selected.name} ({len(test_files)} files total)")
    return [selected]


def main():
    print("Overwrite:", OVERWRITE)
    if not TRAIN_PATH.exists():
        raise FileNotFoundError(f"Training file not found: {TRAIN_PATH}")

    if not TEST_DIR.exists():
        raise FileNotFoundError(f"Test directory not found: {TEST_DIR}")

    test_files = sorted(TEST_DIR.glob("*.h5ad"))

    if len(test_files) == 0:
        raise FileNotFoundError(f"No test .h5ad files found in: {TEST_DIR}")

    test_files = select_test_files(test_files)
    if not OVERWRITE:
        test_files = [p for p in test_files if not outputs_exist(p)]
    if not test_files:
        print("All selected seed predictions already exist; nothing to run.")
        return
    summary_file = OUT_LOG / f"run_summary{SHARD_SUFFIX}.tsv"

    print("Training file:", TRAIN_PATH)
    print("Number of test files:", len(test_files))
    print("Seeds:", SEEDS)
    print("Output root:", OUTPUT_ROOT)

    scaden_train_h5ad = OUT_INTERMEDIATE / f"scaden_train{SHARD_SUFFIX}.h5ad"
    celltypes = prepare_training_h5ad(TRAIN_PATH, scaden_train_h5ad)

    print("Prepared training data:", scaden_train_h5ad)
    print("Cell types:", celltypes)

    summaries = []

    for test_path in test_files:
        processed = process_one_test_file(
            train_h5ad=scaden_train_h5ad,
            test_path=test_path,
        )

        for seed in SEEDS:
            summary = run_one_seed(processed, seed)
            if summary is None:
                continue
            summaries.append(summary)

            # Update the summary after every completed run so progress is
            # retained if the job is interrupted.
            write_table(pd.DataFrame(summaries),
                summary_file,
                sep="\t",
                index=False,
            )

    print("\nFinished all test files and seeds.")
    print("Intermediate files in:", OUT_INTERMEDIATE)
    print("Models in:", OUT_MODEL)
    print("Predictions in:", OUT_PRED)
    print("Summary saved in:", summary_file)


if __name__ == "__main__":
    main()
