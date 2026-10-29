#!/usr/bin/env python3

import os

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")

import random
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import torch
import torch.backends.cudnn as cudnn
from sklearn.preprocessing import MinMaxScaler

from OmicsTweezer import deconvolution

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
    "bulk_deconvolution/output/omics_cov_10seeds"
)

OUT_PRED = OUTPUT_ROOT / "predictions"
OUT_PER_MODEL = OUTPUT_ROOT / "per_model"
OUT_LOG = OUTPUT_ROOT / "logs"

ARRAY_TASK_ID = os.environ.get("SLURM_ARRAY_TASK_ID", "")
SHARD_SUFFIX = f"_task{ARRAY_TASK_ID}" if ARRAY_TASK_ID else ""

for directory in (OUTPUT_ROOT, OUT_PRED, OUT_PER_MODEL, OUT_LOG):
    directory.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1) Settings
# =============================================================================

SCALE = True
OT_WEIGHT = 1
BATCH_SIZE = 128
EPOCHS = 30
DEVICE = None

CELLTYPE_UNS_KEY = "cell_types"

ARCHITECTURE_ORDER = ["m256", "m512", "m1024"]

SEEDS = list(range(2021, 2031))

CONTINUE_ON_ERROR = True


# =============================================================================
# 2) Reproducibility
# =============================================================================

def set_seed(seed: int) -> None:
    """Set Python, NumPy, CPU, and CUDA random seeds."""
    seed = int(seed)

    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)

    if torch.cuda.is_available():
        torch.cuda.manual_seed(seed)
        torch.cuda.manual_seed_all(seed)

    cudnn.deterministic = True
    cudnn.benchmark = False

    torch.use_deterministic_algorithms(True, warn_only=True)


# =============================================================================
# 3) Data helpers
# =============================================================================

def _densify(x):
    """Convert a sparse or dense matrix to a NumPy array."""
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def get_celltypes(train_adata):
    """Extract cell-type names from AnnData.uns or numeric obs columns."""
    uns_celltypes = train_adata.uns.get(CELLTYPE_UNS_KEY)

    if uns_celltypes is not None:
        celltypes = list(uns_celltypes)
        if len(celltypes) > 0:
            return [str(celltype) for celltype in celltypes]

    numeric_obs = train_adata.obs.select_dtypes(include=[np.number])

    if numeric_obs.shape[1] == 0:
        raise ValueError(
            "No numeric proportion columns were found in train_bulk.h5ad .obs "
            "and no non-empty uns['cell_types'] entry is available."
        )

    return [str(column) for column in numeric_obs.columns]


def intersect_genes(train_adata, test_adata):
    """Subset source and target to common genes in training-gene order."""
    test_genes = set(map(str, test_adata.var_names))

    common_genes = [
        gene
        for gene in map(str, train_adata.var_names)
        if gene in test_genes
    ]

    if len(common_genes) == 0:
        raise ValueError(
            "No intersecting genes were found between training and test data. "
            f"train {train_adata.shape} var[:3]={list(train_adata.var_names[:3])} | "
            f"test {test_adata.shape} var[:3]={list(test_adata.var_names[:3])}"
        )

    train_sub = train_adata[:, common_genes].copy()
    test_sub = test_adata[:, common_genes].copy()

    return train_sub, test_sub, common_genes


def attach_dummy_target_obs(test_sub, train_sub, celltypes):
    """
    Attach placeholder target proportions required by OmicsTweezer.

    These values are not used as supervised target labels during prediction.
    They are only required because the current OmicsTweezer interface expects
    target .obs to contain the same cell-type columns as the training data.
    """
    n_target = test_sub.n_obs
    n_train = train_sub.n_obs

    if n_train == 0:
        raise ValueError("The training AnnData object contains no samples.")

    repetitions = int(np.ceil(n_target / n_train))

    dummy_obs = pd.concat(
        [train_sub.obs.loc[:, celltypes]] * repetitions,
        axis=0,
    ).iloc[:n_target].copy()

    dummy_obs.index = test_sub.obs_names

    for celltype in celltypes:
        if celltype not in dummy_obs.columns:
            dummy_obs[celltype] = 0.0

    dummy_obs = (
        dummy_obs.loc[:, celltypes]
        .apply(pd.to_numeric, errors="raise")
        .astype(np.float32)
    )

    test_sub.obs = dummy_obs
    return test_sub


def _as_frame(obj, index, columns, what):
    """Coerce one prediction table to a DataFrame with the wanted labels."""
    if isinstance(obj, pd.DataFrame):
        obj_cols = [str(c) for c in obj.columns]
        if obj_cols != list(columns) and set(obj_cols) == set(columns):
            obj = obj.loc[:, [c for c in columns]]
        array = obj.to_numpy()
    else:
        array = np.asarray(obj)

    array = np.asarray(array, dtype=np.float64)

    if array.ndim != 2:
        raise ValueError(f"{what} is not a 2-D table: shape {array.shape}.")

    if array.shape[1] != len(columns):
        raise ValueError(
            f"{what} has {array.shape[1]} columns but {len(columns)} cell "
            f"types were expected."
        )

    if array.shape[0] != len(index):
        print(
            f"WARNING: {what} has {array.shape[0]} rows but {len(index)} "
            f"target samples; falling back to a positional index.",
            flush=True,
        )
        row_index = pd.RangeIndex(array.shape[0])
    else:
        row_index = pd.Index(index)

    return pd.DataFrame(array, index=row_index, columns=list(columns))


def unpack_result(result, index, columns):
    """
    Turn the dict returned by deconvolution.mian into the averaged
    proportions and the per-architecture tables.
    """
    if not isinstance(result, dict):
        raise TypeError(
            "deconvolution.mian did not return a dict; got "
            f"{type(result).__name__}. This script expects the ensemble API "
            "with keys 'average', 'per_model' and 'ground_truth'."
        )

    for key in ("average", "per_model"):
        if key not in result:
            raise KeyError(
                f"deconvolution.mian returned no '{key}'; keys were "
                f"{sorted(result)}."
            )

    average = _as_frame(result["average"], index, columns, "average")

    raw_per_model = result["per_model"]
    if not isinstance(raw_per_model, dict):
        raw_per_model = {
            f"model_{i}": frame for i, frame in enumerate(raw_per_model)
        }

    if len(raw_per_model) == 0:
        raise ValueError("OmicsTweezer returned no prediction matrices.")

    ordered_keys = [k for k in ARCHITECTURE_ORDER if k in raw_per_model]
    ordered_keys += [k for k in raw_per_model if k not in ordered_keys]

    per_model = {
        key: _as_frame(raw_per_model[key], index, columns, f"per_model[{key}]")
        for key in ordered_keys
    }

    row_sums = average.sum(axis=1).replace(0, np.nan)
    average = average.div(row_sums, axis=0).fillna(0.0)

    return average, per_model


def extract_run_number(path):
    """Extract the numeric suffix from pseudobulk_run_<number>.h5ad."""
    match = re.search(r"pseudobulk_run_(\d+)$", Path(path).stem)
    return int(match.group(1)) if match else float("inf")


# =============================================================================
# 4) Run one seed on one test dataset
# =============================================================================

def prediction_path(test_path, seed):
    return OUT_PRED / f"seed_{seed}" / f"{Path(test_path).stem}_omicstweezer_proportions.tsv"


def outputs_exist(test_path):
    return all(prediction_path(test_path, seed).exists() for seed in SEEDS)


def run_one_test_file(train_adata, test_path, seed):
    seed = int(seed)
    set_seed(seed)

    test_path = Path(test_path)
    run_id = test_path.stem
    if not OVERWRITE and prediction_path(test_path, seed).exists():
        print(f"Skipping {run_id}, seed {seed}: prediction already exists")
        return None

    print("\n" + "=" * 80)
    print(f"Seed: {seed}")
    print(f"Processing: {test_path}")
    print("=" * 80)

    test_adata = sc.read_h5ad(test_path)
    test_adata.var_names_make_unique()

    train_sub, test_sub, common_genes = intersect_genes(
        train_adata,
        test_adata,
    )

    print("Intersected gene number:", len(common_genes))

    celltypes = get_celltypes(train_sub)
    train_sub.uns[CELLTYPE_UNS_KEY] = list(celltypes)

    print("Cell types:", celltypes)

    train_sub.obs = (
        train_sub.obs.loc[:, celltypes]
        .apply(pd.to_numeric, errors="raise")
        .astype(np.float32)
    )

    train_sub.X = _densify(train_sub.X).astype(np.float32, copy=False)
    test_sub.X = _densify(test_sub.X).astype(np.float32, copy=False)

    if SCALE:
        print("MinMax scaling source and target")

        train_sub.X = MinMaxScaler().fit_transform(train_sub.X).astype(
            np.float32,
            copy=False,
        )
        test_sub.X = MinMaxScaler().fit_transform(test_sub.X).astype(
            np.float32,
            copy=False,
        )

    sample_names = list(test_sub.obs_names.astype(str))

    test_sub = attach_dummy_target_obs(
        test_sub=test_sub,
        train_sub=train_sub,
        celltypes=celltypes,
    )

    print("Training + predicting with OmicsTweezer")
    print(f"Passing manual seed to OmicsTweezer: {seed}")

    result = deconvolution.mian(
        necessary_data=train_sub,
        real_bulk=test_sub,
        ot_weight=OT_WEIGHT,
        sep="\t",
        batch_size=BATCH_SIZE,
        epochs=EPOCHS,
        device=DEVICE,
        seed=seed,
    )

    prediction, per_model = unpack_result(
        result=result,
        index=sample_names,
        columns=celltypes,
    )

    seed_name = f"seed_{seed}"

    prediction_dir = OUT_PRED / seed_name
    prediction_dir.mkdir(parents=True, exist_ok=True)

    prediction_file = (
        prediction_dir
        / f"{run_id}_omicstweezer_proportions.tsv"
    )

    write_table(prediction, prediction_file, sep="\t")
    print("Saved averaged proportions:", prediction_file)

    per_model_dir = OUT_PER_MODEL / seed_name / run_id
    per_model_dir.mkdir(parents=True, exist_ok=True)

    for model_name, frame in per_model.items():
        write_table(frame,
            per_model_dir / f"{model_name}.tsv",
            sep="\t",
        )

    if torch.cuda.is_available():
        torch.cuda.empty_cache()

    return {
        "seed": seed,
        "test_file": str(test_path),
        "run_id": run_id,
        "prediction_file": str(prediction_file),
        "per_model_directory": str(per_model_dir),
        "n_train_samples": int(train_sub.n_obs),
        "n_test_samples": int(test_sub.n_obs),
        "n_genes": int(len(common_genes)),
        "n_celltypes": int(len(celltypes)),
        "n_ensemble_models": int(len(per_model)),
        "ensemble_models": ",".join(per_model),
        "scaled": SCALE,
        "ot_weight": OT_WEIGHT,
        "batch_size": BATCH_SIZE,
        "epochs": EPOCHS,
        "device": str(DEVICE),
        "status": "success",
        "error": "",
    }


# =============================================================================
# 5) Main workflow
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
        raise FileNotFoundError(
            f"Training file not found: {TRAIN_PATH}"
        )

    if not TEST_DIR.exists():
        raise FileNotFoundError(
            f"Test directory not found: {TEST_DIR}"
        )

    test_files = sorted(
        TEST_DIR.glob("pseudobulk_run_*.h5ad"),
        key=extract_run_number,
    )

    if len(test_files) == 0:
        raise FileNotFoundError(
            f"No pseudobulk_run_*.h5ad files found in: {TEST_DIR}"
        )

    test_files = select_test_files(test_files)
    if not OVERWRITE:
        test_files = [p for p in test_files if not outputs_exist(p)]
    if not test_files:
        print("All selected seed predictions already exist; nothing to run.")
        return

    print("Training file:", TRAIN_PATH)
    print("Number of test files:", len(test_files))
    print("Seeds:", SEEDS)
    print("Output root:", OUTPUT_ROOT)
    print("CUDA available:", torch.cuda.is_available())

    train_adata = sc.read_h5ad(TRAIN_PATH)
    train_adata.var_names_make_unique()

    summaries = []

    for seed in SEEDS:
        print("\n" + "#" * 80)
        print(f"Starting seed {seed}")
        print("#" * 80)

        for test_path in test_files:
            try:
                summary = run_one_test_file(
                    train_adata=train_adata,
                    test_path=test_path,
                    seed=seed,
                )
                if summary is not None:
                    summaries.append(summary)

            except Exception as error:
                run_id = Path(test_path).stem

                print(
                    f"FAILED | seed={seed} | dataset={run_id} | {error}",
                    flush=True,
                )

                summaries.append(
                    {
                        "seed": int(seed),
                        "test_file": str(test_path),
                        "run_id": run_id,
                        "prediction_file": "",
                        "per_model_directory": "",
                        "n_train_samples": int(train_adata.n_obs),
                        "n_test_samples": np.nan,
                        "n_genes": np.nan,
                        "n_celltypes": np.nan,
                        "n_ensemble_models": np.nan,
                        "ensemble_models": "",
                        "scaled": SCALE,
                        "ot_weight": OT_WEIGHT,
                        "batch_size": BATCH_SIZE,
                        "epochs": EPOCHS,
                        "device": str(DEVICE),
                        "status": "failed",
                        "error": str(error),
                    }
                )

                if not CONTINUE_ON_ERROR:
                    raise

            finally:
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()

    summary_df = pd.DataFrame(summaries)
    summary_file = OUT_LOG / f"run_summary{SHARD_SUFFIX}.tsv"
    write_table(summary_df, summary_file, sep="\t", index=False)

    print("\nFinished all datasets and seeds.")
    print("Predictions saved in:", OUT_PRED)
    print("Per-model outputs saved in:", OUT_PER_MODEL)
    print("Summary saved in:", summary_file)


if __name__ == "__main__":
    main()
