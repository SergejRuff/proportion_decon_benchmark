#!/usr/bin/env python3

import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

import scanpy as sc
from sklearn.preprocessing import MinMaxScaler

from OmicsTweezer import deconvolution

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

RUN_LABEL = "realdata_otsweep"

OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/omics_realdata_otsweep"
)

OUT_PRED = OUTPUT_ROOT / "predictions"
OUT_PER_MODEL = OUTPUT_ROOT / "per_model"
OUT_INTERMEDIATE = OUTPUT_ROOT / "intermediate"
OUT_LOG = OUTPUT_ROOT / "logs"

for d in (OUTPUT_ROOT, OUT_PRED, OUT_PER_MODEL, OUT_INTERMEDIATE, OUT_LOG):
    d.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1) Settings
# =============================================================================

SCALE = True
BATCH_SIZE = 128
EPOCHS = 30
DEVICE = None
SEED = 42

CELLTYPE_UNS_KEY = "cell_types"

ARCHITECTURE_ORDER = ["m256", "m512", "m1024"]

# Optimal-transport loss weights to sweep. Each array task runs one weight/file pair:
# task_id = weight_index * number_of_test_files + sorted_test_file_index.
OT_WEIGHTS = [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 2, 3, 4, 5]


def ot_tag(w):
    """Filesystem-safe label for an OT weight, e.g. 0.1 -> ot0p1, 2 -> ot2."""
    s = f"{float(w):g}".replace("-", "m").replace(".", "p")
    return f"ot{s}"


# =============================================================================
# 2) Helpers
# =============================================================================

def _densify(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def get_celltypes(train_adata):
    """Return the list of cell-type proportion columns for the source."""
    uns_ct = train_adata.uns.get(CELLTYPE_UNS_KEY, None)
    if uns_ct is not None and len(list(uns_ct)) > 0:
        return [str(c) for c in uns_ct]

    numeric = train_adata.obs.select_dtypes(include=[np.number])
    if numeric.shape[1] == 0:
        raise ValueError(
            "No numeric proportion columns found in the training .obs and "
            "no uns['cell_types']. Cannot determine cell types."
        )
    return [str(c) for c in numeric.columns]


def get_test_truth(test_adata):
    """
    Cytometry ground truth from the test .obs, if present. Captured before the
    dummy obs is attached; never used for fitting.
    """
    truth = test_adata.obs.select_dtypes(include=[np.number]).copy()

    if truth.shape[1] == 0:
        return None

    truth.index = test_adata.obs_names.astype(str)
    return truth


def intersect_genes(train_adata, test_adata):
    """Subset both to shared genes, preserving the training gene order."""
    test_genes = set(map(str, test_adata.var_names))
    common = [g for g in map(str, train_adata.var_names) if g in test_genes]

    if len(common) == 0:
        raise ValueError(
            "No intersecting genes between train and test. "
            f"train {train_adata.shape} var[:3]={list(train_adata.var_names[:3])} | "
            f"test {test_adata.shape} var[:3]={list(test_adata.var_names[:3])}"
        )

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
    if train_sub.n_obs == 0:
        raise ValueError("The training AnnData object contains no samples.")

    reps = int(np.ceil(n / train_sub.n_obs))
    dummy = pd.concat([train_sub.obs.loc[:, celltypes]] * reps,
                      axis=0).iloc[:n].copy()
    dummy.index = test_sub.obs_names

    for ct in celltypes:
        if ct not in dummy.columns:
            dummy[ct] = 0.0

    test_sub.obs = (
        dummy.loc[:, celltypes]
        .apply(pd.to_numeric, errors="raise")
        .astype(np.float32)
    )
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


# =============================================================================
# 3) Per-test-file run at one OT weight
# =============================================================================

def run_one_test_file(train_adata, test_path, ot_weight):
    test_path = Path(test_path)
    run_id = test_path.stem
    tag = ot_tag(ot_weight)

    print("\n" + "=" * 80, flush=True)
    print(f"Processing: {test_path}  |  OT weight = {ot_weight}", flush=True)
    print("=" * 80, flush=True)

    pred_dir = OUT_PRED / tag
    pred_dir.mkdir(parents=True, exist_ok=True)
    pred_file = pred_dir / f"{run_id}_omicstweezer_{tag}_proportions.tsv"
    if pred_file.exists() and not OVERWRITE:
        print(f"Skipping {run_id}: prediction exists: {pred_file}", flush=True)
        return {
            "run_label": RUN_LABEL, "test_file": str(test_path),
            "run_id": run_id, "prediction_file": str(pred_file),
            "status": "skipped",
            "ot_weight": ot_weight, "ot_tag": tag,
        }


    test_adata = sc.read_h5ad(test_path)
    test_adata.var_names_make_unique()

    test_truth = get_test_truth(test_adata)

    train_sub, test_sub, common = intersect_genes(train_adata, test_adata)
    print("Intersected gene number:", len(common), flush=True)

    celltypes = get_celltypes(train_sub)
    train_sub.uns[CELLTYPE_UNS_KEY] = list(celltypes)
    print("Cell types:", celltypes, flush=True)

    intermediate_dir = OUT_INTERMEDIATE / tag / run_id
    intermediate_dir.mkdir(parents=True, exist_ok=True)

    truth_file = intermediate_dir / "cytometry_truth.tsv"

    if test_truth is not None:
        print("Cytometry truth columns:", list(test_truth.columns), flush=True)
        missing = [c for c in test_truth.columns if c not in celltypes]
        extra = [c for c in celltypes if c not in test_truth.columns]
        if missing:
            print("WARNING: truth cell types absent from reference:", missing,
                  flush=True)
        if extra:
            print("NOTE: reference cell types absent from truth:", extra,
                  flush=True)
        if OVERWRITE or not truth_file.exists():
            write_table(test_truth, truth_file, sep="\t")
    else:
        print("No numeric truth columns found in test .obs", flush=True)

    train_sub.obs = (
        train_sub.obs.loc[:, celltypes]
        .apply(pd.to_numeric, errors="raise")
        .astype(np.float32)
    )

    train_sub.X = _densify(train_sub.X).astype(np.float32)
    test_sub.X = _densify(test_sub.X).astype(np.float32)

    if SCALE:
        print("MinMax scaling source and target", flush=True)
        train_sub.X = MinMaxScaler().fit_transform(train_sub.X)
        test_sub.X = MinMaxScaler().fit_transform(test_sub.X)

    sample_names = list(test_sub.obs_names.astype(str))

    test_sub = attach_dummy_target_obs(test_sub, train_sub, celltypes)

    print(f"Training + predicting with OmicsTweezer (OT weight {ot_weight})",
          flush=True)
    result = deconvolution.mian(
        necessary_data=train_sub,
        real_bulk=test_sub,
        ot_weight=ot_weight,
        sep="\t",
        batch_size=BATCH_SIZE,
        epochs=EPOCHS,
        device=DEVICE,
        seed=SEED,
    )

    pred, per_model = unpack_result(result, sample_names, celltypes)

    write_table(pred, pred_file, sep="\t")
    print("Saved averaged proportions:", pred_file, flush=True)

    per_model_dir = OUT_PER_MODEL / tag / run_id
    per_model_dir.mkdir(parents=True, exist_ok=True)
    for key, frame in per_model.items():
        write_table(frame, per_model_dir / f"{key}.tsv", sep="\t")

    return {
        "run_label": RUN_LABEL,
        "ot_weight": ot_weight,
        "ot_tag": tag,
        "train_file": str(TRAIN_PATH),
        "test_file": str(test_path),
        "run_id": run_id,
        "prediction_file": str(pred_file),
        "n_train_samples": int(train_sub.n_obs),
        "n_test_samples": int(test_sub.n_obs),
        "n_genes": len(common),
        "n_celltypes": len(celltypes),
        "n_ensemble_models": len(per_model),
        "ensemble_models": ",".join(per_model),
        "has_truth": test_truth is not None,
        "scaled": SCALE,
        "batch_size": BATCH_SIZE,
        "epochs": EPOCHS,
        "seed": SEED,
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
        weights = OT_WEIGHTS
        tag = "all"
    else:
        n_tasks = len(OT_WEIGHTS) * len(test_files)
        if task_id < 0 or task_id >= n_tasks:
            raise IndexError(
                f"Task id {task_id} out of range: expected 0–{n_tasks - 1} "
                f"for {len(OT_WEIGHTS)} OT weights × {len(test_files)} test files."
            )
        weight_index, file_index = divmod(task_id, len(test_files))
        weights = [OT_WEIGHTS[weight_index]]
        test_files = [test_files[file_index]]
        tag = f"{ot_tag(weights[0])}_task{task_id}"
        print(f"Array task {task_id}: {test_files[0].name}, OT weight {weights[0]}",
              flush=True)

    print("Run label:", RUN_LABEL, flush=True)
    print("Training file:", TRAIN_PATH, flush=True)
    print("Test directory:", TEST_DIR, flush=True)
    print("Test files:", [p.name for p in test_files], flush=True)
    print("All OT weights:", OT_WEIGHTS, flush=True)
    print("This task runs OT weight(s):", weights, flush=True)
    print("Output root:", OUTPUT_ROOT, flush=True)

    train_adata = sc.read_h5ad(TRAIN_PATH)
    train_adata.var_names_make_unique()

    print("Train shape:", train_adata.shape, flush=True)
    print("Train genes e.g.:", list(train_adata.var_names[:5]), flush=True)

    summaries = []

    for w in weights:
        for test_path in test_files:
            summaries.append(run_one_test_file(train_adata, test_path, w))

    summary_df = pd.DataFrame(summaries)
    summary_file = OUT_LOG / f"run_summary_{tag}.tsv"
    write_table(summary_df, summary_file, sep="\t", index=False)

    print("\nFinished.", flush=True)
    print("Predictions saved in:", OUT_PRED, flush=True)
    print("Per-model outputs saved in:", OUT_PER_MODEL, flush=True)
    print("Summary saved in:", summary_file, flush=True)


if __name__ == "__main__":
    main()
