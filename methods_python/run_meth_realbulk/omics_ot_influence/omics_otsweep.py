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

CELLTYPE_UNS_KEY = "cell_types"

# Optimal-transport loss weights to sweep. The array task id indexes this list.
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
        return list(uns_ct)

    numeric = train_adata.obs.select_dtypes(include=[np.number])
    if numeric.shape[1] == 0:
        raise ValueError(
            "No numeric proportion columns found in the training .obs and "
            "no uns['cell_types']. Cannot determine cell types."
        )
    return list(numeric.columns)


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
            f"train e.g. {list(train_adata.var_names[:3])}, "
            f"test e.g. {list(test_adata.var_names[:3])}"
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
    reps = int(np.ceil(n / max(train_sub.n_obs, 1)))
    dummy = pd.concat([train_sub.obs] * reps, axis=0).iloc[:n].copy()
    dummy.index = test_sub.obs_names
    for ct in celltypes:
        if ct not in dummy.columns:
            dummy[ct] = 0.0
    test_sub.obs = dummy
    return test_sub


def average_predictions(predict_output, index, columns):
    """Mean of the ensemble predictions -> a single proportions DataFrame."""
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

    row_sums = mean_df.sum(axis=1).replace(0, np.nan)
    mean_df = mean_df.div(row_sums, axis=0).fillna(0.0)
    return mean_df, frames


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

    test_adata = sc.read_h5ad(test_path)
    test_adata.var_names_make_unique()

    test_truth = get_test_truth(test_adata)

    train_sub, test_sub, common = intersect_genes(train_adata, test_adata)
    print("Intersected gene number:", len(common), flush=True)

    celltypes = get_celltypes(train_sub)
    train_sub.uns[CELLTYPE_UNS_KEY] = list(celltypes)
    print("Cell types:", celltypes, flush=True)

    intermediate_dir = OUT_INTERMEDIATE / run_id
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
        if not truth_file.exists():
            test_truth.to_csv(truth_file, sep="\t")
    else:
        print("No numeric truth columns found in test .obs", flush=True)

    train_sub.obs = train_sub.obs.loc[:, celltypes].copy()
    train_sub.obs = train_sub.obs.apply(pd.to_numeric).astype(np.float32)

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
    predict_output, _ground_truth = deconvolution.mian(
        train_sub,
        test_sub,
        ot_weight,
        sep="\t",
        batch_size=BATCH_SIZE,
        epochs=EPOCHS,
    )

    pred, per_model_frames = average_predictions(
        predict_output, index=sample_names, columns=celltypes
    )

    pred.to_csv(pred_file, sep="\t")
    print("Saved averaged proportions:", pred_file, flush=True)

    per_model_dir = OUT_PER_MODEL / tag / run_id
    per_model_dir.mkdir(parents=True, exist_ok=True)
    for i, fr in enumerate(per_model_frames):
        fr = pd.DataFrame(np.asarray(fr), columns=celltypes)
        fr.index = sample_names
        fr.to_csv(per_model_dir / f"model_{i}.tsv", sep="\t")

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
        "n_ensemble_models": len(per_model_frames),
        "has_truth": test_truth is not None,
        "scaled": SCALE,
        "batch_size": BATCH_SIZE,
        "epochs": EPOCHS,
    }


# =============================================================================
# 4) Main
# =============================================================================

def list_test_files():
    test_files = sorted(TEST_DIR.glob("*.h5ad"))
    if len(test_files) == 0:
        raise FileNotFoundError(f"No test .h5ad files found in: {TEST_DIR}")
    return test_files


def main():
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
        if task_id < 0 or task_id >= len(OT_WEIGHTS):
            raise IndexError(
                f"Task id {task_id} out of range: {len(OT_WEIGHTS)} OT weights defined."
            )
        weights = [OT_WEIGHTS[task_id]]
        tag = ot_tag(weights[0])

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
    summary_df.to_csv(summary_file, sep="\t", index=False)

    print("\nFinished.", flush=True)
    print("Predictions saved in:", OUT_PRED, flush=True)
    print("Per-model outputs saved in:", OUT_PER_MODEL, flush=True)
    print("Summary saved in:", summary_file, flush=True)


if __name__ == "__main__":
    main()