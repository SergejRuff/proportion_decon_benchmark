#!/usr/bin/env python3

import os

# Must be set before importing torch or initializing CUDA.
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

# Ten complete OmicsTweezer runs. Each run trains the internal
# m256, m512, and m1024 ensemble using the specified run seed.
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

    # Warn rather than terminate if an unavailable deterministic CUDA
    # implementation is encountered.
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
            "No intersecting genes were found between training and test data."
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


def average_predictions(predict_output, index, columns):
    """Average the internal OmicsTweezer architecture predictions."""
    if isinstance(predict_output, (list, tuple)):
        frames = list(predict_output)
    else:
        frames = [predict_output]

    if len(frames) == 0:
        raise ValueError("OmicsTweezer returned no prediction matrices.")

    arrays = [np.asarray(frame, dtype=np.float64) for frame in frames]

    expected_shape = (len(index), len(columns))
    for model_index, array in enumerate(arrays):
        if array.shape != expected_shape:
            raise ValueError(
                f"Prediction from internal model {model_index} has shape "
                f"{array.shape}; expected {expected_shape}."
            )

    mean_array = np.mean(np.stack(arrays, axis=0), axis=0)

    mean_df = pd.DataFrame(
        mean_array,
        index=index,
        columns=columns,
    )

    # Protect against numerical drift. Softmax outputs should already sum to 1.
    row_sums = mean_df.sum(axis=1).replace(0, np.nan)
    mean_df = mean_df.div(row_sums, axis=0).fillna(0.0)

    return mean_df, frames


def extract_run_number(path):
    """Extract the numeric suffix from pseudobulk_run_<number>.h5ad."""
    match = re.search(r"pseudobulk_run_(\d+)$", Path(path).stem)
    return int(match.group(1)) if match else float("inf")


# =============================================================================
# 4) Run one seed on one test dataset
# =============================================================================

def run_one_test_file(train_adata, test_path, seed):
    seed = int(seed)
    set_seed(seed)

    test_path = Path(test_path)
    run_id = test_path.stem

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

        # Preserve the preprocessing behavior of the previous benchmark script:
        # source and target are scaled independently before OmicsTweezer's own
        # ProcessInputData preprocessing.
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

    predict_output, _ground_truth = deconvolution.mian(
        necessary_data=train_sub,
        real_bulk=test_sub,
        ot_weight=OT_WEIGHT,
        sep="\t",
        batch_size=BATCH_SIZE,
        epochs=EPOCHS,
        device=DEVICE,
        seed=seed,
    )

    prediction, per_model_frames = average_predictions(
        predict_output=predict_output,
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

    prediction.to_csv(prediction_file, sep="\t")
    print("Saved averaged proportions:", prediction_file)

    per_model_dir = OUT_PER_MODEL / seed_name / run_id
    per_model_dir.mkdir(parents=True, exist_ok=True)

    architecture_names = ["m256", "m512", "m1024"]

    for model_index, frame in enumerate(per_model_frames):
        model_prediction = pd.DataFrame(
            np.asarray(frame),
            index=sample_names,
            columns=celltypes,
        )

        if model_index < len(architecture_names):
            model_name = architecture_names[model_index]
        else:
            model_name = f"model_{model_index}"

        model_prediction.to_csv(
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
        "n_ensemble_models": int(len(per_model_frames)),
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

def main():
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
                        "n_ensemble_models": 3,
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
    summary_file = OUT_LOG / "run_summary.tsv"
    summary_df.to_csv(summary_file, sep="\t", index=False)

    print("\nFinished all datasets and seeds.")
    print("Predictions saved in:", OUT_PRED)
    print("Per-model outputs saved in:", OUT_PER_MODEL)
    print("Summary saved in:", summary_file)


if __name__ == "__main__":
    main()