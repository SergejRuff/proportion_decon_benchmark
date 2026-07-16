import os
import random
import re
import warnings
from pathlib import Path

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import torch
import torch.backends.cudnn as cudnn
from sklearn.preprocessing import MinMaxScaler

from OmicsTweezer import deconvolution
from OmicsTweezer import model as omics_model

warnings.filterwarnings("ignore")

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

SCALE = True
OT_WEIGHT = 1
BATCH_SIZE = 128
EPOCHS = 30
CELLTYPE_UNS_KEY = "cell_types"
SEEDS = list(range(2021, 2031))
CONTINUE_ON_ERROR = True

ACTIVE_SEED = SEEDS[0]
ORIGINAL_OMICS_INIT = omics_model.OmicsTweezer.__init__


def set_seed(seed):
    seed = int(seed)
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)

    if torch.cuda.is_available():
        torch.cuda.manual_seed(seed)
        torch.cuda.manual_seed_all(seed)

    cudnn.deterministic = True
    cudnn.benchmark = False


def seeded_omics_init(self, *args, **kwargs):
    ORIGINAL_OMICS_INIT(self, *args, **kwargs)

    seed = int(ACTIVE_SEED)
    self.seed = seed

    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)

    if torch.cuda.is_available():
        torch.cuda.manual_seed(seed)
        torch.cuda.manual_seed_all(seed)

    cudnn.deterministic = True
    cudnn.benchmark = False


omics_model.OmicsTweezer.__init__ = seeded_omics_init


def _densify(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def get_celltypes(train_adata):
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
    test_genes = set(map(str, test_adata.var_names))
    common = [gene for gene in map(str, train_adata.var_names) if gene in test_genes]

    if len(common) == 0:
        raise ValueError("No intersecting genes between train and test.")

    train_sub = train_adata[:, common].copy()
    test_sub = test_adata[:, common].copy()

    return train_sub, test_sub, common


def attach_dummy_target_obs(test_sub, train_sub, celltypes):
    n_target = test_sub.n_obs
    repetitions = int(np.ceil(n_target / max(train_sub.n_obs, 1)))

    dummy = pd.concat(
        [train_sub.obs] * repetitions,
        axis=0
    ).iloc[:n_target].copy()

    dummy.index = test_sub.obs_names

    for celltype in celltypes:
        if celltype not in dummy.columns:
            dummy[celltype] = 0.0

    test_sub.obs = dummy
    return test_sub


def average_predictions(predict_output, index, columns):
    if isinstance(predict_output, (list, tuple)):
        frames = list(predict_output)
    else:
        frames = [predict_output]

    arrays = [np.asarray(frame) for frame in frames]
    mean_array = np.mean(np.stack(arrays, axis=0), axis=0)

    mean_df = pd.DataFrame(
        mean_array,
        index=index,
        columns=columns
    )

    row_sums = mean_df.sum(axis=1).replace(0, np.nan)
    mean_df = mean_df.div(row_sums, axis=0).fillna(0.0)

    return mean_df, frames


def extract_run_number(path):
    match = re.search(r"pseudobulk_run_(\d+)$", Path(path).stem)
    return int(match.group(1)) if match else float("inf")


def run_one_test_file(train_adata, test_path, seed):
    global ACTIVE_SEED

    ACTIVE_SEED = int(seed)
    set_seed(ACTIVE_SEED)

    test_path = Path(test_path)
    run_id = test_path.stem

    print("\n" + "=" * 80)
    print(f"Seed: {ACTIVE_SEED}")
    print(f"Processing: {test_path}")
    print("=" * 80)

    test_adata = sc.read_h5ad(test_path)
    test_adata.var_names_make_unique()

    train_sub, test_sub, common = intersect_genes(train_adata, test_adata)
    print("Intersected gene number:", len(common))

    celltypes = get_celltypes(train_sub)
    train_sub.uns[CELLTYPE_UNS_KEY] = list(celltypes)
    print("Cell types:", celltypes)

    train_sub.obs = train_sub.obs.loc[:, celltypes].copy()
    train_sub.obs = train_sub.obs.apply(pd.to_numeric).astype(np.float32)

    train_sub.X = _densify(train_sub.X).astype(np.float32)
    test_sub.X = _densify(test_sub.X).astype(np.float32)

    if SCALE:
        print("MinMax scaling source and target")
        train_sub.X = MinMaxScaler().fit_transform(train_sub.X)
        test_sub.X = MinMaxScaler().fit_transform(test_sub.X)

    sample_names = list(test_sub.obs_names.astype(str))
    test_sub = attach_dummy_target_obs(test_sub, train_sub, celltypes)

    print("Training + predicting with OmicsTweezer")
    predict_output, _ground_truth = deconvolution.mian(
        train_sub,
        test_sub,
        OT_WEIGHT,
        sep="\t",
        batch_size=BATCH_SIZE,
        epochs=EPOCHS,
    )

    prediction, per_model_frames = average_predictions(
        predict_output,
        index=sample_names,
        columns=celltypes,
    )

    seed_name = f"seed_{ACTIVE_SEED}"

    prediction_dir = OUT_PRED / seed_name
    prediction_dir.mkdir(parents=True, exist_ok=True)

    prediction_file = (
        prediction_dir /
        f"{run_id}_omicstweezer_proportions.tsv"
    )

    prediction.to_csv(prediction_file, sep="\t")
    print("Saved averaged proportions:", prediction_file)

    per_model_dir = OUT_PER_MODEL / seed_name / run_id
    per_model_dir.mkdir(parents=True, exist_ok=True)

    for model_index, frame in enumerate(per_model_frames):
        model_prediction = pd.DataFrame(
            np.asarray(frame),
            index=sample_names,
            columns=celltypes,
        )

        model_prediction.to_csv(
            per_model_dir / f"model_{model_index}.tsv",
            sep="\t",
        )

    if torch.cuda.is_available():
        torch.cuda.empty_cache()

    return {
        "seed": ACTIVE_SEED,
        "test_file": str(test_path),
        "run_id": run_id,
        "prediction_file": str(prediction_file),
        "per_model_directory": str(per_model_dir),
        "n_train_samples": int(train_sub.n_obs),
        "n_test_samples": int(test_sub.n_obs),
        "n_genes": len(common),
        "n_celltypes": len(celltypes),
        "n_ensemble_models": len(per_model_frames),
        "scaled": SCALE,
        "ot_weight": OT_WEIGHT,
        "status": "success",
        "error": "",
    }


def main():
    if not TRAIN_PATH.exists():
        raise FileNotFoundError(f"Training file not found: {TRAIN_PATH}")

    if not TEST_DIR.exists():
        raise FileNotFoundError(f"Test directory not found: {TEST_DIR}")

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

    train_adata = sc.read_h5ad(TRAIN_PATH)
    train_adata.var_names_make_unique()

    summaries = []

    for seed in SEEDS:
        print("\n" + "#" * 80)
        print(f"Starting seed {seed}")
        print("#" * 80)

        for test_path in test_files:
            try:
                summaries.append(
                    run_one_test_file(
                        train_adata=train_adata,
                        test_path=test_path,
                        seed=seed,
                    )
                )
            except Exception as error:
                run_id = Path(test_path).stem
                print(
                    f"FAILED | seed={seed} | dataset={run_id} | {error}",
                    flush=True,
                )

                summaries.append({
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
                    "status": "failed",
                    "error": str(error),
                })

                if not CONTINUE_ON_ERROR:
                    raise

    summary_df = pd.DataFrame(summaries)
    summary_file = OUT_LOG / "run_summary.tsv"
    summary_df.to_csv(summary_file, sep="\t", index=False)

    print("\nFinished all datasets and seeds.")
    print("Predictions saved in:", OUT_PRED)
    print("Per-model outputs saved in:", OUT_PER_MODEL)
    print("Summary saved in:", summary_file)


if __name__ == "__main__":
    main()
