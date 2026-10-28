

import os
import copy
import json
import shutil
import sys
import warnings
from pathlib import Path
import anndata
import numpy as np
import pandas as pd




_dataset = None
_run_dissect_frac = None
_import_errors = []

for _mod in ("dissect.dataset", "dissect.data", "dissect"):
    try:
        _m = __import__(_mod, fromlist=["dataset"])
        if hasattr(_m, "dataset"):
            _dataset = getattr(_m, "dataset")
            break
    except Exception as e:  # noqa: BLE001
        _import_errors.append(f"{_mod}: {e}")

for _mod in (
    "dissect.fractions",
    "dissect.dissect_frac",
    "dissect.frac",
    "dissect",
):
    try:
        _m = __import__(_mod, fromlist=["run_dissect_frac"])
        if hasattr(_m, "run_dissect_frac"):
            _run_dissect_frac = getattr(_m, "run_dissect_frac")
            break
    except Exception as e:  # noqa: BLE001
        _import_errors.append(f"{_mod}: {e}")

if _dataset is None or _run_dissect_frac is None:
    raise ImportError(
        "Could not import DISSECT's `dataset` and/or `run_dissect_frac`.\n"
        "Edit the IMPORTS section of this script to match your DISSECT install, "
        "e.g.:\n"
        "    from dissect.dataset import dataset\n"
        "    from dissect.fractions import run_dissect_frac\n\n"
        "Attempts made:\n  " + "\n  ".join(_import_errors)
    )

dataset = _dataset
run_dissect_frac = _run_dissect_frac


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

# All DISSECT output goes under here, one subfolder per test file.
OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/dissect_covid"
)

OUT_LOG = OUTPUT_ROOT / "logs"

for d in (OUTPUT_ROOT, OUT_LOG):
    d.mkdir(parents=True, exist_ok=True)



# Default: keep existing output files. Override with OVERWRITE=TRUE.
OVERWRITE = os.environ.get("OVERWRITE", "FALSE").strip().upper() == "TRUE"


def write_table(frame, path, **kwargs):
    """Preserve existing tables, including partially completed runs."""
    if Path(path).exists() and not OVERWRITE:
        return
    frame.to_csv(path, **kwargs)


def copy_output(source, target):
    if Path(target).exists() and not OVERWRITE:
        return str(target)
    return shutil.copy2(source, target)


SIMULATED_FILENAME = "simulated.h5ad"

# If True, stage the training bulk with a symlink (fast, no extra disk);
# if the filesystem doesn't allow symlinks, we fall back to copying.
STAGE_WITH_SYMLINK = True



STANDARD_CONFIG = {
    "experiment_folder": None,  # set per test file

    "simulation_params": {
        "scdata": None,          # not used: simulation is skipped
        "save_expr": True,
        "n_samples": None,
        "type": "bulk",
        "celltype_col": "celltype",
        "batch_col": None,
        "cells_per_sample": 500,
        "downsample": None,
        "preprocess": None,
        "filter": {
            "min_genes": 200,
            "min_cells": 3,
            "mt_cutoff": 5,
            "min_expr": 0,
        },
        "concentration": None,
        "prop_sparse": 0.5,
        "generate_component_figures": True,
    },

    "deconv_params": {
        "test_dataset": None,            # set per test file
        "test_dataset_format": "h5ad",   # our test bulks are h5ad
        "test_dataset_type": "bulk",
        "duplicated": "first",
        "normalize_simulated": "cpm",
        "normalize_test": "cpm",
        "var_cutoff": 0.1,
        "test_in_mix": 1,
        "simulated": True,               # training data is already simulated
        "sig_matrix": False,
        "mix": "srm",
        "save_config": True,
        "network_params": {
            "n_hidden_layers": 4,
            "hidden_units": [512, 256, 128, 64],
            "hidden_activation": "relu6",
            "output_activation": "softmax",
            "loss": "kldivergence",
            "n_steps": 5000,
            "lr": 1e-5,
            "batch_size": 64,
            "dropout": None,
            "n_steps_expr": 5000,
            "expr_scaling": "p99",
        },
        "alpha_range": [0.1, 0.9],
        "normalization_per_batch": "log1p-MinMax",
        "models": [1, 2, 3, 4, 5],
    },
}




def stage_pretrained_simulation(train_path: Path,
                                experiment_folder: Path) -> Path:
    """
    Create a DISSECT-compatible simulated.h5ad.

    Important:
    DISSECT expects adata.obs of the simulated/reference h5ad to contain
    only numeric cell-type proportions. String metadata columns like
    'sample' must be removed, otherwise y_sim[y_sim < 0.005] crashes.
    """
    experiment_folder.mkdir(parents=True, exist_ok=True)

    simulation_dir = experiment_folder / "simulation"
    simulation_dir.mkdir(parents=True, exist_ok=True)

    target = simulation_dir / SIMULATED_FILENAME

    if target.exists() or target.is_symlink():
        target.unlink()

    adata = anndata.read_h5ad(train_path)
    adata.var_names_make_unique()

    obs = adata.obs.copy()

    numeric_cols = []
    numeric_obs = {}

    for col in obs.columns:
        values = pd.to_numeric(obs[col], errors="coerce")

        # Keep only columns that are fully numeric
        if values.notna().all():
            numeric_cols.append(col)
            numeric_obs[col] = values.astype(float)

    if len(numeric_cols) == 0:
        raise ValueError(
            "No numeric proportion columns found in train_bulk.h5ad obs. "
            "Your train h5ad must contain ground-truth proportions in obs."
        )

    props = pd.DataFrame(numeric_obs, index=obs.index)

    # Remove obvious non-proportion numeric metadata if present
    drop_cols = [
        c for c in props.columns
        if c.lower() in {"sample", "ds", "batch", "n_counts", "n_genes"}
    ]
    if drop_cols:
        props = props.drop(columns=drop_cols)

    if props.shape[1] == 0:
        raise ValueError(
            "After dropping metadata columns, no proportion columns remain."
        )

    # Optional sanity check
    row_sums = props.sum(axis=1)
    print("Proportion columns used for DISSECT:", list(props.columns))
    print("Proportion row-sum range:", row_sums.min(), "to", row_sums.max())

    # If rows are approximately proportions but not exactly normalized, normalize.
    # This protects against tiny numerical drift.
    props = props.div(row_sums.replace(0, np.nan), axis=0).fillna(0.0)

    adata.obs = props

    adata.write_h5ad(target)

    return target

def build_config(experiment_folder: Path,
                 test_path: Path,
                 simulated_path: Path) -> dict:
    cfg = copy.deepcopy(STANDARD_CONFIG)

    cfg["experiment_folder"] = str(experiment_folder)

    dp = cfg["deconv_params"]

    dp["test_dataset"] = str(test_path)
    dp["test_dataset_format"] = "h5ad"
    dp["test_dataset_type"] = "bulk"

    # Important:
    # DISSECT prepare_data.py reads the simulated/reference h5ad from this key.
    dp["reference"] = str(simulated_path)

    # Important:
    # This tells DISSECT not to simulate again.
    # It will use dp["reference"] directly as X_sim.
    dp["simulated"] = True

    return cfg


def dump_config(cfg: dict, path: Path) -> None:
    """Save the resolved config as JSON (best-effort, non-serializable -> str)."""
    if Path(path).exists() and not OVERWRITE:
        return
    with open(path, "w") as fh:
        json.dump(cfg, fh, indent=2, default=str)




def _read_fraction_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", index_col=0)


def organize_outputs(experiment_folder: Path):
    out_pred = experiment_folder / "predictions"
    out_model = experiment_folder / "models"
    out_inter = experiment_folder / "intermediate"
    for d in (out_pred, out_model, out_inter):
        d.mkdir(parents=True, exist_ok=True)

    # --- intermediates ---------------------------------------------------
    datasets_dir = experiment_folder / "datasets"
    if datasets_dir.is_dir():
        shutil.copytree(
            datasets_dir, out_inter / "datasets", dirs_exist_ok=True,
            copy_function=copy_output,
        )

    # --- models ----------------------------------------------------------
    model_dirs = sorted(
        p for p in experiment_folder.glob("model*")
        if p.is_dir() and p != out_model
    )
    for md in model_dirs:
        shutil.copytree(md, out_model / md.name, dirs_exist_ok=True,
                        copy_function=copy_output)

    # --- fraction predictions -------------------------------------------
    frac_files = sorted(experiment_folder.glob("*fractions*.txt"))
    for ff in frac_files:
        copy_output(ff, out_pred / ff.name)

    # Identify a final (ensemble) prediction, else build one.
    final_pred_path = None
    per_model = [f for f in frac_files if f.stem.split("_")[-1].isdigit()]
    ensemble = [f for f in frac_files if f not in per_model]

    if ensemble:
        # Use the DISSECT-produced ensemble table.
        final_pred_path = out_pred / ensemble[0].name
    elif per_model:
        # Average the per-model tables into one ensemble prediction.
        frames = [_read_fraction_table(f) for f in per_model]
        ref = frames[0]
        aligned = [
            fr.reindex(index=ref.index, columns=ref.columns) for fr in frames
        ]
        mean_df = sum(aligned) / len(aligned)
        # renormalize rows to sum to 1
        row_sums = mean_df.sum(axis=1).replace(0, np.nan)
        mean_df = mean_df.div(row_sums, axis=0).fillna(0.0)
        final_pred_path = out_pred / "dissect_fractions_ensemble.txt"
        write_table(mean_df, final_pred_path, sep="\t")

    return {
        "n_models": len(model_dirs),
        "n_fraction_files": len(frac_files),
        "final_prediction": (
            str(final_pred_path) if final_pred_path is not None else ""
        ),
    }




def prediction_path(test_path):
    pred_dir = OUTPUT_ROOT / Path(test_path).stem / "predictions"
    # Match the ensemble selection used by organize_outputs().
    return next((p for p in sorted(pred_dir.glob("*fractions*.txt"))
                 if p.is_file() and not p.stem.split("_")[-1].isdigit()), None)


def outputs_exist(test_path):
    return prediction_path(test_path) is not None


def run_one_test_file(test_path: Path) -> dict:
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

    experiment_folder = OUTPUT_ROOT / run_id
    experiment_folder.mkdir(parents=True, exist_ok=True)

    # Stage the pre-simulated training bulk so simulation is skipped.
    simulated_path = stage_pretrained_simulation(TRAIN_PATH, experiment_folder)
    print("Staged simulated reference at:", simulated_path)

    # Build the standard config for this test file.
    config = build_config(
        experiment_folder=experiment_folder,
        test_path=test_path,
        simulated_path=simulated_path,
    )

    # Save the resolved config as an intermediate for reproducibility.
    inter_dir = experiment_folder / "intermediate"
    inter_dir.mkdir(parents=True, exist_ok=True)
    dump_config(config, inter_dir / "resolved_config.json")

    # ---- DISSECT: preprocessing + fraction estimation (fractions only) ----
    datasets_dir = experiment_folder / "datasets"
    if datasets_dir.exists():
        shutil.rmtree(datasets_dir)
    print("\033[1mPreprocessing datasets\033[0m")
    dataset(config)
    print("-----\n")
    print("\033[1mEstimating cell type fractions\033[0m")
    run_dissect_frac(config)

    # ---- collect predictions / models / intermediates ---------------------
    info = organize_outputs(experiment_folder)

    print("Models exported:", info["n_models"])
    print("Fraction files:", info["n_fraction_files"])
    print("Final prediction:", info["final_prediction"])

    return {
        "test_file": str(test_path),
        "experiment_folder": str(experiment_folder),
        "predictions_dir": str(experiment_folder / "predictions"),
        "models_dir": str(experiment_folder / "models"),
        "intermediate_dir": str(experiment_folder / "intermediate"),
        "final_prediction": info["final_prediction"],
        "n_models": info["n_models"],
        "n_fraction_files": info["n_fraction_files"],
    }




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

    summaries = []
    for test_path in test_files:
        summary = run_one_test_file(test_path)
        summaries.append(summary)

    summary_df = pd.DataFrame(summaries)
    summary_file = OUT_LOG / f"run_summary{task_tag}.tsv"
    write_table(summary_df, summary_file, sep="\t", index=False)

    print("\nFinished selected test files.")
    print("Per-file outputs under:", OUTPUT_ROOT)
    print("Summary saved in:", summary_file)


if __name__ == "__main__":
    main()
