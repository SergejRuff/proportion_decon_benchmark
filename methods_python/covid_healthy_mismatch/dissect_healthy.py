import os
import sys
import copy
import json
import shutil
import tempfile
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

TRAIN_PATH = DATA_ROOT / "train_healthy_pb.h5ad"
TEST_DIR = DATA_ROOT / "test"

RUN_LABEL = "covid_mismatch"

OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/dissect_covid_mismatch"
)

OUT_LOG = OUTPUT_ROOT / "logs"

for d in (OUTPUT_ROOT, OUT_LOG):
    d.mkdir(parents=True, exist_ok=True)


# Set True to rerun datasets whose predictions already exist.
# Default: preserve existing output files. Override with OVERWRITE=TRUE.
OVERWRITE = os.environ.get("OVERWRITE", "FALSE").strip().upper() == "TRUE"


def write_table(frame, path, **kwargs):
    """Preserve existing tables, including those from partially completed runs."""
    if Path(path).exists() and not OVERWRITE:
        return
    frame.to_csv(path, **kwargs)

SIMULATED_FILENAME = "simulated.h5ad"

STAGE_WITH_SYMLINK = True


STANDARD_CONFIG = {
    "experiment_folder": None,

    "simulation_params": {
        "scdata": None,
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
        "test_dataset": None,
        "test_dataset_format": "h5ad",
        "test_dataset_type": "bulk",
        "duplicated": "first",
        "normalize_simulated": "cpm",
        "normalize_test": "cpm",
        "var_cutoff": 0.1,
        "test_in_mix": 1,
        "simulated": True,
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

    if target.exists() and not OVERWRITE:
        return target
    if target.exists() or target.is_symlink():
        target.unlink()

    adata = anndata.read_h5ad(train_path)
    adata.var_names_make_unique()

    obs = adata.obs.copy()

    numeric_cols = []
    numeric_obs = {}

    for col in obs.columns:
        values = pd.to_numeric(obs[col], errors="coerce")

        if values.notna().all():
            numeric_cols.append(col)
            numeric_obs[col] = values.astype(float)

    if len(numeric_cols) == 0:
        raise ValueError(
            "No numeric proportion columns found in the training h5ad obs. "
            "Your train h5ad must contain ground-truth proportions in obs."
        )

    props = pd.DataFrame(numeric_obs, index=obs.index)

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

    row_sums = props.sum(axis=1)
    print("Proportion columns used for DISSECT:", list(props.columns), flush=True)
    print("Proportion row-sum range:", row_sums.min(), "to", row_sums.max(), flush=True)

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

    dp["reference"] = str(simulated_path)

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


def copy_output(source, target):
    if Path(target).exists() and not OVERWRITE:
        return str(target)
    return shutil.copy2(source, target)


def organize_outputs(experiment_folder: Path):
    out_pred = experiment_folder / "predictions"
    out_model = experiment_folder / "models"
    out_inter = experiment_folder / "intermediate"
    for d in (out_pred, out_model, out_inter):
        d.mkdir(parents=True, exist_ok=True)

    datasets_dir = experiment_folder / "datasets"
    if datasets_dir.is_dir():
        shutil.copytree(
            datasets_dir, out_inter / "datasets", dirs_exist_ok=True,
            copy_function=copy_output
        )

    model_dirs = sorted(
        p for p in experiment_folder.glob("model*") if p.is_dir() and p != out_model
    )
    for md in model_dirs:
        shutil.copytree(md, out_model / md.name, dirs_exist_ok=True,
                        copy_function=copy_output)

    frac_files = sorted(experiment_folder.glob("*fractions*.txt"))
    for ff in frac_files:
        copy_output(ff, out_pred / ff.name)

    final_pred_path = None
    per_model = [f for f in frac_files if f.stem.split("_")[-1].isdigit()]
    ensemble = [f for f in frac_files if f not in per_model]

    if ensemble:
        final_pred_path = out_pred / ensemble[0].name
    elif per_model:
        frames = [_read_fraction_table(f) for f in per_model]
        ref = frames[0]
        aligned = [
            fr.reindex(index=ref.index, columns=ref.columns) for fr in frames
        ]
        mean_df = sum(aligned) / len(aligned)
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


def run_experiment(test_path, experiment_folder):
    experiment_folder.mkdir(parents=True, exist_ok=True)

    simulated_path = stage_pretrained_simulation(TRAIN_PATH, experiment_folder)
    print("Staged simulated reference at:", simulated_path, flush=True)

    config = build_config(
        experiment_folder=experiment_folder,
        test_path=test_path,
        simulated_path=simulated_path,
    )

    inter_dir = experiment_folder / "intermediate"
    inter_dir.mkdir(parents=True, exist_ok=True)
    dump_config(config, inter_dir / "resolved_config.json")

    datasets_dir = experiment_folder / "datasets"
    if datasets_dir.exists():
        shutil.rmtree(datasets_dir)
    print("\033[1mPreprocessing datasets\033[0m", flush=True)
    dataset(config)
    print("-----\n", flush=True)
    print("\033[1mEstimating cell type fractions\033[0m", flush=True)
    run_dissect_frac(config)

    info = organize_outputs(experiment_folder)

    return info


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

    print("\n" + "=" * 80, flush=True)
    print("Processing:", test_path, flush=True)
    print("=" * 80, flush=True)

    experiment_folder = OUTPUT_ROOT / run_id
    if experiment_folder.exists() and not OVERWRITE:
        # Rebuild an incomplete run separately so DISSECT cannot replace its
        # existing raw datasets or model checkpoints. Publish only missing files.
        with tempfile.TemporaryDirectory(prefix=f".{run_id}_", dir=OUTPUT_ROOT) as work:
            work_dir = Path(work)
            info = run_experiment(test_path, work_dir)
            shutil.copytree(work_dir, experiment_folder, dirs_exist_ok=True,
                            copy_function=copy_output)
            if info["final_prediction"]:
                relative_prediction = Path(info["final_prediction"]).relative_to(work_dir)
                info["final_prediction"] = str(experiment_folder / relative_prediction)
    else:
        info = run_experiment(test_path, experiment_folder)

    print("Models exported:", info["n_models"], flush=True)
    print("Fraction files:", info["n_fraction_files"], flush=True)
    print("Final prediction:", info["final_prediction"], flush=True)

    return {
        "run_label": RUN_LABEL,
        "train_file": str(TRAIN_PATH),
        "test_file": str(test_path),
        "run_id": run_id,
        "experiment_folder": str(experiment_folder),
        "predictions_dir": str(experiment_folder / "predictions"),
        "models_dir": str(experiment_folder / "models"),
        "intermediate_dir": str(experiment_folder / "intermediate"),
        "final_prediction": info["final_prediction"],
        "n_models": info["n_models"],
        "n_fraction_files": info["n_fraction_files"],
    }


def list_test_files():
    test_files = sorted(TEST_DIR.glob("*.h5ad"))
    if len(test_files) != 10:
        raise ValueError(f"Expected 10 pseudobulk .h5ad files in {TEST_DIR}, found {len(test_files)}")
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

    if not OVERWRITE:
        pending = []
        for test_path in selected:
            if outputs_exist(test_path):
                print(f"Skipping {test_path.stem}: predictions already exist.", flush=True)
            else:
                pending.append(test_path)
        selected = pending
    if not selected:
        print("All selected predictions already exist; nothing to run.", flush=True)
        return

    summaries = []
    for test_path in selected:
        summaries.append(run_one_test_file(test_path))

    summary_df = pd.DataFrame(summaries)
    summary_file = OUT_LOG / f"run_summary_{tag}.tsv"
    write_table(summary_df, summary_file, sep="\t", index=False)

    print("\nFinished.", flush=True)
    print("Per-file outputs under:", OUTPUT_ROOT, flush=True)
    print("Summary saved in:", summary_file, flush=True)


if __name__ == "__main__":
    main()
