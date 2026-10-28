import os
import sys
import copy
import json
import shutil
import warnings

from pathlib import Path

import anndata
import numpy as np
import pandas as pd


# =============================================================================
# DISSECT imports
# =============================================================================

_dataset = None
_run_dissect_frac = None
_import_errors = []

for _mod in (
    "dissect.dataset",
    "dissect.data",
    "dissect",
):
    try:
        _m = __import__(
            _mod,
            fromlist=["dataset"]
        )

        if hasattr(_m, "dataset"):
            _dataset = getattr(
                _m,
                "dataset"
            )
            break

    except Exception as e:
        _import_errors.append(
            f"{_mod}: {e}"
        )


for _mod in (
    "dissect.fractions",
    "dissect.dissect_frac",
    "dissect.frac",
    "dissect",
):
    try:
        _m = __import__(
            _mod,
            fromlist=["run_dissect_frac"]
        )

        if hasattr(
            _m,
            "run_dissect_frac"
        ):
            _run_dissect_frac = getattr(
                _m,
                "run_dissect_frac"
            )
            break

    except Exception as e:
        _import_errors.append(
            f"{_mod}: {e}"
        )


if (
    _dataset is None
    or _run_dissect_frac is None
):
    raise ImportError(
        "Could not import DISSECT's `dataset` "
        "and/or `run_dissect_frac`.\n"
        "Edit the IMPORTS section of this script "
        "to match your DISSECT install, e.g.:\n"
        "    from dissect.dataset import dataset\n"
        "    from dissect.fractions import "
        "run_dissect_frac\n\n"
        "Attempts made:\n  "
        + "\n  ".join(_import_errors)
    )


dataset = _dataset
run_dissect_frac = _run_dissect_frac


warnings.filterwarnings("ignore")


# =============================================================================
# 0) Paths
# =============================================================================

DATA_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/data/data_derived/"
    "real_bulk/h5ad_files"
)

TRAIN_PATH = (
    DATA_ROOT
    / "train_data"
    / "pbmc_healthy_pb.h5ad"
)

TEST_DIR = (
    DATA_ROOT
    / "test_data"
)


# =============================================================================
# Baseline naming
# =============================================================================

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

RUN_LABEL = "baseline"


# =============================================================================
# All output goes into dissect_baseline
# =============================================================================

OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/dissect_baseline"
)

OUT_LOG = (
    OUTPUT_ROOT
    / "logs"
)

OUT_FLAT_PRED = (
    OUTPUT_ROOT
    / "predictions"
)


for d in (
    OUTPUT_ROOT,
    OUT_LOG,
    OUT_FLAT_PRED,
):
    d.mkdir(
        parents=True,
        exist_ok=True
    )


SIMULATED_FILENAME = "simulated.h5ad"

STAGE_WITH_SYMLINK = True


# =============================================================================
# DISSECT configuration
# =============================================================================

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

            "hidden_units": [
                512,
                256,
                128,
                64,
            ],

            "hidden_activation": "relu6",

            "output_activation": "softmax",

            "loss": "kldivergence",

            # =================================================
            # IMPORTANT:
            # Pure supervised DISSECT baseline.
            #
            # With the modified DISSECT training implementation,
            # this means:
            #
            # - no real-data mixing
            # - no alpha sampling
            # - no X_mix construction
            # - no y_hat_real
            # - no y_hat_mix
            # - no consistency loss
            # - all 5000 steps use only regression loss
            # =================================================

            "use_consistency": False,

            "n_steps": 5000,

            "lr": 1e-5,

            "batch_size": 64,

            "dropout": None,

            "n_steps_expr": 5000,

            "expr_scaling": "p99",

        },

        "alpha_range": [
            0.1,
            0.9,
        ],

        "normalization_per_batch": "log1p-MinMax",

        "models": [
            1,
            2,
            3,
            4,
            5,
        ],

    },

}


# =============================================================================
# Stage already simulated training data
# =============================================================================

def stage_pretrained_simulation(
    train_path: Path,
    experiment_folder: Path
) -> Path:
    """
    Create a DISSECT-compatible simulated.h5ad.

    DISSECT expects adata.obs of the simulated/reference h5ad
    to contain only numeric cell-type proportions.

    String metadata columns such as 'sample' must therefore
    be removed.
    """

    experiment_folder.mkdir(
        parents=True,
        exist_ok=True
    )

    simulation_dir = (
        experiment_folder
        / "simulation"
    )

    simulation_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    target = (
        simulation_dir
        / SIMULATED_FILENAME
    )

    if (
        target.exists()
        or target.is_symlink()
    ):
        target.unlink()

    adata = anndata.read_h5ad(
        train_path
    )

    adata.var_names_make_unique()

    obs = adata.obs.copy()

    numeric_cols = []
    numeric_obs = {}

    for col in obs.columns:

        values = pd.to_numeric(
            obs[col],
            errors="coerce"
        )

        if values.notna().all():

            numeric_cols.append(col)

            numeric_obs[col] = (
                values.astype(float)
            )

    if len(numeric_cols) == 0:

        raise ValueError(
            "No numeric proportion columns found "
            "in the training h5ad obs. "
            "Your train h5ad must contain "
            "ground-truth proportions in obs."
        )

    props = pd.DataFrame(
        numeric_obs,
        index=obs.index
    )

    drop_cols = [
        c
        for c in props.columns
        if c.lower()
        in {
            "sample",
            "ds",
            "batch",
            "n_counts",
            "n_genes",
        }
    ]

    if drop_cols:

        props = props.drop(
            columns=drop_cols
        )

    if props.shape[1] == 0:

        raise ValueError(
            "After dropping metadata columns, "
            "no proportion columns remain."
        )

    row_sums = props.sum(
        axis=1
    )

    print(
        "Proportion columns used for DISSECT:",
        list(props.columns),
        flush=True
    )

    print(
        "Proportion row-sum range:",
        row_sums.min(),
        "to",
        row_sums.max(),
        flush=True
    )

    props = (
        props
        .div(
            row_sums.replace(
                0,
                np.nan
            ),
            axis=0
        )
        .fillna(0.0)
    )

    adata.obs = props

    adata.write_h5ad(
        target
    )

    return target


# =============================================================================
# Save ground truth
# =============================================================================

def save_test_truth(
    test_path: Path,
    out_file: Path,
    celltypes
):
    """
    Save cytometry ground truth from test .obs if present.

    This information is never used during fitting.
    It is retained only for downstream evaluation.
    """

    adata = anndata.read_h5ad(
        test_path
    )

    truth = (
        adata.obs
        .select_dtypes(
            include=[np.number]
        )
        .copy()
    )

    if truth.shape[1] == 0:

        print(
            "No numeric truth columns found in test .obs",
            flush=True
        )

        return None

    truth.index = (
        adata.obs_names
        .astype(str)
    )

    write_table(truth,
        out_file,
        sep="\t"
    )

    print(
        "Cytometry truth columns:",
        list(truth.columns),
        flush=True
    )

    missing = [
        c
        for c in truth.columns
        if c not in celltypes
    ]

    extra = [
        c
        for c in celltypes
        if c not in truth.columns
    ]

    if missing:

        print(
            "WARNING: truth cell types absent from reference:",
            missing,
            flush=True
        )

    if extra:

        print(
            "NOTE: reference cell types absent from truth:",
            extra,
            flush=True
        )

    return list(
        truth.columns
    )


# =============================================================================
# Build resolved DISSECT config
# =============================================================================

def build_config(
    experiment_folder: Path,
    test_path: Path,
    simulated_path: Path
) -> dict:

    cfg = copy.deepcopy(
        STANDARD_CONFIG
    )

    cfg["experiment_folder"] = str(
        experiment_folder
    )

    dp = cfg[
        "deconv_params"
    ]

    dp["test_dataset"] = str(
        test_path
    )

    dp[
        "test_dataset_format"
    ] = "h5ad"

    dp[
        "test_dataset_type"
    ] = "bulk"

    dp["reference"] = str(
        simulated_path
    )

    dp["simulated"] = True

    # Explicitly enforce the supervised baseline
    dp["network_params"][
        "use_consistency"
    ] = False

    return cfg


# =============================================================================
# Save resolved configuration
# =============================================================================

def dump_config(
    cfg: dict,
    path: Path
) -> None:
    """
    Save the resolved config as JSON.
    """

    with open(
        path,
        "w"
    ) as fh:

        json.dump(
            cfg,
            fh,
            indent=2,
            default=str
        )


# =============================================================================
# Read DISSECT fraction output
# =============================================================================

def _read_fraction_table(
    path: Path
) -> pd.DataFrame:

    return pd.read_csv(
        path,
        sep="\t",
        index_col=0
    )


# =============================================================================
# Organize DISSECT output
# =============================================================================

def organize_outputs(
    experiment_folder: Path
):

    out_pred = (
        experiment_folder
        / "predictions"
    )

    out_model = (
        experiment_folder
        / "models"
    )

    out_inter = (
        experiment_folder
        / "intermediate"
    )

    for d in (
        out_pred,
        out_model,
        out_inter,
    ):

        d.mkdir(
            parents=True,
            exist_ok=True
        )

    datasets_dir = (
        experiment_folder
        / "datasets"
    )

    if datasets_dir.is_dir():

        shutil.copytree(
            datasets_dir,
            out_inter / "datasets",
            dirs_exist_ok=True,
            copy_function=copy_output,
        )

    model_dirs = sorted(
        p
        for p
        in experiment_folder.glob(
            "model*"
        )
        if p.is_dir() and p != out_model
    )

    for md in model_dirs:

        shutil.copytree(
            md,
            out_model / md.name,
            dirs_exist_ok=True,
            copy_function=copy_output,
        )

    frac_files = sorted(
        experiment_folder.glob(
            "*fractions*.txt"
        )
    )

    for ff in frac_files:

        copy_output(
            ff,
            out_pred / ff.name
        )

    final_pred_path = None

    per_model = [
        f
        for f in frac_files
        if f.stem
        .split("_")[-1]
        .isdigit()
    ]

    ensemble = [
        f
        for f in frac_files
        if f not in per_model
    ]

    if ensemble:

        final_pred_path = (
            out_pred
            / ensemble[0].name
        )

    elif per_model:

        frames = [
            _read_fraction_table(f)
            for f in per_model
        ]

        ref = frames[0]

        aligned = [
            fr.reindex(
                index=ref.index,
                columns=ref.columns
            )
            for fr in frames
        ]

        mean_df = (
            sum(aligned)
            / len(aligned)
        )

        row_sums = (
            mean_df
            .sum(axis=1)
            .replace(
                0,
                np.nan
            )
        )

        mean_df = (
            mean_df
            .div(
                row_sums,
                axis=0
            )
            .fillna(0.0)
        )

        final_pred_path = (
            out_pred
            / "dissect_fractions_ensemble.txt"
        )

        write_table(mean_df,
            final_pred_path,
            sep="\t"
        )

    return {

        "n_models":
            len(model_dirs),

        "n_fraction_files":
            len(frac_files),

        "final_prediction":
            (
                str(final_pred_path)
                if final_pred_path
                is not None
                else ""
            ),

    }


# =============================================================================
# Run one real bulk test dataset
# =============================================================================

def run_one_test_file(
    test_path: Path
) -> dict:

    test_path = Path(
        test_path
    )

    run_id = (
        test_path.stem
    )

    pred_file = OUT_FLAT_PRED / f"{run_id}_dissect_{RUN_LABEL}_proportions.txt"
    if pred_file.exists() and not OVERWRITE:
        print(f"Skipping {run_id}: prediction exists: {pred_file}", flush=True)
        return {
            "run_label": RUN_LABEL, "test_file": str(test_path),
            "run_id": run_id, "prediction_file": str(pred_file),
            "status": "skipped",
        }


    print(
        "\n" + "=" * 80,
        flush=True
    )

    print(
        "Processing:",
        test_path,
        flush=True
    )

    print(
        "=" * 80,
        flush=True
    )

    experiment_folder = (
        OUTPUT_ROOT
        / run_id
    )

    experiment_folder.mkdir(
        parents=True,
        exist_ok=True
    )

    # ---------------------------------------------------------
    # Stage simulated training/reference data
    # ---------------------------------------------------------

    simulated_path = (
        stage_pretrained_simulation(
            TRAIN_PATH,
            experiment_folder
        )
    )

    print(
        "Staged simulated reference at:",
        simulated_path,
        flush=True
    )

    ref_adata = (
        anndata.read_h5ad(
            simulated_path
        )
    )

    celltypes = list(
        ref_adata.obs.columns
    )

    del ref_adata

    # ---------------------------------------------------------
    # Save truth for downstream evaluation only
    # ---------------------------------------------------------

    inter_dir = (
        experiment_folder
        / "intermediate"
    )

    inter_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    truth_cols = save_test_truth(
        test_path,
        inter_dir
        / "cytometry_truth.tsv",
        celltypes
    )

    # ---------------------------------------------------------
    # Build baseline config
    # ---------------------------------------------------------

    config = build_config(
        experiment_folder=experiment_folder,
        test_path=test_path,
        simulated_path=simulated_path
    )

    dump_config(
        config,
        inter_dir
        / "resolved_config.json"
    )

    print(
        "Consistency regularization:",
        config[
            "deconv_params"
        ][
            "network_params"
        ][
            "use_consistency"
        ],
        flush=True
    )

    # Safety check: baseline must always be False.
    if config[
        "deconv_params"
    ][
        "network_params"
    ][
        "use_consistency"
    ]:

        raise RuntimeError(
            "Baseline run requested but "
            "use_consistency=True."
        )

    # ---------------------------------------------------------
    # Recreate preprocessing data
    # ---------------------------------------------------------

    datasets_dir = (
        experiment_folder
        / "datasets"
    )

    if datasets_dir.exists():

        shutil.rmtree(
            datasets_dir
        )

    print(
        "\033[1mPreprocessing datasets\033[0m",
        flush=True
    )

    dataset(
        config
    )

    print(
        "-----\n",
        flush=True
    )

    # ---------------------------------------------------------
    # Fraction estimation
    #
    # Modified DISSECT implementation reads:
    #
    # network_params["use_consistency"] == False
    #
    # and therefore trains only on X_sim / y_sim.
    # ---------------------------------------------------------

    print(
        "\033[1mEstimating cell type fractions "
        "(supervised baseline; no consistency loss)"
        "\033[0m",
        flush=True
    )

    run_dissect_frac(
        config
    )

    # ---------------------------------------------------------
    # Organize results
    # ---------------------------------------------------------

    info = organize_outputs(
        experiment_folder
    )

    flat_pred = ""

    if info[
        "final_prediction"
    ]:

        flat_pred = (
            OUT_FLAT_PRED
            / (
                f"{run_id}_"
                f"dissect_{RUN_LABEL}_"
                f"proportions.txt"
            )
        )

        copy_output(
            info["final_prediction"],
            flat_pred
        )

        flat_pred = str(
            flat_pred
        )

    print(
        "Models exported:",
        info["n_models"],
        flush=True
    )

    print(
        "Fraction files:",
        info["n_fraction_files"],
        flush=True
    )

    print(
        "Final prediction:",
        info["final_prediction"],
        flush=True
    )

    print(
        "Flat copy:",
        flat_pred,
        flush=True
    )

    return {

        "run_label":
            RUN_LABEL,

        "use_consistency":
            False,

        "train_file":
            str(TRAIN_PATH),

        "test_file":
            str(test_path),

        "run_id":
            run_id,

        "experiment_folder":
            str(
                experiment_folder
            ),

        "predictions_dir":
            str(
                experiment_folder
                / "predictions"
            ),

        "models_dir":
            str(
                experiment_folder
                / "models"
            ),

        "intermediate_dir":
            str(
                experiment_folder
                / "intermediate"
            ),

        "final_prediction":
            info[
                "final_prediction"
            ],

        "flat_prediction":
            flat_pred,

        "has_truth":
            truth_cols is not None,

        "n_models":
            info[
                "n_models"
            ],

        "n_fraction_files":
            info[
                "n_fraction_files"
            ],

    }


# =============================================================================
# Test files
# =============================================================================

def list_test_files():

    test_files = sorted(
        TEST_DIR.glob(
            "*.h5ad"
        )
    )
    if len(test_files) != 8:
        raise ValueError(f"Expected 8 real-bulk .h5ad files in {TEST_DIR}, found {len(test_files)}")

    if len(test_files) == 0:

        raise FileNotFoundError(
            f"No test .h5ad files found in: "
            f"{TEST_DIR}"
        )

    return test_files


# =============================================================================
# Main
# =============================================================================

def main():
    print("Overwrite existing:", OVERWRITE, flush=True)

    if not TRAIN_PATH.exists():

        raise FileNotFoundError(
            f"Training file not found: "
            f"{TRAIN_PATH}"
        )

    if not TEST_DIR.exists():

        raise FileNotFoundError(
            f"Test directory not found: "
            f"{TEST_DIR}"
        )

    test_files = (
        list_test_files()
    )

    # ---------------------------------------------------------
    # Resolve SLURM array task
    # ---------------------------------------------------------

    if len(sys.argv) > 1:

        task_id = int(
            sys.argv[1]
        )

    elif (
        "SLURM_ARRAY_TASK_ID"
        in os.environ
    ):

        task_id = int(
            os.environ[
                "SLURM_ARRAY_TASK_ID"
            ]
        )

    else:

        task_id = None

    # ---------------------------------------------------------
    # Select test file
    # ---------------------------------------------------------

    if task_id is None:

        selected = (
            test_files
        )

        tag = "all"

    else:

        if (
            task_id < 0
            or task_id >= len(test_files)
        ):

            raise IndexError(
                f"Task id {task_id} "
                f"out of range: "
                f"{len(test_files)} "
                f"test files found."
            )

        selected = [
            test_files[
                task_id
            ]
        ]

        tag = (
            f"task{task_id}"
        )

    # ---------------------------------------------------------
    # Run information
    # ---------------------------------------------------------

    print(
        "Run label:",
        RUN_LABEL,
        flush=True
    )

    print(
        "DISSECT mode: SUPERVISED BASELINE",
        flush=True
    )

    print(
        "Consistency loss: OFF",
        flush=True
    )

    print(
        "Training file:",
        TRAIN_PATH,
        flush=True
    )

    print(
        "Total test files:",
        len(test_files),
        flush=True
    )

    print(
        "This task processes:",
        [
            str(p)
            for p in selected
        ],
        flush=True
    )

    print(
        "Output root:",
        OUTPUT_ROOT,
        flush=True
    )

    # ---------------------------------------------------------
    # Process selected dataset
    # ---------------------------------------------------------

    summaries = []

    for test_path in selected:

        summaries.append(
            run_one_test_file(
                test_path
            )
        )

    # ---------------------------------------------------------
    # Save task summary
    # ---------------------------------------------------------

    summary_df = pd.DataFrame(
        summaries
    )

    summary_file = (
        OUT_LOG
        / f"run_summary_{tag}.tsv"
    )

    write_table(summary_df,
        summary_file,
        sep="\t",
        index=False
    )

    print(
        "\nFinished.",
        flush=True
    )

    print(
        "Per-file outputs under:",
        OUTPUT_ROOT,
        flush=True
    )

    print(
        "Flat predictions in:",
        OUT_FLAT_PRED,
        flush=True
    )

    print(
        "Summary saved in:",
        summary_file,
        flush=True
    )


if __name__ == "__main__":
    main()
