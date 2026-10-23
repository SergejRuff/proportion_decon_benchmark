#!/usr/bin/env python3

import os


os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")

import ast
import copy
import inspect
import json
import random
import re
import shutil
import textwrap
import time
import traceback
import warnings
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import tensorflow as tf



_dataset = None
_run_dissect_frac = None
_import_errors = []

for _module_name in ("dissect.dataset", "dissect.data", "dissect"):
    try:
        _module = __import__(_module_name, fromlist=["dataset"])
        if hasattr(_module, "dataset"):
            _dataset = getattr(_module, "dataset")
            break
    except Exception as error:  # noqa: BLE001
        _import_errors.append(f"{_module_name}: {error}")

for _module_name in (
    "dissect.fractions",
    "dissect.dissect_frac",
    "dissect.frac",
    "dissect",
):
    try:
        _module = __import__(
            _module_name,
            fromlist=["run_dissect_frac"],
        )
        if hasattr(_module, "run_dissect_frac"):
            _run_dissect_frac = getattr(
                _module,
                "run_dissect_frac",
            )
            break
    except Exception as error:  # noqa: BLE001
        _import_errors.append(f"{_module_name}: {error}")

if _dataset is None or _run_dissect_frac is None:
    raise ImportError(
        "Could not import DISSECT's `dataset` and/or "
        "`run_dissect_frac`.\n"
        "Import attempts:\n  "
        + "\n  ".join(_import_errors)
    )

dataset = _dataset
run_dissect_frac_original = _run_dissect_frac

warnings.filterwarnings("ignore")



DATA_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/data/data_derived/"
    "covid_immune_atlas/train_test_data"
)

TRAIN_PATH = DATA_ROOT / "train_bulk.h5ad"
TEST_DIR = DATA_ROOT / "test"

OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/dissect_cov_10seeds"
)

RUNS_ROOT = OUTPUT_ROOT / "runs"
OUT_PRED = OUTPUT_ROOT / "predictions"
OUT_PER_MODEL = OUTPUT_ROOT / "per_model"
OUT_LOG = OUTPUT_ROOT / "logs"
SHARED_ROOT = OUTPUT_ROOT / "shared"

for directory in (
    OUTPUT_ROOT,
    RUNS_ROOT,
    OUT_PRED,
    OUT_PER_MODEL,
    OUT_LOG,
    SHARED_ROOT,
):
    directory.mkdir(parents=True, exist_ok=True)

# Each array task owns one test dataset and its shared metadata/reference files.
ARRAY_TASK_ID = os.environ.get("SLURM_ARRAY_TASK_ID", "")
SHARD_SUFFIX = f"_task{ARRAY_TASK_ID}" if ARRAY_TASK_ID else ""
SUMMARY_FILE = OUT_LOG / f"run_summary{SHARD_SUFFIX}.tsv"
TIMINGS_FILE = OUT_LOG / f"run_timings{SHARD_SUFFIX}.tsv"
STAGED_REFERENCE = SHARED_ROOT / f"simulated{SHARD_SUFFIX}.h5ad"

# Columns exported to the dedicated timing dataset (all durations in ms).
TIMING_COLUMNS = [
    "dataset",
    "outer_seed",
    "status",
    "preprocess_ms",
    "train_predict_ms",
    "organize_ms",
    "total_ms",
    "completed_at",
]



# Ten independent outer DISSECT runs per test dataset.
RUN_SEEDS = list(range(10))

# The original Python DISSECT default is a five-member ensemble.
DEFAULT_MODELS = [1, 2, 3, 4, 5]
N_INTERNAL_MODELS = len(DEFAULT_MODELS)

OVERWRITE = False
CONTINUE_ON_ERROR = True



DEFAULT_CONFIG = {
    "experiment_folder": None,

    "simulation_params": {
        "scdata": str(TRAIN_PATH),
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
        "models": DEFAULT_MODELS.copy(),
    },
}



def make_seed_offset_runner(original_function):
    """Copy run_dissect_frac and add a validated internal seed offset."""
    try:
        source = textwrap.dedent(
            inspect.getsource(original_function)
        )
    except (OSError, TypeError) as error:
        raise RuntimeError(
            "Could not inspect the installed `run_dissect_frac` source. "
            "Install DISSECT from source rather than from a stripped binary."
        ) from error

    tree = ast.parse(source)

    function_nodes = [
        node
        for node in tree.body
        if isinstance(
            node,
            (ast.FunctionDef, ast.AsyncFunctionDef),
        )
    ]

    if len(function_nodes) != 1:
        raise RuntimeError(
            "Expected exactly one function in the inspected "
            "`run_dissect_frac` source."
        )

    function_node = function_nodes[0]
    patched_name = "_run_dissect_frac_with_seed_offset"
    function_node.name = patched_name

    # Add `seed_offset=0` without changing any existing argument defaults.
    function_node.args.args.append(
        ast.arg(arg="seed_offset")
    )
    function_node.args.defaults.append(
        ast.Constant(value=0)
    )

    class SeedLoopTransformer(ast.NodeTransformer):
        def __init__(self):
            self.replacement_count = 0

        def visit_For(self, node):  # noqa: N802
            self.generic_visit(node)

            if not (
                isinstance(node.target, ast.Name)
                and node.target.id == "seed"
            ):
                return node

            constants = {
                child.value
                for child in ast.walk(node.iter)
                if isinstance(child, ast.Constant)
                and isinstance(child.value, str)
            }

            is_models_loop = {
                "deconv_params",
                "models",
            }.issubset(constants)

            if not is_models_loop:
                return node

            seed_assignment = ast.parse(
                "seed = int(seed_offset) + int(seed)"
            ).body[0]

            node.body.insert(0, seed_assignment)
            self.replacement_count += 1
            return node

    transformer = SeedLoopTransformer()
    tree = transformer.visit(tree)
    ast.fix_missing_locations(tree)

    if transformer.replacement_count != 1:
        raise RuntimeError(
            "Expected to patch exactly one DISSECT model-seed loop, "
            f"but patched {transformer.replacement_count}. "
            "The installed DISSECT implementation may differ from the "
            "original Python implementation."
        )

    namespace = dict(original_function.__globals__)

    exec(
        compile(
            tree,
            filename="<seeded_dissect_frac>",
            mode="exec",
        ),
        namespace,
    )

    return namespace[patched_name]


run_dissect_frac_seeded = make_seed_offset_runner(
    run_dissect_frac_original
)



def set_outer_seed(seed):
    """Seed Python, NumPy, and TensorFlow before each outer run."""
    seed = int(seed)

    random.seed(seed)
    np.random.seed(seed)
    tf.random.set_seed(seed)


def internal_member_seeds(run_seed):
    """
    Return the five non-overlapping internal seeds for one outer run.

    run_seed 0 -> 0, 1, 2, 3, 4
    run_seed 1 -> 5, 6, 7, 8, 9
    ...
    run_seed 9 -> 45, 46, 47, 48, 49
    """
    seed_offset = int(run_seed) * N_INTERNAL_MODELS
    return [
        seed_offset + member
        for member in range(N_INTERNAL_MODELS)
    ]


def timestamp():
    """Human-readable local timestamp for the summary rows."""
    return time.strftime("%Y-%m-%d %H:%M:%S")


def elapsed_ms(start_perf):
    """Milliseconds elapsed since a time.perf_counter() reading."""
    return round((time.perf_counter() - start_perf) * 1000.0, 1)



def extract_run_number(path):
    match = re.search(
        r"pseudobulk_run_(\d+)$",
        Path(path).stem,
    )
    return int(match.group(1)) if match else float("inf")


def stage_pretrained_simulation(train_path, target_path):
    """
    Create one DISSECT-compatible fixed simulated/reference h5ad.

    The training expression matrix is unchanged. The obs table is restricted
    to numeric cell-type proportions and each row is normalized to sum to one.
    """
    train_path = Path(train_path)
    target_path = Path(target_path)

    if (
        target_path.exists()
        and not OVERWRITE
        and target_path.stat().st_mtime
        >= train_path.stat().st_mtime
    ):
        print("Using existing staged reference:", target_path)
        return target_path

    target_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    adata = anndata.read_h5ad(train_path)
    adata.var_names_make_unique()

    numeric_obs = {}

    for column in adata.obs.columns:
        values = pd.to_numeric(
            adata.obs[column],
            errors="coerce",
        )

        if values.notna().all():
            numeric_obs[column] = values.astype(float)

    if not numeric_obs:
        raise ValueError(
            "No fully numeric proportion columns were found in "
            f"{train_path} .obs."
        )

    proportions = pd.DataFrame(
        numeric_obs,
        index=adata.obs_names,
    )

    metadata_columns = [
        column
        for column in proportions.columns
        if column.lower()
        in {
            "sample",
            "ds",
            "batch",
            "n_counts",
            "n_genes",
        }
    ]

    if metadata_columns:
        proportions = proportions.drop(
            columns=metadata_columns
        )

    if proportions.shape[1] == 0:
        raise ValueError(
            "No proportion columns remain after removing numeric metadata."
        )

    row_sums = proportions.sum(axis=1)

    if (row_sums <= 0).any():
        bad_samples = list(
            proportions.index[row_sums <= 0][:10]
        )
        raise ValueError(
            "Training proportions contain rows with non-positive sums. "
            f"Examples: {bad_samples}"
        )

    proportions = proportions.div(
        row_sums,
        axis=0,
    )

    adata.obs = proportions
    adata.write_h5ad(target_path)

    print("Staged fixed simulated reference:", target_path)
    print(
        "Proportion columns:",
        list(proportions.columns),
    )

    return target_path


def build_config(
    experiment_folder,
    test_path,
    simulated_path,
):
    """Resolve paths while preserving the supplied DISSECT defaults."""
    config = copy.deepcopy(DEFAULT_CONFIG)

    experiment_folder = Path(experiment_folder)
    test_path = Path(test_path)
    simulated_path = Path(simulated_path)

    config["experiment_folder"] = str(
        experiment_folder
    )

    config["simulation_params"]["scdata"] = str(
        TRAIN_PATH
    )

    deconv = config["deconv_params"]
    deconv["test_dataset"] = str(test_path)
    deconv["test_dataset_format"] = "h5ad"
    deconv["reference"] = str(simulated_path)
    deconv["simulated"] = True

 
    if deconv["models"] != [1, 2, 3, 4, 5]:
        raise RuntimeError(
            "The resolved configuration no longer contains the "
            "default five-model ensemble."
        )

    return config


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with path.open("w") as handle:
        json.dump(
            value,
            handle,
            indent=2,
            default=str,
        )


def read_fraction_table(path):
    return pd.read_csv(
        path,
        sep="\t",
        index_col=0,
    )


def normalized_ensemble(frames):
    reference = frames[0]

    aligned = [
        frame.reindex(
            index=reference.index,
            columns=reference.columns,
        )
        for frame in frames
    ]

    result = sum(aligned) / len(aligned)
    row_sums = result.sum(axis=1).replace(
        0,
        np.nan,
    )

    return result.div(
        row_sums,
        axis=0,
    ).fillna(0.0)


def organize_outputs(
    experiment_folder,
    run_seed,
    run_id,
):
    """
    Export the default five-member ensemble and the five member predictions.
    """
    experiment_folder = Path(experiment_folder)

    ensemble_source = (
        experiment_folder
        / "dissect_fractions.txt"
    )

    member_sources = [
        experiment_folder
        / f"dissect_fractions_{index}.txt"
        for index in range(N_INTERNAL_MODELS)
    ]

    missing_members = [
        str(path)
        for path in member_sources
        if not path.exists()
    ]

    if missing_members:
        raise FileNotFoundError(
            "DISSECT did not produce all five default member predictions:\n"
            + "\n".join(missing_members)
        )

    member_frames = [
        read_fraction_table(path)
        for path in member_sources
    ]

    reconstructed_ensemble = normalized_ensemble(
        member_frames
    )

    if ensemble_source.exists():
        ensemble = read_fraction_table(
            ensemble_source
        )

        ensemble = ensemble.reindex(
            index=reconstructed_ensemble.index,
            columns=reconstructed_ensemble.columns,
        )

        reconstruction_error = float(
            np.nanmax(
                np.abs(
                    ensemble.to_numpy()
                    - reconstructed_ensemble.to_numpy()
                )
            )
        )
    else:
        ensemble = reconstructed_ensemble
        reconstruction_error = 0.0

    prediction_dir = OUT_PRED / f"seed_{run_seed}"
    prediction_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    prediction_file = (
        prediction_dir
        / f"{run_id}_dissect_fractions.tsv"
    )

    ensemble.to_csv(
        prediction_file,
        sep="\t",
    )

    per_model_dir = (
        OUT_PER_MODEL
        / f"seed_{run_seed}"
        / run_id
    )

    per_model_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    actual_seeds = internal_member_seeds(
        run_seed
    )

    for member_index, (
        member_frame,
        actual_seed,
    ) in enumerate(
        zip(member_frames, actual_seeds)
    ):
        member_file = (
            per_model_dir
            / (
                f"model_{member_index}_"
                f"actual_seed_{actual_seed}.tsv"
            )
        )

        member_frame.to_csv(
            member_file,
            sep="\t",
        )

  
    model_directories = sorted(
        path
        for path in experiment_folder.iterdir()
        if path.is_dir()
        and re.fullmatch(
            r"model_?\d+",
            path.name,
        )
    )

    return {
        "prediction_file": str(prediction_file),
        "per_model_directory": str(per_model_dir),
        "n_internal_models": len(member_frames),
        "n_saved_model_directories": len(
            model_directories
        ),
        "ensemble_reconstruction_max_error":
            reconstruction_error,
    }


def run_complete(run_seed, run_id):
    prediction_file = (
        OUT_PRED
        / f"seed_{run_seed}"
        / f"{run_id}_dissect_fractions.tsv"
    )

    per_model_dir = (
        OUT_PER_MODEL
        / f"seed_{run_seed}"
        / run_id
    )

    member_files = list(
        per_model_dir.glob(
            "model_*_actual_seed_*.tsv"
        )
    )

    return (
        prediction_file.exists()
        and len(member_files)
        == N_INTERNAL_MODELS
    )


def run_one_seed(
    test_path,
    run_seed,
    simulated_path,
):
    run_start = time.perf_counter()

    test_path = Path(test_path)
    run_seed = int(run_seed)
    run_id = test_path.stem

    member_seeds = internal_member_seeds(
        run_seed
    )
    seed_offset = member_seeds[0]

    if (
        not OVERWRITE
        and run_complete(run_seed, run_id)
    ):
        print(
            f"SKIP | dataset={run_id} | "
            f"outer seed={run_seed} | already complete"
        )

        return {
            "dataset": run_id,
            "outer_seed": run_seed,
            "internal_model_count": N_INTERNAL_MODELS,
            "internal_model_seeds": ",".join(
                map(str, member_seeds)
            ),
            "prediction_file": str(
                OUT_PRED
                / f"seed_{run_seed}"
                / f"{run_id}_dissect_fractions.tsv"
            ),
            "per_model_directory": str(
                OUT_PER_MODEL
                / f"seed_{run_seed}"
                / run_id
            ),
            "n_saved_model_directories": np.nan,
            "ensemble_reconstruction_max_error": np.nan,
            # Nothing was executed for a skipped run.
            "preprocess_ms": np.nan,
            "train_predict_ms": np.nan,
            "organize_ms": np.nan,
            "total_ms": elapsed_ms(run_start),
            "status": "skipped_complete",
            "error": "",
            "completed_at": timestamp(),
        }

    experiment_folder = (
        RUNS_ROOT
        / f"seed_{run_seed}"
        / run_id
    )

    if experiment_folder.exists():
        shutil.rmtree(experiment_folder)

    experiment_folder.mkdir(
        parents=True,
        exist_ok=True,
    )

  
    (experiment_folder / "simulation").mkdir(
        parents=True,
        exist_ok=True,
    )

    config = build_config(
        experiment_folder=experiment_folder,
        test_path=test_path,
        simulated_path=simulated_path,
    )

    dump_json(
        config,
        experiment_folder
        / "resolved_config.json",
    )

    seed_metadata = {
        "outer_seed": run_seed,
        "seed_offset": seed_offset,
        "internal_model_seeds": member_seeds,
        "models_config": DEFAULT_MODELS,
    }

    dump_json(
        seed_metadata,
        experiment_folder
        / "seed_metadata.json",
    )

    print("\n" + "=" * 80)
    print(
        f"Dataset: {run_id} | "
        f"outer seed: {run_seed}"
    )
    print(
        "Default ensemble models:",
        DEFAULT_MODELS,
    )
    print(
        "Actual internal seeds:",
        member_seeds,
    )
    print(
        "Experiment folder:",
        experiment_folder,
    )
    print("=" * 80)

    set_outer_seed(seed_offset)

    print("Preprocessing datasets with the default DISSECT configuration")
    preprocess_start = time.perf_counter()
    dataset(config)
    preprocess_ms = elapsed_ms(preprocess_start)

    print(
        "Estimating cell-type fractions with "
        "5 default internal models"
    )

 
    train_predict_start = time.perf_counter()
    run_dissect_frac_seeded(
        config,
        seed_offset=seed_offset,
    )
    train_predict_ms = elapsed_ms(train_predict_start)

    organize_start = time.perf_counter()
    output_info = organize_outputs(
        experiment_folder=experiment_folder,
        run_seed=run_seed,
        run_id=run_id,
    )
    organize_ms = elapsed_ms(organize_start)

    if (
        output_info["n_internal_models"]
        != N_INTERNAL_MODELS
    ):
        raise RuntimeError(
            "The run did not produce exactly five internal model outputs."
        )

    tf.keras.backend.clear_session()

    return {
        "dataset": run_id,
        "outer_seed": run_seed,
        "internal_model_count": N_INTERNAL_MODELS,
        "internal_model_seeds": ",".join(
            map(str, member_seeds)
        ),
        "prediction_file":
            output_info["prediction_file"],
        "per_model_directory":
            output_info["per_model_directory"],
        "n_saved_model_directories":
            output_info[
                "n_saved_model_directories"
            ],
        "ensemble_reconstruction_max_error":
            output_info[
                "ensemble_reconstruction_max_error"
            ],
        "preprocess_ms": preprocess_ms,
        "train_predict_ms": train_predict_ms,
        "organize_ms": organize_ms,
        "total_ms": elapsed_ms(run_start),
        "status": "complete",
        "error": "",
        "completed_at": timestamp(),
    }


def select_test_files(test_files):
    """Select one dataset per array task, keeping all outer seeds for that file."""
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

    if not test_files:
        raise FileNotFoundError(
            "No pseudobulk_run_*.h5ad files were found in "
            f"{TEST_DIR}"
        )

    test_files = select_test_files(test_files)

    simulated_path = stage_pretrained_simulation(
        TRAIN_PATH,
        STAGED_REFERENCE,
    )

    print("Training reference:", TRAIN_PATH)
    print("Staged reference:", simulated_path)
    print("Number of test datasets:", len(test_files))
    print("Outer seeds:", RUN_SEEDS)
    print(
        "Internal models per outer run:",
        N_INTERNAL_MODELS,
    )
    print("Output root:", OUTPUT_ROOT)

    summaries = []

    
    for test_path in test_files:
        for run_seed in RUN_SEEDS:
            call_start = time.perf_counter()

           
            try:
                result = run_one_seed(
                    test_path=test_path,
                    run_seed=run_seed,
                    simulated_path=simulated_path,
                )

            except (Exception, SystemExit) as error:  # noqa: BLE001
                run_id = Path(test_path).stem
                member_seeds = internal_member_seeds(
                    run_seed
                )

                print(
                    f"FAILED | dataset={run_id} | "
                    f"outer seed={run_seed} | {error}",
                    flush=True,
                )

                traceback.print_exc()

                result = {
                    "dataset": run_id,
                    "outer_seed": int(run_seed),
                    "internal_model_count":
                        N_INTERNAL_MODELS,
                    "internal_model_seeds": ",".join(
                        map(str, member_seeds)
                    ),
                    "prediction_file": "",
                    "per_model_directory": "",
                    "n_saved_model_directories":
                        np.nan,
                    "ensemble_reconstruction_max_error":
                        np.nan,
                    
                    "preprocess_ms": np.nan,
                    "train_predict_ms": np.nan,
                    "organize_ms": np.nan,
                    "total_ms": elapsed_ms(call_start),
                    "status": "failed",
                    "error": str(error),
                    "completed_at": timestamp(),
                }

                if not CONTINUE_ON_ERROR:
                    raise

            summaries.append(result)

            summary_df = pd.DataFrame(summaries)
            summary_df.to_csv(
                SUMMARY_FILE,
                sep="\t",
                index=False,
            )

 
            summary_df.reindex(
                columns=TIMING_COLUMNS
            ).to_csv(
                TIMINGS_FILE,
                sep="\t",
                index=False,
            )

            tf.keras.backend.clear_session()

    print("\nFinished all datasets and outer seeds.")
    print("Predictions:", OUT_PRED)
    print("Per-model predictions:", OUT_PER_MODEL)
    print("Full DISSECT run folders:", RUNS_ROOT)
    print("Summary:", SUMMARY_FILE)
    print("Timings:", TIMINGS_FILE)


if __name__ == "__main__":
    main()
