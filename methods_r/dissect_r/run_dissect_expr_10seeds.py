#!/usr/bin/env python3
"""Run DISSECT's cell-type expression estimation across ten seeds.

The reference is the same simulated pseudobulk used by the R workflow, with the
per-cell-type layers reconstructed from `used_samples_by_ct`. Ground-truth
proportions are supplied for the test data in place of predicted fractions, so
the comparison isolates the expression model.
"""

import copy
import gc
import os
import random
import shutil
import sys
import time
import traceback
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

warnings.filterwarnings("ignore")

# =============================================================================
# 0) Paths
# =============================================================================

PROJ = Path("/mnt/ceph-hdd/cold/nhr_ni_starter_26854")

INPUT_ROOT = (
    PROJ
    / "bulk_deconvolution/output/r_implementations/dissect_10seeds_default5"
    / "needed_for_expr"
    / "python"
)

TRAIN_DIR = INPUT_ROOT / "train"
TEST_DIR = INPUT_ROOT / "test"

OUTPUT_ROOT = PROJ / "bulk_deconvolution/output/dissect_cov_10seeds_expr"

OUT_EXPR = OUTPUT_ROOT / "expression"
OUT_LOG = OUTPUT_ROOT / "logs"
OUT_WORK = OUTPUT_ROOT / "work"

for directory in [OUTPUT_ROOT, OUT_EXPR, OUT_LOG, OUT_WORK]:
    directory.mkdir(parents=True, exist_ok=True)

# =============================================================================
# 1) Settings
#
# Every network parameter is left at the shipped DISSECT default. Only the seed
# varies across runs.
# =============================================================================

SEEDS = list(range(10))

NORMALIZE_SIMULATED = "cpm"
NORMALIZE_TEST = "cpm"
N_STEPS_EXPR = 5000
EXPR_SCALING = "p99"

OVERWRITE = False

# The intermediate h5ad files DISSECT writes are large. Removing them after the
# per-cell-type matrices have been extracted keeps disk use bounded.
KEEP_H5AD = False

ARRAY_TASK_ID = os.environ.get("SLURM_ARRAY_TASK_ID")
SHARD = f"_task{ARRAY_TASK_ID}" if ARRAY_TASK_ID is not None else ""

SUMMARY_FILE = OUT_LOG / f"expression_summary{SHARD}.tsv"


# =============================================================================
# 2) Helpers
# =============================================================================

def log(message):
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{stamp}] {message}", flush=True)


def set_all_seeds(seed):
    """Seed every generator DISSECT's expression model draws from.

    dissect_expr.py sets no seed of its own, so reproducibility depends
    entirely on seeding before the call.
    """
    seed = int(seed)

    os.environ["PYTHONHASHSEED"] = str(seed)
    random.seed(seed)
    np.random.seed(seed)

    import tensorflow as tf

    tf.random.set_seed(seed)

    try:
        tf.keras.utils.set_random_seed(seed)
    except AttributeError:
        pass


def read_lines(path):
    with open(path) as handle:
        return [line.rstrip("\n") for line in handle]


def read_matrix(path):
    """Read a Matrix Market file as a dense float32 array."""
    matrix = scipy.io.mmread(str(path))

    if sp.issparse(matrix):
        matrix = matrix.toarray()

    return np.asarray(matrix, dtype=np.float32)


def load_reference():
    """Assemble the simulated reference as an AnnData object.

    `.X` holds the simulated pseudobulk, `.obs` the simulated proportions and
    `.layers` one matrix per cell type, matching what
    `dissect.PropsSimulator.simulator.simulate(save_expr=True)` produces.
    """
    import anndata as ad

    log("Loading reference matrices")

    X = read_matrix(TRAIN_DIR / "X.mtx")
    genes = read_lines(TRAIN_DIR / "genes.txt")
    samples = read_lines(TRAIN_DIR / "samples.txt")
    celltypes = read_lines(TRAIN_DIR / "celltypes.txt")

    props = pd.read_table(TRAIN_DIR / "props.tsv", index_col=0)
    props = props.loc[samples, celltypes]

    if X.shape != (len(samples), len(genes)):
        raise ValueError(
            f"Reference X has shape {X.shape}, expected "
            f"{(len(samples), len(genes))}"
        )

    adata = ad.AnnData(X)
    adata.var_names = genes
    adata.obs_names = samples

    for celltype in celltypes:
        adata.obs[celltype] = props[celltype].to_numpy(dtype=np.float32)

    index = pd.read_table(TRAIN_DIR / "layers" / "layer_index.tsv")

    for _, row in index.iterrows():
        celltype = row["celltype"]
        path = TRAIN_DIR / "layers" / row["file"]

        log(f"  layer: {celltype}")
        layer = read_matrix(path)

        if layer.shape != X.shape:
            raise ValueError(
                f"Layer '{celltype}' has shape {layer.shape}, expected {X.shape}"
            )

        adata.layers[celltype] = layer

    log(
        f"Reference: {adata.n_obs} samples x {adata.n_vars} genes | "
        f"{len(celltypes)} layers"
    )

    return adata, celltypes


def load_test(dataset_dir, celltypes):
    """Read one prepared test dataset and its ground-truth proportions."""
    import anndata as ad

    X = read_matrix(dataset_dir / "X.mtx")
    genes = read_lines(dataset_dir / "genes.txt")
    samples = read_lines(dataset_dir / "samples.txt")

    adata = ad.AnnData(X)
    adata.var_names = genes
    adata.obs_names = samples

    fractions = pd.read_table(dataset_dir / "fractions.tsv", index_col=0)
    fractions = fractions.loc[samples, celltypes]

    return adata, fractions


def build_config(experiment_folder, reference_path, test_path):
    """Build the DISSECT config for one run.

    Values follow dissect/configs/main_config.py so the run matches the shipped
    defaults; only the paths differ.
    """
    return {
        "experiment_folder": str(experiment_folder),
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
            "generate_component_figures": False,
        },
        "deconv_params": {
            "reference": str(reference_path),
            "test_dataset": str(test_path),
            "test_dataset_format": "h5ad",
            "test_dataset_type": "bulk",
            "duplicated": "first",
            "normalize_simulated": NORMALIZE_SIMULATED,
            "normalize_test": NORMALIZE_TEST,
            "var_cutoff": 0.1,
            "test_in_mix": 1,
            "simulated": True,
            "sig_matrix": False,
            "mix": "srm",
            "save_config": False,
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
                "n_steps_expr": N_STEPS_EXPR,
                "expr_scaling": EXPR_SCALING,
            },
            "alpha_range": [0.1, 0.9],
            "normalization_per_batch": "log1p-MinMax",
            "models": [1, 2, 3, 4, 5],
        },
    }


def output_dir(dataset_id, seed):
    return OUT_EXPR / f"seed_{seed}" / dataset_id


def result_is_complete(dataset_id, seed, celltypes):
    target = output_dir(dataset_id, seed)

    if not target.is_dir():
        return False

    expected = [
        target / f"{dataset_id}_expression_{safe_name(ct)}.tsv"
        for ct in celltypes
    ]

    return all(path.exists() and path.stat().st_size > 0 for path in expected)


def safe_name(name):
    return str(name).replace("/", "_").replace(" ", "_")


def extract_layered(h5ad_path, dataset_id, target):
    """Write one TSV per cell type from est_expression_layered.h5ad."""
    import scanpy as sc

    adata = sc.read(h5ad_path)
    target.mkdir(parents=True, exist_ok=True)

    written = []

    for layer in adata.layers:
        values = adata.layers[layer]

        if sp.issparse(values):
            values = values.toarray()

        frame = pd.DataFrame(
            np.asarray(values),
            index=adata.obs_names,
            columns=adata.var_names,
        )

        path = target / f"{dataset_id}_expression_{safe_name(layer)}.tsv"
        frame.to_csv(path, sep="\t")
        written.append(path)

    pd.Series(list(adata.var_names)).to_csv(
        target / f"{dataset_id}_genes.txt", index=False, header=False
    )
    pd.Series(list(adata.layers.keys())).to_csv(
        target / f"{dataset_id}_celltypes.txt", index=False, header=False
    )

    return written


def load_summary():
    if SUMMARY_FILE.exists():
        try:
            return pd.read_table(SUMMARY_FILE).to_dict("records")
        except Exception:
            return []
    return []


def upsert_summary(records, record):
    for index, existing in enumerate(records):
        if (
            existing.get("dataset") == record["dataset"]
            and int(existing.get("seed", -1)) == int(record["seed"])
        ):
            records[index] = record
            return

    records.append(record)


def write_summary(records):
    if not records:
        return

    frame = pd.DataFrame(records)
    frame = frame.sort_values(["dataset", "seed"])
    frame.to_csv(SUMMARY_FILE, sep="\t", index=False)


# =============================================================================
# 3) Main
# =============================================================================

def main():
    log("DISSECT expression estimation, Python implementation")

    if not TRAIN_DIR.is_dir():
        raise FileNotFoundError(
            f"Training inputs not found: {TRAIN_DIR}\n"
            "Run export_expr_inputs_for_python.R first."
        )

    if not TEST_DIR.is_dir():
        raise FileNotFoundError(f"Test inputs not found: {TEST_DIR}")

    dataset_dirs = sorted(
        [path for path in TEST_DIR.iterdir() if path.is_dir()],
        key=lambda path: int(
            "".join(character for character in path.name if character.isdigit())
            or 0
        ),
    )

    if not dataset_dirs:
        raise FileNotFoundError(f"No test datasets found in: {TEST_DIR}")

    if ARRAY_TASK_ID is not None:
        task_id = int(ARRAY_TASK_ID)

        if task_id < 0 or task_id >= len(dataset_dirs):
            raise IndexError(
                f"Array index {task_id} is out of range for "
                f"{len(dataset_dirs)} datasets"
            )

        dataset_dirs = [dataset_dirs[task_id]]
        log(f"Array task {task_id}: {dataset_dirs[0].name}")
    else:
        log("No array index set, processing all datasets sequentially")

    reference, celltypes = load_reference()

    log(f"Cell types: {', '.join(celltypes)}")
    log(f"Seeds: {SEEDS}")
    log(f"Output: {OUT_EXPR}")

    summaries = load_summary()

    from dissect.dissect_expr import run_dissect_expr

    for dataset_dir in dataset_dirs:
        dataset_id = dataset_dir.name

        print("\n" + "=" * 80, flush=True)
        log(f"Dataset: {dataset_id}")
        print("=" * 80, flush=True)

        test_adata, fractions = load_test(dataset_dir, celltypes)

        log(
            f"Test bulk: {test_adata.n_obs} samples x {test_adata.n_vars} genes"
        )

        # The reference and the test matrix are identical across seeds, so they
        # are serialised once per dataset. Writing them inside the seed loop
        # repeated a multi-gigabyte allocation ten times over.
        shared = OUT_WORK / f"{dataset_id}_shared"
        shared.mkdir(parents=True, exist_ok=True)

        reference_path = shared / "reference.h5ad"
        test_path = shared / "test.h5ad"

        if not reference_path.exists():
            log("Writing shared reference h5ad")
            reference.write(reference_path)

        if not test_path.exists():
            log("Writing shared test h5ad")
            test_adata.write(test_path)

        for seed in SEEDS:
            target = output_dir(dataset_id, seed)

            if not OVERWRITE and result_is_complete(dataset_id, seed, celltypes):
                log(f"SKIP | {dataset_id} | seed {seed} | results exist")

                upsert_summary(
                    summaries,
                    {
                        "dataset": dataset_id,
                        "seed": seed,
                        "n_genes": test_adata.n_vars,
                        "n_samples": test_adata.n_obs,
                        "n_celltypes": len(celltypes),
                        "output_dir": str(target),
                        "elapsed_seconds": np.nan,
                        "status": "skipped_existing",
                        "message": "",
                        "completed_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                    },
                )
                write_summary(summaries)
                continue

            print("\n" + "-" * 80, flush=True)
            log(f"Dataset: {dataset_id} | seed: {seed}")
            print("-" * 80, flush=True)

            work = OUT_WORK / f"{dataset_id}_seed_{seed}"

            if work.exists():
                shutil.rmtree(work)

            work.mkdir(parents=True, exist_ok=True)

            seed_start = time.perf_counter()

            try:
                set_all_seeds(seed)

                # dissect_expr reads the real-data fractions from this file.
                # Supplying ground truth here replaces the predicted
                # proportions a full DISSECT run would have produced.
                fractions.to_csv(
                    work / "dissect_fractions_ens.txt", sep="\t"
                )

                config = build_config(work, reference_path, test_path)

                run_dissect_expr(config)

                layered = work / "est_expression_layered.h5ad"

                if not layered.exists():
                    raise RuntimeError(
                        f"Expected output not written: {layered}"
                    )

                written = extract_layered(layered, dataset_id, target)

                if KEEP_H5AD:
                    for name in [
                        "est_expression_layered.h5ad",
                        "est_expression.h5ad",
                    ]:
                        source = work / name
                        if source.exists():
                            shutil.copy2(source, target / name)

                elapsed = time.perf_counter() - seed_start

                log(
                    f"Saved {len(written)} cell-type matrices in {target} "
                    f"({elapsed:.1f} s)"
                )

                upsert_summary(
                    summaries,
                    {
                        "dataset": dataset_id,
                        "seed": seed,
                        "n_genes": test_adata.n_vars,
                        "n_samples": test_adata.n_obs,
                        "n_celltypes": len(written),
                        "output_dir": str(target),
                        "elapsed_seconds": elapsed,
                        "status": "complete",
                        "message": "",
                        "completed_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                    },
                )

            except Exception as error:
                traceback.print_exc()
                log(f"FAILED | {dataset_id} | seed {seed} | {error}")

                upsert_summary(
                    summaries,
                    {
                        "dataset": dataset_id,
                        "seed": seed,
                        "n_genes": test_adata.n_vars,
                        "n_samples": test_adata.n_obs,
                        "n_celltypes": len(celltypes),
                        "output_dir": str(target),
                        "elapsed_seconds": time.perf_counter() - seed_start,
                        "status": "failed",
                        "message": str(error),
                        "completed_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                    },
                )

            finally:
                write_summary(summaries)

                if work.exists():
                    shutil.rmtree(work, ignore_errors=True)

        shutil.rmtree(shared, ignore_errors=True)

        del test_adata, fractions
        gc.collect()

    log("Finished.")
    log(f"Expression: {OUT_EXPR}")
    log(f"Summary: {SUMMARY_FILE}")


if __name__ == "__main__":
    main()