#!/usr/bin/env python
"""
dissect_time_ram.py

Runtime / memory benchmark for DISSECT, using the .h5ad files written by
convert_time_ram_to_h5ad.R. Predictions are written by DISSECT itself into a
scratch experiment folder and discarded; only timings and memory are kept.

Training and inference are timed apart by calling dissect_train() and
dissect_predict() directly.

  --phase both     train, then predict, and record all three times (default)
  --phase train    train and export the ensemble, record T_train
  --phase predict  load the exported ensemble and score, record T_inference

Two scaling experiments on the HIV pseudobulks (train 100 ... 20,000, test 10 ... 5,000):
  TRAINING-SIZE : train size varies, test fixed at 1,000
  TEST-SIZE     : test size varies, train fixed at 5,000

Each of the 20 conditions is run 3 times with a different seed per repeat
(time_ram_config.py): tasks 0-19 are repeat 1, 20-39 repeat 2, 40-59
repeat 3. DISSECT seeds its ensemble members 0..n-1 internally; those seeds
are shifted by the repeat seed, so every repeat trains a different ensemble.

Building the datasets folder that DISSECT expects is run but never counted
towards any reported time.

Units: time in milliseconds, memory in MiB.
"""

import argparse
import copy
import os
import random
import shutil
import sys
import time
import warnings
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc

warnings.filterwarnings("ignore")
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")

import tensorflow as tf

from dissect.configs.config import config as base_config
from dissect.dissect_frac import dissect_train, dissect_predict, load_datasets

import time_ram_config as cfg

OUT_DIR = cfg.method_out_dir("dissect_python")
EXPERIMENT_ROOT = cfg.BASE / "experiments/hiv/dissect_python"
EXPERIMENT_ROOT.mkdir(parents=True, exist_ok=True)

CELLTYPE_UNS_KEY = "cell_types"
N_STEPS = int(os.environ.get("DISSECT_N_STEPS") or 0)          # 0 = keep config
N_MODELS = int(os.environ.get("DISSECT_N_MODELS") or 0)        # 0 = keep config
KEEP_EXPERIMENT = os.environ.get("DISSECT_KEEP_EXPERIMENT", "0") != "0"


# ---------------------------------------------------------------- memory ----

def _status_mb(field):
    try:
        with open("/proc/self/status") as fh:
            for line in fh:
                if line.startswith(field + ":"):
                    return int(line.split()[1]) / 1024          # kB -> MiB
    except OSError:
        pass
    return float("nan")


def peak_rss_mb():
    return _status_mb("VmHWM")


def current_rss_mb():
    return _status_mb("VmRSS")


def reset_peak_rss():
    try:
        with open("/proc/self/clear_refs", "w") as fh:
            fh.write("5")
        return True
    except OSError:
        return False


def gpu_peak_mb():
    try:
        if not tf.config.list_physical_devices("GPU"):
            return float("nan")
        return tf.config.experimental.get_memory_info("GPU:0")["peak"] / 1024 ** 2
    except Exception:
        return float("nan")


def gpu_reset():
    try:
        if tf.config.list_physical_devices("GPU"):
            tf.config.experimental.reset_memory_stats("GPU:0")
    except Exception:
        pass


# ------------------------------------------------------------------ seeds ----

@contextmanager
def seed_offset(offset):
    """
    dissect_train() calls np.random.seed(m) and tf.random.set_seed(m) for
    ensemble member m = 0..n-1. Shift both by `offset` while it runs.
    """
    np_seed, tf_seed = np.random.seed, tf.random.set_seed
    np.random.seed = lambda s=None: np_seed(None if s is None else s + offset)
    tf.random.set_seed = lambda s: tf_seed(None if s is None else s + offset)
    try:
        yield
    finally:
        np.random.seed, tf.random.set_seed = np_seed, tf_seed


def set_all_seeds(seed):
    random.seed(seed)
    np.random.seed(seed)
    tf.random.set_seed(seed)


# ----------------------------------------------------------- preparation ----

def densify(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def get_celltypes(adata):
    uns_ct = adata.uns.get(CELLTYPE_UNS_KEY, None)
    if uns_ct is not None and len(list(uns_ct)) > 0:
        return list(uns_ct)
    numeric = adata.obs.select_dtypes(include=[np.number])
    if numeric.shape[1] == 0:
        raise SystemExit(
            "\nThe training .h5ad has no cell-type proportion columns in .obs "
            "and no uns['cell_types'].\nDISSECT trains its regression head "
            "supervised and cannot run without ground-truth fractions."
        )
    return list(numeric.columns)


def align_training_rows(X_sim, y_sim, X_real, test_in_mix):
    """Mirror DISSECT prepare_data's target selection and cyclic row repeats.

    Unlike its expression-only repeat branch, repeat simulated labels with
    their expression rows too. The caller retains the full prediction array.
    """
    if X_sim.shape[0] != y_sim.shape[0]:
        raise ValueError("Simulated expression and labels must have equal row counts")
    if test_in_mix:
        X_real = X_real[:test_in_mix]
    if not X_sim.shape[0] or not X_real.shape[0]:
        raise ValueError("DISSECT requires nonempty simulated and target training arrays")

    n_rows = max(X_sim.shape[0], X_real.shape[0])
    if X_sim.shape[0] < n_rows:
        indices = np.arange(n_rows) % X_sim.shape[0]
        X_sim, y_sim = X_sim[indices], y_sim[indices]
    if X_real.shape[0] < n_rows:
        X_real = X_real[np.arange(n_rows) % X_real.shape[0]]
    return X_sim, y_sim, X_real


def build_datasets(train_path, test_path, experiment_folder, config):
    """
    Write the datasets folder prepare_data.py would normally produce.

    X_sim / y_sim come from the training pseudobulk and its proportions.
    Select target training rows using test_in_mix and align training lengths
    as in DISSECT's prepare_data.py. Keep the full target bulk for prediction.
    """
    dataset_path = os.path.join(experiment_folder, "datasets")
    os.makedirs(dataset_path, exist_ok=True)

    train_adata = sc.read_h5ad(train_path)
    train_adata.var_names_make_unique()
    test_adata = sc.read_h5ad(test_path)
    test_adata.var_names_make_unique()

    test_genes = set(map(str, test_adata.var_names))
    common = [g for g in map(str, train_adata.var_names) if g in test_genes]
    if not common:
        raise SystemExit("No intersecting genes between train and test.")
    train_sub = train_adata[:, common].copy()
    test_sub = test_adata[:, common].copy()
    print("Intersected gene number:", len(common), flush=True)

    celltypes = get_celltypes(train_sub)

    X_sim = densify(train_sub.X).astype(np.float32)
    y_sim = train_sub.obs.loc[:, celltypes].apply(pd.to_numeric) \
        .to_numpy(dtype=np.float32)
    X_real = densify(test_sub.X).astype(np.float32)
    n_train_samples = int(X_sim.shape[0])
    X_sim, y_sim, X_real_train = align_training_rows(
        X_sim, y_sim, X_real, config["deconv_params"]["test_in_mix"]
    )

    np.save(os.path.join(dataset_path, "X_sim.npy"), X_sim)
    np.save(os.path.join(dataset_path, "y_sim.npy"), y_sim)
    np.save(os.path.join(dataset_path, "X_real_train.npy"), X_real_train)
    np.save(os.path.join(dataset_path, "X_real_test.npy"), X_real)

    pd.DataFrame(index=[str(s) for s in test_sub.obs_names]) \
        .to_csv(os.path.join(dataset_path, "sample_names.txt"), sep="\t")
    pd.DataFrame(index=[str(c) for c in celltypes]) \
        .to_csv(os.path.join(dataset_path, "celltypes.txt"), sep="\t")

    print(f"test_in_mix: {config['deconv_params']['test_in_mix']} | "
          f"X_sim {X_sim.shape} | y_sim {y_sim.shape} | "
          f"X_real_train {X_real_train.shape} | X_real_test {X_real.shape}",
          flush=True)

    return {
        "n_train_samples": n_train_samples,
        "n_test_samples": int(X_real.shape[0]),
        "n_genes": int(X_sim.shape[1]),
        "n_celltypes": len(celltypes),
    }


def make_config(experiment_folder):
    """Take the project's config and point it at this run's scratch folder."""
    config = copy.deepcopy(base_config)
    config["experiment_folder"] = str(experiment_folder)

    if N_STEPS > 0:
        config["deconv_params"]["network_params"]["n_steps"] = N_STEPS
    if N_MODELS > 0:
        config["deconv_params"]["models"] = \
            list(config["deconv_params"]["models"])[:N_MODELS]

    return config


# ------------------------------------------------------------------ main ----

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("task", nargs="?", type=int, default=None)
    ap.add_argument("--phase", choices=["train", "predict", "both"], default="both")
    ap.add_argument("--list", action="store_true")
    opts = ap.parse_args()

    jobs = cfg.expand_repeats(cfg.dl_conditions())

    if opts.list:
        cfg.print_jobs(jobs)
        return

    task, (series, train_n, test_n, rep, seed) = cfg.resolve_task(opts.task, jobs)
    train_path = cfg.train_file_for(series, train_n)
    test_path = cfg.test_file_for(series, test_n)

    condition = cfg.condition_tag(series, train_n, test_n, rep)
    experiment_folder = EXPERIMENT_ROOT / condition
    out_file = OUT_DIR / f"dissect_python_{opts.phase}_{condition}.txt"
    if cfg.result_done(out_file):
        return

    # Whole-run measurement includes loading and preprocessing.
    monitor = cfg.MemoryMonitor(out_file)

    print(f"phase:      {opts.phase}\nseries:     {series}\nrepeat:     {rep}\n"
          f"seed:       {seed}\ntrain:      {train_path}\ntest:       {test_path}\n"
          f"experiment: {experiment_folder}\nout:        {out_file}", flush=True)

    set_all_seeds(seed)

    # ---- preparation (included in whole_run) -----------------------------------------
    prep_start = time.perf_counter()

    datasets_dir = experiment_folder / "datasets"
    if opts.phase == "predict" and datasets_dir.exists():
        experiment_folder.mkdir(parents=True, exist_ok=True)
        config = make_config(experiment_folder)
        data = load_datasets(config)
        shapes = {
            "n_train_samples": train_n,
            "n_test_samples": int(data["X_real_test"].shape[0]),
            "n_genes": int(data["n_features"]),
            "n_celltypes": int(data["n_celltypes"]),
        }
        print("reused the datasets folder from the train phase", flush=True)
    else:
        for p in (train_path, test_path):
            if not p.exists():
                raise SystemExit(
                    f"{p} not found - run convert_time_ram_to_h5ad.R first"
                )
        experiment_folder.mkdir(parents=True, exist_ok=True)
        config = make_config(experiment_folder)
        shapes = build_datasets(train_path, test_path, experiment_folder, config)
        data = load_datasets(config)

    n_models = len(config["deconv_params"]["models"])
    n_steps = config["deconv_params"]["network_params"]["n_steps"]
    use_consistency = config["deconv_params"]["network_params"].get(
        "use_consistency", True
    )

    prep_seconds = time.perf_counter() - prep_start

    rss_after_prep = current_rss_mb()
    peak_after_prep = peak_rss_mb()
    reset_ok = reset_peak_rss()
    gpu_reset()

    status = "ok"
    t_train = float("nan")
    t_inference = float("nan")
    peak_train = float("nan")
    gpu_train = float("nan")
    train_epoch = infer_epoch = peak_infer = gpu_infer = cfg.NAN
    reset_inf = False

    # ---- T_train ------------------------------------------------------------
    if opts.phase in ("train", "both"):
        print("\n=== training ===", flush=True)
        train_epoch = time.time()
        t0 = time.perf_counter()
        try:
            with seed_offset(seed):
                dissect_train(config, data=data)
            t_train = time.perf_counter() - t0
        except Exception as exc:
            t_train = time.perf_counter() - t0
            status = f"train error: {exc!r}"
        peak_train = peak_rss_mb()
        gpu_train = gpu_peak_mb()

    # ---- T_inference --------------------------------------------------------
    if opts.phase in ("predict", "both") and not status.startswith("train error"):
        print("\n=== inference ===", flush=True)
        reset_inf = reset_peak_rss()
        gpu_reset()
        infer_epoch = time.time()
        t1 = time.perf_counter()
        try:
            dissect_predict(config, data=data)
            t_inference = time.perf_counter() - t1
            status = f"ok ({shapes['n_test_samples']} samples predicted)"
        except Exception as exc:
            t_inference = time.perf_counter() - t1
            status = f"predict error: {exc!r}"
        peak_infer = peak_rss_mb()
        gpu_infer = gpu_peak_mb()

    t_total = np.nansum([t_train, t_inference])

    peak_total = np.nanmax([peak_after_prep, peak_rss_mb()])
    gpu_total = np.nanmax([gpu_train, gpu_infer])

    ram_samples = monitor.stop()
    phases = {
        "train": cfg.phase_metrics(ram_samples, [(train_epoch, t_train)],
                                   peak_train if reset_ok else cfg.NAN, gpu_train),
        "inference": cfg.phase_metrics(ram_samples, [(infer_epoch, t_inference)],
                                       peak_infer if reset_inf else cfg.NAN, gpu_infer),
    }
    phases["total"] = cfg.total_metrics(ram_samples, phases)

    print("\nstatus:", status, flush=True)

    # ---- write measurements -------------------------------------------------
    lines = [
        "method: DISSECT",
        f"status: {status}",
        f"phase: {opts.phase}",
        "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
        "note: building the datasets folder is included in whole_run, excluded from model-phase times",
        "note: DISSECT consumes the target during training for its consistency",
        "      term, so t_train varies with test size as well as train size",
        f"series: {series}",
        f"repeat: {rep}",
        f"seed: {seed}",
        f"ensemble_member_seeds: {seed} .. {seed + n_models - 1}",
        f"train_file: {train_path.name}",
        f"test_file: {test_path.name}",
        f"experiment_folder: {experiment_folder}",
        f"n_train_samples: {shapes['n_train_samples']}",
        f"n_test_samples: {shapes['n_test_samples']}",
        f"n_genes: {shapes['n_genes']}",
        f"n_celltypes: {shapes['n_celltypes']}",
        f"n_models: {n_models}",
        f"n_steps: {n_steps}",
        f"use_consistency: {use_consistency}",
        "",
        f"t_train_ms: {t_train * 1000:.3f}",
        f"t_inference_ms: {t_inference * 1000:.3f}",
        f"t_total_ms: {t_total * 1000:.3f}",
        f"t_train_seconds: {t_train:.3f}",
        f"t_inference_seconds: {t_inference:.3f}",
        f"t_total_seconds: {t_total:.3f}",
        f"preprocessing_seconds_not_counted: {prep_seconds:.3f}",
        "",
        f"rss_after_preprocessing_mb: {rss_after_prep:.1f}",
        f"peak_rss_after_preprocessing_mb: {peak_after_prep:.1f}",
        f"peak_rss_train_mb: {peak_train:.1f}",
        f"peak_rss_total_mb: {peak_total:.1f}",
        f"gpu_peak_train_mb: {gpu_train:.1f}",
        f"gpu_peak_total_mb: {gpu_total:.1f}",
        f"peak_reset_supported: {reset_ok}",
        "",
        f"host: {os.uname().nodename}",
        f"slurm_job: {os.environ.get('SLURM_ARRAY_JOB_ID', 'local')}",
        f"slurm_task: {os.environ.get('SLURM_ARRAY_TASK_ID', 'NA')}",
        f"cpus: {os.environ.get('SLURM_CPUS_PER_TASK', 'NA')}",
        f"python_version: {sys.version.split()[0]}",
        f"tensorflow_version: {tf.__version__}",
        f"finished_at: {time.strftime('%Y-%m-%d %H:%M:%S')}",
    ]

    lines += cfg.metric_lines("dissect_python", series, train_n, test_n, phases)

    cfg.write_measurements(out_file, lines, phases, ram_samples)
    print("\n" + "\n".join(lines), flush=True)
    print(f"\nwrote {out_file}", flush=True)

    if not KEEP_EXPERIMENT and opts.phase in ("predict", "both"):
        shutil.rmtree(experiment_folder, ignore_errors=True)
        print(f"removed scratch {experiment_folder}", flush=True)


if __name__ == "__main__":
    main()
