#!/usr/bin/env python
"""
omicstweezer_time_ram.py

Runtime / memory benchmark for OmicsTweezer, using the .h5ad files written by
convert_time_ram_to_h5ad.R. Predictions are discarded; only timings and memory
are written.

Training and inference are timed apart by calling deconvolution.train() and
deconvolution.predict() directly.

  --phase both     train, then predict, and record all three times (default)
  --phase train    train and save the ensemble, record T_train
  --phase predict  load a saved ensemble and score, record T_inference

Two scaling experiments on the HIV pseudobulks (train 100 ... 20,000, test 10 ... 5,000):
  TRAINING-SIZE : train size varies, test fixed at 1,000
  TEST-SIZE     : test size varies, train fixed at 5,000

Each of the 20 conditions is run 5 times with a different seed per repeat
(time_ram_config.py): tasks 0-19 are repeat 1, 20-39 repeat 2, ... 80-99
repeat 5.

Gene intersection, MinMax scaling and ProcessInputData are run but never
counted towards any reported time.

Units: time in milliseconds, memory in MiB.
"""

import argparse
import os
import sys
import time
import warnings
from pathlib import Path

# OmicsTweezer.utils draws histograms inside ProcessInputData, so pin a
# non-interactive backend before anything imports pyplot.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import torch
from sklearn.preprocessing import MinMaxScaler

from OmicsTweezer import deconvolution

import time_ram_config as cfg

warnings.filterwarnings("ignore")

OUT_DIR = cfg.method_out_dir("omicstweezer_python")
MODEL_ROOT = cfg.BASE / "models/hiv/omicstweezer_python"
MODEL_ROOT.mkdir(parents=True, exist_ok=True)

SCALE = os.environ.get("OT_SCALE", "1") != "0"
OT_WEIGHT = float(os.environ.get("OT_WEIGHT", 1))
BATCH_SIZE = int(os.environ.get("OT_BATCH_SIZE", 128))
EPOCHS = int(os.environ.get("OT_EPOCHS", 30))
CELLTYPE_UNS_KEY = "cell_types"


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
    if not torch.cuda.is_available():
        return float("nan")
    return torch.cuda.max_memory_allocated() / 1024 ** 2


def gpu_reset():
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()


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
            "and no uns['cell_types'].\nOmicsTweezer trains its predictor "
            "supervised and cannot run without ground-truth fractions."
        )
    return list(numeric.columns)


def prepare(train_path, test_path, seed):
    """
    Intersect genes, scale, attach placeholder target obs and run
    ProcessInputData. Never counted towards any reported time.
    """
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
    train_sub.uns[CELLTYPE_UNS_KEY] = list(celltypes)
    train_sub.obs = train_sub.obs.loc[:, celltypes].copy()
    train_sub.obs = train_sub.obs.apply(pd.to_numeric).astype(np.float32)

    train_sub.X = densify(train_sub.X).astype(np.float32)
    test_sub.X = densify(test_sub.X).astype(np.float32)

    if SCALE:
        print("MinMax scaling source and target", flush=True)
        scaler = MinMaxScaler()
        train_sub.X = scaler.fit_transform(train_sub.X)
        test_sub.X = scaler.transform(test_sub.X)

    n_train_samples = int(train_sub.n_obs)
    n_test_samples = int(test_sub.n_obs)

    # OmicsTweezer expects cell-type columns in target obs. The values are
    # placeholders that do not affect the prediction, so the training obs are
    # tiled when the target is larger than the training pseudobulk.
    reps = int(np.ceil(test_sub.n_obs / train_sub.n_obs))
    placeholder = pd.concat([train_sub.obs] * reps, axis=0).iloc[:test_sub.n_obs].copy()
    placeholder.index = test_sub.obs_names
    test_sub.obs = placeholder

    (
        train_x,
        train_y,
        test_x,
        genename,
        ct_out,
        samplename,
    ) = deconvolution.prepare_inputs(
        train_sub,
        test_sub,
        sep="\t",
        sparse=False,
        seed=seed,
    )

    plt.close("all")            # ProcessInputData leaves figures open

    return {
        "train_x": train_x,
        "train_y": train_y,
        "test_x": test_x,
        "test_y": test_sub.obs,
        "celltypes": celltypes,
        "n_train_samples": n_train_samples,
        "n_test_samples": n_test_samples,
        "n_genes": train_x.shape[1],
    }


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
    model_dir = MODEL_ROOT / condition
    target_cache = model_dir / "processed_target.npy"
    out_file = OUT_DIR / f"omicstweezer_python_{opts.phase}_{condition}.txt"
    if cfg.result_done(out_file):
        return

    # Whole-run measurement includes loading and preprocessing.
    monitor = cfg.MemoryMonitor(out_file)

    print(f"phase:  {opts.phase}\nseries: {series}\nrepeat: {rep}\nseed:   {seed}\n"
          f"train:  {train_path}\ntest:   {test_path}\nmodels: {model_dir}\n"
          f"out:    {out_file}", flush=True)

    deconvolution.set_seed(seed)

    # ---- preparation (included in whole_run) -----------------------------------------
    prep_start = time.perf_counter()

    if opts.phase == "predict" and target_cache.exists():
        # the processed target was cached by the train phase, so the h5ad
        # files and ProcessInputData are not needed at all
        test_x = np.load(target_cache)
        data = {
            "test_x": test_x,
            "n_train_samples": -1,
            "n_test_samples": test_x.shape[0],
            "n_genes": test_x.shape[1],
            "celltypes": [],
        }
        print(f"loaded cached processed target {test_x.shape}", flush=True)
    else:
        for p in (train_path, test_path):
            if not p.exists():
                raise SystemExit(
                    f"{p} not found - run convert_time_ram_to_h5ad.R first"
                )
        data = prepare(train_path, test_path, seed)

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
    models = None

    # ---- T_train ------------------------------------------------------------
    if opts.phase in ("train", "both"):
        print("\n=== training ===", flush=True)
        deconvolution.set_seed(seed)
        train_epoch = time.time()
        t0 = time.perf_counter()
        try:
            models = deconvolution.train(
                train_x=data["train_x"],
                train_y=data["train_y"],
                test_x=data["test_x"],
                test_y=data["test_y"],
                ot_weight=OT_WEIGHT,
                batch_size=BATCH_SIZE,
                epochs=EPOCHS,
                device=None,
                seed=seed,
                model_dir=str(model_dir),
            )
            t_train = time.perf_counter() - t0
        except Exception as exc:
            t_train = time.perf_counter() - t0
            status = f"train error: {exc!r}"

        peak_train = peak_rss_mb()
        gpu_train = gpu_peak_mb()

        # cache the processed target so --phase predict needs nothing else
        if status == "ok":
            model_dir.mkdir(parents=True, exist_ok=True)
            np.save(target_cache, np.asarray(data["test_x"], dtype=np.float32))

    # ---- T_inference --------------------------------------------------------
    if opts.phase in ("predict", "both") and not status.startswith("train error"):
        print("\n=== inference ===", flush=True)
        reset_inf = reset_peak_rss()
        gpu_reset()
        infer_epoch = time.time()
        t1 = time.perf_counter()
        try:
            if models is not None:
                result = deconvolution.predict(models=models)
            else:
                result = deconvolution.predict(
                    model_dir=str(model_dir),
                    target_data=data["test_x"],
                    device=None,
                )
            t_inference = time.perf_counter() - t1
            status = f"ok ({result['average'].shape[0]} samples predicted)"
            del result                       # predictions are not exported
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
        "method: OmicsTweezer (Python)",
        f"status: {status}",
        f"phase: {opts.phase}",
        "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
        "note: gene intersection, scaling and ProcessInputData are excluded "
        "from all reported times",
        "note: train() consumes the target for domain adaptation, so t_train "
        "varies with test size as well as train size",
        f"series: {series}",
        f"train_file: {train_path.name}",
        f"test_file: {test_path.name}",
        f"model_dir: {model_dir}",
        f"n_train_samples: {data['n_train_samples']}",
        f"n_test_samples: {data['n_test_samples']}",
        f"n_genes: {data['n_genes']}",
        f"n_celltypes: {len(data['celltypes'])}",
        f"epochs: {EPOCHS}",
        f"batch_size: {BATCH_SIZE}",
        f"ot_weight: {OT_WEIGHT}",
        f"minmax_scaled: {SCALE}",
        f"repeat: {rep}",
        f"seed: {seed}",
        f"cuda_available: {torch.cuda.is_available()}",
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
        f"torch_version: {torch.__version__}",
        f"finished_at: {time.strftime('%Y-%m-%d %H:%M:%S')}",
    ]

    lines += cfg.metric_lines("omicstweezer_python", series, train_n, test_n, phases)

    cfg.write_measurements(out_file, lines, phases, ram_samples)
    print("\n" + "\n".join(lines), flush=True)
    print(f"\nwrote {out_file}", flush=True)


if __name__ == "__main__":
    main()