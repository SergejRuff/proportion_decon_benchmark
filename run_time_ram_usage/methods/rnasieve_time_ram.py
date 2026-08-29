#!/usr/bin/env python
# =============================================================================
# rnasieve_time_ram.py
#
# Runs RNA-Sieve on one bulk .h5ad and writes ONLY runtime and memory.
# Predictions and confidence intervals are deliberately discarded.
#
# Reference: the single-cell h5ad written by quasar_h5adexporter().
# 95% interval only (sig=0.05: RNA-Sieve halves it as norm.isf(sig/2)).
#
# Two series, selected with --series:
#   test   vary the TEST bulk size   (h5ad/test_time_ram/test_bulk_n<N>.h5ad)
#   train  vary the TRAIN bulk size  (h5ad/train_time_ram/train_bulk_n<N>.h5ad)
#
#   python rnasieve_time_ram.py <task_id> [--series test|train]
#
# Units: time in milliseconds, memory in MiB.
# =============================================================================

import argparse
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.optimize
import anndata as ad

from rnasieve.preprocessing import model_from_raw_counts
import rnasieve.algo as rna_algo

warnings.filterwarnings("ignore")

# =============================================================================
# Runtime compatibility patch for RNA-Sieve + newer SciPy
# =============================================================================

def _minimize_phi_row_grad_fixed(
    phi_past, observed_phi_row, alphas, ns, observed_psi_scalars, sigma_row, m,
    row_idx=None, parallelized=False, shared_array_id=None,
):
    phi_past = np.asarray(phi_past, dtype=np.float64).reshape(1, -1)
    bnds = tuple((0, None) for _ in range(phi_past.shape[1]))
    x0 = phi_past.ravel()

    res = scipy.optimize.minimize(
        lambda phi_row: rna_algo.compute_row_likelihood(
            phi_row.reshape(1, -1), observed_phi_row, observed_psi_scalars,
            alphas, sigma_row, ns, m,
        ),
        x0, method="SLSQP", bounds=bnds,
    )

    phi_row_clipped = np.clip(res.x.reshape(1, -1), 0.0, None)
    phi_row_clipped[phi_row_clipped <= rna_algo.CLIP_VALUE] = 0.0

    if parallelized and shared_array_id:
        phi_shape = rna_algo.shared_dict[rna_algo._PHI_SHAPE_KEY]
        phi_tmp = np.frombuffer(rna_algo.shared_dict[shared_array_id]).reshape(phi_shape)
        phi_tmp[row_idx, :] = phi_row_clipped

    return phi_row_clipped


rna_algo._minimize_phi_row_grad = _minimize_phi_row_grad_fixed

# =============================================================================
# Paths and settings
# =============================================================================

PROJ = Path("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
H5AD = PROJ / "data/data_derived/dengue/time_ram/h5ad"

REF_FILE = H5AD / "reference" / "train_dengue.h5ad"
OUT_DIR = PROJ / "proportion_decon_benchmark/run_time_ram_usage/output/rnasieve"

TRAIN_SIZES = [1000, 1668, 2783, 4642, 7743, 12915, 21544, 35938, 59948, 100000]
TEST_SIZES = [100, 278, 774, 2154, 5995, 16681, 46416, 129155, 359381, 1000000]

CELLTYPE_COLUMN = "cell_type"
CI_SIG = 0.05          # 95% interval

OUT_DIR.mkdir(parents=True, exist_ok=True)

# =============================================================================
# Memory helpers  (MiB)
# =============================================================================

def _status_mb(field):
    try:
        with open("/proc/self/status") as fh:
            for line in fh:
                if line.startswith(field + ":"):
                    return int(line.split()[1]) / 1024        # kB -> MiB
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

# =============================================================================
# Loading
# =============================================================================

def densify(x):
    return np.asarray(x.todense() if sp.issparse(x) else x)


def load_reference():
    """Single-cell h5ad -> {cell type: genes x cells float32}, plus gene names."""
    adata = ad.read_h5ad(REF_FILE)
    if CELLTYPE_COLUMN not in adata.obs.columns:
        raise SystemExit(
            f"'{CELLTYPE_COLUMN}' not in reference obs: {list(adata.obs.columns)}"
        )
    genes = np.asarray(adata.var_names, dtype=str)
    labels = adata.obs[CELLTYPE_COLUMN].astype(str).to_numpy()
    return adata, genes, labels


def load_bulk(path):
    """Bulk h5ad (samples x genes) -> genes x samples float32, plus gene names."""
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found - run convert_time_ram_to_h5ad.R first"
        )
    adata = ad.read_h5ad(path)
    X = densify(adata.X).astype(np.float32).T          # -> genes x samples
    genes = np.asarray(adata.var_names, dtype=str)
    return X, genes

# =============================================================================
# Main
# =============================================================================

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("task", nargs="?", type=int, default=None)
    ap.add_argument("--series", choices=["test", "train"], default="test",
                    help="which pseudobulk series to vary (default: test)")
    opts = ap.parse_args()

    task = opts.task
    if task is None:
        task = int(os.environ.get("SLURM_ARRAY_TASK_ID", -1))
    if task < 0:
        raise SystemExit("usage: python rnasieve_time_ram.py <task_id> [--series test|train]")

    if opts.series == "test":
        n_bulks = TEST_SIZES[task]
        bulk_path = H5AD / "test_time_ram" / f"test_bulk_n{n_bulks}.h5ad"
    else:
        n_bulks = TRAIN_SIZES[task]
        bulk_path = H5AD / "train_time_ram" / f"train_bulk_n{n_bulks}.h5ad"

    out_file = OUT_DIR / f"rnasieve_{opts.series}_n{n_bulks:09d}.txt"

    print(f"series:    {opts.series}\nbulk size: {n_bulks}\n"
          f"bulk:      {bulk_path}\nref:       {REF_FILE}\nout:       {out_file}",
          flush=True)

    # ---- load and prepare (outside the measured method time) ----------------
    load_start = time.perf_counter()

    ref, ref_genes, labels = load_reference()
    bulk, bulk_genes = load_bulk(bulk_path)

    shared, ref_idx, bulk_idx = np.intersect1d(
        ref_genes, bulk_genes, return_indices=True
    )
    if shared.size < 50:
        raise SystemExit(f"only {shared.size} shared genes - aborting")

    ref_X = ref.X[:, ref_idx]                          # cells x shared genes
    psis = bulk[bulk_idx, :]                           # shared genes x samples

    celltypes = sorted(set(labels))
    counts_by_celltype = {}
    for ct in celltypes:
        sub = ref_X[labels == ct, :]
        counts_by_celltype[ct] = densify(sub).astype(np.float32).T   # genes x cells

    n_genes, n_bulk_samples = psis.shape
    n_cells = ref_X.shape[0]

    del ref, ref_X, bulk
    load_seconds = time.perf_counter() - load_start

    print(f"reference: {n_genes} genes x {n_cells} cells, {len(celltypes)} cell types",
          flush=True)
    print(f"bulk:      {n_genes} genes x {n_bulk_samples} samples", flush=True)

    rss_after_load = current_rss_mb()
    peak_after_load = peak_rss_mb()
    reset_ok = reset_peak_rss()

    # ---- run RNA-Sieve ------------------------------------------------------
    print("running RNA-Sieve", flush=True)

    started = time.perf_counter()
    cpu_before = time.process_time()
    fit_seconds = predict_seconds = ci_seconds = float("nan")

    try:
        t0 = time.perf_counter()
        model, cleaned_psis = model_from_raw_counts(counts_by_celltype, psis)
        fit_seconds = time.perf_counter() - t0

        t1 = time.perf_counter()
        pred = model.predict(cleaned_psis)
        predict_seconds = time.perf_counter() - t1

        t2 = time.perf_counter()
        model.compute_marginal_confidence_intervals(sig=CI_SIG)
        ci_seconds = time.perf_counter() - t2

        n_out = np.asarray(pred).shape[0]
        status = f"ok ({n_out} samples estimated)"
        del model, pred, cleaned_psis          # results are not exported
    except Exception as exc:
        status = f"error: {exc!r}"

    elapsed_seconds = time.perf_counter() - started
    cpu_seconds = time.process_time() - cpu_before

    peak_method = peak_rss_mb()
    peak_total = np.nanmax([peak_after_load, peak_method])

    print("status:", status, flush=True)

    # ---- write measurements -------------------------------------------------
    lines = [
        "method: RNA-Sieve",
        f"status: {status}",
        "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
        f"series: {opts.series}",
        f"bulk_file: {bulk_path.name}",
        f"ref_file: {REF_FILE.name}",
        "ci_level: 0.95",
        f"ci_sig_passed: {CI_SIG}",
        f"n_bulk_samples: {n_bulk_samples}",
        f"n_genes_shared: {n_genes}",
        f"n_cells: {n_cells}",
        f"n_celltypes: {len(celltypes)}",
        "",
        f"load_ms: {load_seconds * 1000:.3f}",
        f"model_from_raw_counts_ms: {fit_seconds * 1000:.3f}",
        f"predict_ms: {predict_seconds * 1000:.3f}",
        f"confidence_interval_ms: {ci_seconds * 1000:.3f}",
        f"elapsed_ms: {elapsed_seconds * 1000:.3f}",
        f"elapsed_seconds: {elapsed_seconds:.3f}",
        f"elapsed_minutes: {elapsed_seconds / 60:.3f}",
        f"cpu_ms: {cpu_seconds * 1000:.3f}",
        "",
        f"rss_after_load_mb: {rss_after_load:.1f}",
        f"peak_rss_after_load_mb: {peak_after_load:.1f}",
        f"peak_rss_rnasieve_mb: {peak_method:.1f}",
        f"peak_rss_total_mb: {peak_total:.1f}",
        f"peak_reset_supported: {reset_ok}",
        "",
        f"host: {os.uname().nodename}",
        f"slurm_job: {os.environ.get('SLURM_ARRAY_JOB_ID', 'local')}",
        f"slurm_task: {os.environ.get('SLURM_ARRAY_TASK_ID', 'NA')}",
        f"cpus: {os.environ.get('SLURM_CPUS_PER_TASK', 'NA')}",
        f"python_version: {sys.version.split()[0]}",
        f"numpy_version: {np.__version__}",
        f"anndata_version: {ad.__version__}",
        f"finished_at: {time.strftime('%Y-%m-%d %H:%M:%S')}",
    ]

    out_file.write_text("\n".join(lines) + "\n")
    print("\n" + "\n".join(lines), flush=True)
    print(f"\nwrote {out_file}", flush=True)


if __name__ == "__main__":
    main()