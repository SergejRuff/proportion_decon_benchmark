import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.optimize
from scipy.stats import norm
import scanpy as sc

from rnasieve.preprocessing import model_from_raw_counts
import rnasieve.algo as rna_algo

warnings.filterwarnings("ignore")


# =============================================================================
# 0) Runtime compatibility patch for RNA-Sieve + newer SciPy
# =============================================================================

def _minimize_phi_row_grad_fixed(
    phi_past,
    observed_phi_row,
    alphas,
    ns,
    observed_psi_scalars,
    sigma_row,
    m,
    row_idx=None,
    parallelized=False,
    shared_array_id=None,
):
    phi_past = np.asarray(phi_past, dtype=np.float64).reshape(1, -1)

    bnds = tuple((0, None) for _ in range(phi_past.shape[1]))
    x0 = phi_past.ravel()

    res = scipy.optimize.minimize(
        lambda phi_row: rna_algo.compute_row_likelihood(
            phi_row.reshape(1, -1),
            observed_phi_row,
            observed_psi_scalars,
            alphas,
            sigma_row,
            ns,
            m,
        ),
        x0,
        method="SLSQP",
        bounds=bnds,
    )

    phi_row_clipped = np.clip(res.x.reshape(1, -1), 0.0, None)
    phi_row_clipped[phi_row_clipped <= rna_algo.CLIP_VALUE] = 0.0

    if parallelized and shared_array_id:
        phi_shape = rna_algo.shared_dict[rna_algo._PHI_SHAPE_KEY]
        phi_tmp = np.frombuffer(
            rna_algo.shared_dict[shared_array_id]
        ).reshape(phi_shape)

        phi_tmp[row_idx, :] = phi_row_clipped

    return phi_row_clipped


rna_algo._minimize_phi_row_grad = _minimize_phi_row_grad_fixed


# =============================================================================
# 1) Paths
# =============================================================================

DATA_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/data/data_derived/real_bulk/h5ad_files"
)

TRAIN_PATH = DATA_ROOT / "h5ad_sc" / "real_ref.h5ad"
TEST_DIR = DATA_ROOT / "test_data"

RUN_LABEL = "realdata"

OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/rnasieve_realdata"
)

OUT_PRED = OUTPUT_ROOT / "predictions"
OUT_CI = OUTPUT_ROOT / "confidence_intervals"
OUT_SD = OUTPUT_ROOT / "standard_deviations"
OUT_INTERMEDIATE = OUTPUT_ROOT / "intermediate"
OUT_LOG = OUTPUT_ROOT / "logs"

for d in (OUTPUT_ROOT, OUT_PRED, OUT_CI, OUT_SD, OUT_INTERMEDIATE,
          OUT_LOG):
    d.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 2) Settings
# =============================================================================

CELLTYPE_COLUMN = "cell_type"
# Significance levels passed to RNA-Sieve, which halves them internally:
#     c = norm.isf(sig / 2)
# so sig = 0.05 gives a 95% interval. Earlier runs passed 0.95, 0.90 and 0.80
# here, which produced 5%, 10% and 20% intervals under 95/90/80 filenames.
CI_SIG_LEVELS = [0.05, 0.10, 0.20]


def coverage_label(sig):
    """Filename label from the coverage a significance level implies."""
    return str(int(round((1.0 - sig) * 100)))


# When False, any dataset whose prediction file already exists is skipped, so a
# rerun only fills in what failed previously.
# Default: keep existing output files. Override with OVERWRITE=TRUE.
OVERWRITE = os.environ.get("OVERWRITE", "FALSE").strip().upper() == "TRUE"


def write_table(frame, path, **kwargs):
    """Preserve existing tables, including partially completed runs."""
    if Path(path).exists() and not OVERWRITE:
        return
    frame.to_csv(path, **kwargs)

# Datasets stored on a log scale. GSE65133 is NOT one of them: its values run
# from 66 to 16267, i.e. linear Illumina intensity. Exponentiating it overflowed
# float32 to inf, which reached cvxpy as NaN and raised a DCPError.
LOG_SCALE_DATASETS = set()


# =============================================================================
# 3) Helpers
# =============================================================================

def _densify(x):
    if sp.issparse(x):
        return x.toarray()
    return np.asarray(x)


def adata_to_df(adata):
    x = _densify(adata.X).astype(np.float32)

    return pd.DataFrame(
        x,
        index=adata.obs_names.astype(str),
        columns=adata.var_names.astype(str),
    )


def get_celltype_labels(train_adata):
    """Read single-cell annotations; numeric QC columns are not proportions."""
    if CELLTYPE_COLUMN not in train_adata.obs.columns:
        raise ValueError(
            f"Single-cell reference must contain obs['{CELLTYPE_COLUMN}']; "
            f"found columns: {list(train_adata.obs.columns)}"
        )

    labels = train_adata.obs[CELLTYPE_COLUMN]
    if labels.isna().any() or labels.astype(str).str.strip().eq("").any():
        raise ValueError("Single-cell reference contains missing cell-type labels.")
    if train_adata.n_obs == 0:
        raise ValueError("Single-cell reference contains no cells.")

    return labels.astype(str).to_numpy()


def get_celltypes(train_adata):
    return list(pd.unique(get_celltype_labels(train_adata)))


def get_test_truth(test_adata):
    """
    Cytometry ground truth from the test .obs, if present. Saved alongside the
    predictions for downstream scoring; never used for fitting.
    """
    truth = test_adata.obs.select_dtypes(include=[np.number]).copy()

    if truth.shape[1] == 0:
        return None

    truth.index = test_adata.obs_names.astype(str)
    return truth


def intersect_genes(train_adata, test_adata):
    test_genes = set(map(str, test_adata.var_names))

    common_genes = [
        g for g in map(str, train_adata.var_names)
        if g in test_genes
    ]

    if len(common_genes) == 0:
        raise ValueError(
            "No intersecting genes between train and test. "
            f"train e.g. {list(train_adata.var_names[:3])}, "
            f"test e.g. {list(test_adata.var_names[:3])}"
        )

    train_sub = train_adata[:, common_genes].copy()
    test_sub = test_adata[:, common_genes].copy()

    return train_sub, test_sub, common_genes


def build_counts_by_celltype_from_single_cells(train_sub, celltypes):
    """Return raw genes-by-cells matrices after intersecting reference/bulk genes."""
    labels = get_celltype_labels(train_sub)
    counts = train_sub.X
    values = counts.data if sp.issparse(counts) else np.asarray(counts)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Single-cell reference X must contain finite, nonnegative counts.")

    # A cell may have no counts left after gene intersection. RNA-Sieve divides
    # by each cell's library size, so exclude these cells before normalization.
    library_sizes = np.asarray(counts.sum(axis=1, dtype=np.float64)).ravel()
    counts_by_celltype = {}
    for ct in celltypes:
        selected = labels == ct
        keep = selected & (library_sizes > 0)
        n_removed = int(selected.sum() - keep.sum())
        if n_removed:
            print(f"{ct}: excluding {n_removed} cells with no counts in shared genes",
                  flush=True)
        if keep.sum() < 2:
            raise ValueError(
                f"Fewer than two nonzero reference cells remain for cell type: {ct}"
            )

        # Densify one cell type at a time rather than the entire reference.
        counts_by_celltype[ct] = _densify(counts[keep, :]).astype(np.float32).T
        print(f"{ct}: {int(keep.sum())} reference cells", flush=True)

    return counts_by_celltype


def make_bulk_psi(test_sub, run_id):
    """
    Bulk matrix as genes x samples, on a linear scale and free of non-finite
    values. Any log-scale correction is guarded by an empirical range check, so
    a mislabelled dataset is left alone rather than exponentiated to inf.
    """
    test_x = adata_to_df(test_sub).astype(np.float64)

    mx = float(np.nanmax(test_x.values))

    if run_id in LOG_SCALE_DATASETS:
        if mx <= 30:
            print(f"{run_id}: log-scale (max {mx:.2f}), applying expm1",
                  flush=True)
            test_x = np.expm1(test_x)
        else:
            print(f"{run_id}: max {mx:.2f} is not log-scale, leaving unchanged",
                  flush=True)

    v = test_x.values

    n_bad = int((~np.isfinite(v)).sum())
    if n_bad:
        print(f"zeroing {n_bad} non-finite value(s)", flush=True)
        v[~np.isfinite(v)] = 0.0

    n_neg = int((v < 0).sum())
    if n_neg:
        print(f"clipping {n_neg} negative value(s) to zero", flush=True)
        v[v < 0] = 0.0

    print(f"psi range: {v.min():.3f} to {v.max():.3f}, "
          f"median {np.median(v):.3f}", flush=True)

    psis = v.T.astype(np.float32)
    sample_names = list(test_x.index)

    return psis, sample_names


def prediction_to_df(pred, sample_names, celltypes):
    if isinstance(pred, pd.DataFrame):
        pred_df = pred.copy()
        pred_df.index = sample_names

        if pred_df.shape[1] == len(celltypes):
            pred_df.columns = celltypes
    else:
        pred_df = pd.DataFrame(
            np.asarray(pred),
            index=sample_names,
            columns=celltypes,
        )

    row_sums = pred_df.sum(axis=1).replace(0, np.nan)
    pred_df = pred_df.div(row_sums, axis=0).fillna(0.0)

    return pred_df


def save_confidence_intervals(model, sample_names, celltypes, sig, out_file):
    intervals = model.compute_marginal_confidence_intervals(sig=sig)

    rows = []

    for i, sample in enumerate(sample_names):
        for j, ct in enumerate(celltypes):
            lower, upper = intervals[i][j]

            rows.append(
                {
                    "sample": sample,
                    "celltype": ct,
                    "lower": lower,
                    "upper": upper,
                    "sig": sig,
                }
            )

    ci_df = pd.DataFrame(rows)
    write_table(ci_df, out_file, sep="\t", index=False)


def save_marginal_sd(model, out_file, ref_sig=0.99, check_levels=(0.50, 0.05)):
    """
    Standard deviations behind the marginal confidence intervals.

    RNA-Sieve builds these from the Godambe information and then discards them,
    returning only the bounds. The model does retain the half-widths in
    `marginal_ci_errs`, and the significance level enters only as the final
    multiplier

        c = norm.isf(sig / 2)

    so dividing the half-widths by that constant recovers standard deviations
    that are identical at every level. Exporting them once means any interval
    can be rebuilt later as

        lower = max(p - norm.isf(sig / 2) * sd, 0)
        upper = min(p + norm.isf(sig / 2) * sd, 1)

    which is exactly what the method itself returns, since its interval is a
    Wald interval on the Godambe standard error.

    The bounds are clipped to [0, 1] before the half-width is taken, so an
    entry whose interval reached a boundary yields an understated value. A
    deliberately narrow reference interval keeps the bounds away from the
    boundary; check_levels re-derives the same quantity at wider levels and
    reports any disagreement, which is the signature of clipping.
    """
    def sd_at(sig):
        model.compute_marginal_confidence_intervals(sig=sig)

        errs = model.marginal_ci_errs

        if errs is None:
            raise RuntimeError(
                "marginal_ci_errs is empty after computing intervals"
            )

        return errs.to_numpy() / norm.isf(sig / 2), errs

    sd, errs = sd_at(ref_sig)

    for sig in check_levels:
        other, _ = sd_at(sig)

        with np.errstate(divide="ignore", invalid="ignore"):
            rel = np.abs(other - sd) / np.where(sd > 0, sd, np.nan)

        worst = np.nanmax(rel) if np.isfinite(rel).any() else 0.0

        if worst > 1e-6:
            print(f"  note: standard deviations from sig={sig} differ from "
                  f"sig={ref_sig} by up to {worst:.3%}, which indicates "
                  f"clipping at the simplex boundary", flush=True)

    df = pd.DataFrame(sd, index=list(errs.index), columns=list(errs.columns))
    df.index.name = "sample"
    write_table(df, out_file, sep="\t")

    return df


# =============================================================================
# 4) Per-test-file run
# =============================================================================

def run_one_test_file(train_adata, test_path):
    test_path = Path(test_path)
    run_id = test_path.stem

    pred_file = OUT_PRED / f"{run_id}_rnasieve_{RUN_LABEL}_proportions.tsv"

    if pred_file.exists() and not OVERWRITE:
        print("\n" + "=" * 80, flush=True)
        print(f"Skipping {run_id}: prediction already exists", flush=True)
        print(" ", pred_file, flush=True)
        print("=" * 80, flush=True)
        return {
            "run_label": RUN_LABEL,
            "train_file": str(TRAIN_PATH),
            "test_file": str(test_path),
            "run_id": run_id,
            "prediction_file": str(pred_file),
            "status": "skipped",
        }

    print("\n" + "=" * 80, flush=True)
    print("Processing:", test_path, flush=True)
    print("=" * 80, flush=True)

    test_adata = sc.read_h5ad(test_path)
    test_adata.var_names_make_unique()

    test_truth = get_test_truth(test_adata)

    train_sub, test_sub, common_genes = intersect_genes(
        train_adata,
        test_adata,
    )

    print("Intersected gene number:", len(common_genes), flush=True)

    celltypes = get_celltypes(train_sub)
    print("Cell types:", celltypes, flush=True)

    intermediate_dir = OUT_INTERMEDIATE / run_id
    intermediate_dir.mkdir(parents=True, exist_ok=True)

    if test_truth is not None:
        print("Cytometry truth columns:", list(test_truth.columns), flush=True)
        missing = [c for c in test_truth.columns if c not in celltypes]
        extra = [c for c in celltypes if c not in test_truth.columns]
        if missing:
            print("WARNING: truth cell types absent from reference:", missing,
                  flush=True)
        if extra:
            print("NOTE: reference cell types absent from truth:", extra,
                  flush=True)
        write_table(test_truth, intermediate_dir / "cytometry_truth.tsv", sep="\t")
    else:
        print("No numeric truth columns found in test .obs", flush=True)

    print("Building RNA-Sieve reference from single-cell counts", flush=True)
    counts_by_celltype = build_counts_by_celltype_from_single_cells(
        train_sub=train_sub,
        celltypes=celltypes,
    )

    psis, sample_names = make_bulk_psi(test_sub, run_id)

    print("Reference cell types:", len(counts_by_celltype), flush=True)
    print("Bulk matrix shape for RNA-Sieve:", psis.shape, flush=True)

    print("Fitting RNA-Sieve model", flush=True)
    model, cleaned_psis = model_from_raw_counts(
        counts_by_celltype,
        psis,
    )

    print("Predicting proportions", flush=True)
    pred_raw = model.predict(cleaned_psis)

    pred = prediction_to_df(
        pred=pred_raw,
        sample_names=sample_names,
        celltypes=celltypes,
    )

    write_table(pred, pred_file, sep="\t")

    print("Saved predictions:", pred_file, flush=True)

    ci_files = []

    for sig in CI_SIG_LEVELS:
        sig_label = coverage_label(sig)
        ci_file = OUT_CI / f"{run_id}_rnasieve_{RUN_LABEL}_ci_{sig_label}.tsv"

        if ci_file.exists() and not OVERWRITE:
            ci_files.append(str(ci_file))
            print(f"Confidence intervals for {sig_label}% already exist:",
                  ci_file, flush=True)
            continue

        try:
            save_confidence_intervals(
                model=model,
                sample_names=sample_names,
                celltypes=celltypes,
                sig=sig,
                out_file=ci_file,
            )

            ci_files.append(str(ci_file))
            print(f"Saved confidence intervals for sig={sig}:", ci_file,
                  flush=True)

        except Exception as e:
            print(
                f"WARNING: no {sig_label}% confidence intervals (sig={sig}):",
                repr(e),
                flush=True,
            )

    sd_file = OUT_SD / f"{run_id}_rnasieve_{RUN_LABEL}_sd.tsv"

    if sd_file.exists() and not OVERWRITE:
        print("Standard deviations already exist:", sd_file, flush=True)
    else:
        try:
            sd_df = save_marginal_sd(model, sd_file)
            print(f"Saved standard deviations ({sd_df.shape[0]} x "
                  f"{sd_df.shape[1]}):", sd_file, flush=True)
        except Exception as e:
            print("WARNING: could not save standard deviations:", repr(e),
                  flush=True)

    write_table(pd.Series(common_genes),
        intermediate_dir / "genes.tsv",
        sep="\t",
        index=False,
        header=False,
    )

    write_table(pd.Series(celltypes),
        intermediate_dir / "celltypes.tsv",
        sep="\t",
        index=False,
        header=False,
    )

    write_table(pd.Series(sample_names),
        intermediate_dir / "samplenames.tsv",
        sep="\t",
        index=False,
        header=False,
    )

    return {
        "run_label": RUN_LABEL,
        "train_file": str(TRAIN_PATH),
        "test_file": str(test_path),
        "run_id": run_id,
        "prediction_file": str(pred_file),
        "confidence_interval_files": ";".join(ci_files),
        "ci_sig_levels": ",".join(map(str, CI_SIG_LEVELS)),
        "sd_file": str(sd_file),
        "n_train_samples": int(train_sub.n_obs),
        "n_reference_cells_used": sum(x.shape[1] for x in counts_by_celltype.values()),
        "n_test_samples": int(test_sub.n_obs),
        "n_genes": len(common_genes),
        "n_celltypes": len(celltypes),
        "has_truth": test_truth is not None,
        "log_scale_corrected": run_id in LOG_SCALE_DATASETS,
        "used_pseudobulk_weighted_reference": False,
        "used_single_cell_reference": True,
        "rnasieve_scipy_x0_patch": True,
        "status": "complete",
    }


# =============================================================================
# 5) Main
# =============================================================================

def list_test_files():
    test_files = sorted(TEST_DIR.glob("*.h5ad"))
    if len(test_files) != 8:
        raise ValueError(f"Expected 8 real-bulk .h5ad files in {TEST_DIR}, found {len(test_files)}")

    if len(test_files) == 0:
        raise FileNotFoundError(f"No test .h5ad files found in: {TEST_DIR}")

    return test_files


def main():
    if not TRAIN_PATH.exists():
        raise FileNotFoundError(f"Single-cell reference not found: {TRAIN_PATH}")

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
    print("Overwrite existing:", OVERWRITE, flush=True)
    print("Single-cell reference:", TRAIN_PATH, flush=True)
    print("Total test files:", len(test_files), flush=True)
    for i, p in enumerate(test_files):
        print(f"  [{i}] {p.name}", flush=True)
    print("This task processes:", [str(p) for p in selected], flush=True)
    print("Output root:", OUTPUT_ROOT, flush=True)

    train_adata = sc.read_h5ad(TRAIN_PATH)
    train_adata.var_names_make_unique()

    summaries = []

    for test_path in selected:
        summaries.append(
            run_one_test_file(
                train_adata=train_adata,
                test_path=test_path,
            )
        )

    summary_df = pd.DataFrame(summaries)

    summary_file = OUT_LOG / f"run_summary_{tag}_rerun.tsv"
    write_table(summary_df, summary_file, sep="\t", index=False)

    print("\nFinished.", flush=True)
    print("Summary saved in:", summary_file, flush=True)


if __name__ == "__main__":
    main()
