import warnings
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc

from rnasieve.preprocessing import model_from_raw_counts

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

OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/rnasieve_covid"
)

OUT_PRED = OUTPUT_ROOT / "predictions"
OUT_CI = OUTPUT_ROOT / "confidence_intervals"
OUT_INTERMEDIATE = OUTPUT_ROOT / "intermediate"
OUT_LOG = OUTPUT_ROOT / "logs"

for d in (OUTPUT_ROOT, OUT_PRED, OUT_CI, OUT_INTERMEDIATE, OUT_LOG):
    d.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1) Settings
# =============================================================================

CELLTYPE_UNS_KEY = "cell_types"

# Run RNA-Sieve confidence intervals at these values
CI_SIG_LEVELS = [0.95, 0.90, 0.80]

# Keep all pseudo-reference components by default
MIN_COMPONENT_SUM = 0.0


# =============================================================================
# 2) Helpers
# =============================================================================

def _densify(x):
    if sp.issparse(x):
        return x.toarray()
    return np.asarray(x)


def adata_to_df(adata):
    """
    Convert AnnData X to a pandas DataFrame.

    AnnData stores X as observations x genes.
    Here observations are pseudobulk samples.
    Output: samples x genes.
    """
    x = _densify(adata.X).astype(np.float32)

    return pd.DataFrame(
        x,
        index=adata.obs_names.astype(str),
        columns=adata.var_names.astype(str),
    )


def get_celltypes(train_adata):
    """
    Get cell-type columns from train_bulk.h5ad.

    If train_adata.uns['cell_types'] exists, use that.
    Otherwise use numeric columns in train_adata.obs.
    This ignores string metadata columns such as 'sample'.
    """
    uns_ct = train_adata.uns.get(CELLTYPE_UNS_KEY, None)

    if uns_ct is not None and len(list(uns_ct)) > 0:
        return list(uns_ct)

    numeric = train_adata.obs.select_dtypes(include=[np.number])

    if numeric.shape[1] == 0:
        raise ValueError(
            "No numeric cell-type proportion columns found in train_bulk.h5ad .obs "
            "and no uns['cell_types'] key found."
        )

    return list(numeric.columns)


def intersect_genes(train_adata, test_adata):
    """
    Subset training and test AnnData to common genes.

    Preserves the training gene order.
    """
    test_genes = set(map(str, test_adata.var_names))
    common_genes = [
        g for g in map(str, train_adata.var_names)
        if g in test_genes
    ]

    if len(common_genes) == 0:
        raise ValueError("No intersecting genes between train and test.")

    train_sub = train_adata[:, common_genes].copy()
    test_sub = test_adata[:, common_genes].copy()

    return train_sub, test_sub, common_genes


def build_counts_by_celltype_from_training_pseudobulk(train_sub, celltypes):
    """
    Build RNA-Sieve reference dictionary.

    RNA-Sieve expects:
        counts_by_celltype[celltype] = genes x reference_observations matrix

    Your current reference is train_bulk.h5ad:
        X   = training pseudobulk expression
        obs = ground-truth cell-type proportions

    Since this is not a single-cell reference, this creates a pseudo-reference
    by weighting each training pseudobulk by its known cell-type proportion:

        pseudo_counts_for_ct[sample, gene] =
            train_counts[sample, gene] * prop[sample, ct]

    Then each cell-type matrix is transposed to genes x samples.
    """
    train_x = adata_to_df(train_sub)

    props = train_sub.obs.loc[:, celltypes].copy()
    props = props.apply(pd.to_numeric).astype(np.float32)
    props.index = train_x.index

    # Normalize proportions if there is small numerical drift
    row_sums = props.sum(axis=1).replace(0, np.nan)
    props = props.div(row_sums, axis=0).fillna(0.0)

    counts_by_celltype = {}

    for ct in celltypes:
        weights = props[ct].values.astype(np.float32)

        component = train_x.values * weights[:, None]

        if MIN_COMPONENT_SUM > 0:
            keep = component.sum(axis=1) > MIN_COMPONENT_SUM
            component = component[keep, :]

        if component.shape[0] == 0:
            raise ValueError(
                f"No nonzero pseudo-reference samples remain for cell type: {ct}"
            )

        # RNA-Sieve wants genes x reference observations
        counts_by_celltype[ct] = component.T.astype(np.float32)

    return counts_by_celltype


def make_bulk_psi(test_sub):
    """
    RNA-Sieve expects bulk input:
        psis = genes x bulk_samples
    """
    test_x = adata_to_df(test_sub)

    psis = test_x.values.T.astype(np.float32)
    sample_names = list(test_x.index)

    return psis, sample_names


def prediction_to_df(pred, sample_names, celltypes):
    """
    Convert RNA-Sieve prediction output to samples x celltypes DataFrame.
    """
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

    # Renormalize rows to sum to 1
    row_sums = pred_df.sum(axis=1).replace(0, np.nan)
    pred_df = pred_df.div(row_sums, axis=0).fillna(0.0)

    return pred_df


def save_confidence_intervals(model, sample_names, celltypes, sig, out_file):
    """
    Save RNA-Sieve marginal confidence intervals in long format.

    Output columns:
        sample, celltype, lower, upper, sig
    """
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
    ci_df.to_csv(out_file, sep="\t", index=False)


# =============================================================================
# 3) Per-test-file run
# =============================================================================

def run_one_test_file(train_adata, test_path):
    test_path = Path(test_path)
    run_id = test_path.stem

    print("\n" + "=" * 80)
    print("Processing:", test_path)
    print("=" * 80)

    test_adata = sc.read_h5ad(test_path)
    test_adata.var_names_make_unique()

    # -------------------------------------------------------------------------
    # Gene intersection
    # -------------------------------------------------------------------------
    train_sub, test_sub, common_genes = intersect_genes(
        train_adata,
        test_adata,
    )

    print("Intersected gene number:", len(common_genes))

    # -------------------------------------------------------------------------
    # Cell-type proportions from train obs
    # -------------------------------------------------------------------------
    celltypes = get_celltypes(train_sub)
    print("Cell types:", celltypes)

    train_sub.obs = train_sub.obs.loc[:, celltypes].copy()
    train_sub.obs = train_sub.obs.apply(pd.to_numeric).astype(np.float32)

    # -------------------------------------------------------------------------
    # Build RNA-Sieve input
    # -------------------------------------------------------------------------
    print("Building RNA-Sieve pseudo-reference")
    counts_by_celltype = build_counts_by_celltype_from_training_pseudobulk(
        train_sub=train_sub,
        celltypes=celltypes,
    )

    psis, sample_names = make_bulk_psi(test_sub)

    print("Reference cell types:", len(counts_by_celltype))
    print("Bulk matrix shape for RNA-Sieve:", psis.shape)

    # -------------------------------------------------------------------------
    # Fit RNA-Sieve and predict proportions
    # -------------------------------------------------------------------------
    print("Fitting RNA-Sieve model")
    model, cleaned_psis = model_from_raw_counts(
        counts_by_celltype,
        psis,
    )

    print("Predicting proportions")
    pred_raw = model.predict(cleaned_psis)

    pred = prediction_to_df(
        pred=pred_raw,
        sample_names=sample_names,
        celltypes=celltypes,
    )

    pred_file = OUT_PRED / f"{run_id}_rnasieve_proportions.tsv"
    pred.to_csv(pred_file, sep="\t")

    print("Saved predictions:", pred_file)

    # -------------------------------------------------------------------------
    # Confidence intervals for 0.95, 0.90, 0.80
    # -------------------------------------------------------------------------
    ci_files = []

    for sig in CI_SIG_LEVELS:
        sig_label = str(int(round(sig * 100)))

        ci_file = OUT_CI / f"{run_id}_rnasieve_ci_{sig_label}.tsv"

        try:
            save_confidence_intervals(
                model=model,
                sample_names=sample_names,
                celltypes=celltypes,
                sig=sig,
                out_file=ci_file,
            )

            ci_files.append(str(ci_file))
            print(f"Saved confidence intervals for sig={sig}:", ci_file)

        except Exception as e:
            print(
                f"WARNING: Could not compute confidence intervals for sig={sig}:",
                repr(e),
            )

    # -------------------------------------------------------------------------
    # Save intermediates
    # -------------------------------------------------------------------------
    intermediate_dir = OUT_INTERMEDIATE / run_id
    intermediate_dir.mkdir(parents=True, exist_ok=True)

    pd.Series(common_genes).to_csv(
        intermediate_dir / "genes.tsv",
        sep="\t",
        index=False,
        header=False,
    )

    pd.Series(celltypes).to_csv(
        intermediate_dir / "celltypes.tsv",
        sep="\t",
        index=False,
        header=False,
    )

    pd.Series(sample_names).to_csv(
        intermediate_dir / "samplenames.tsv",
        sep="\t",
        index=False,
        header=False,
    )

    return {
        "test_file": str(test_path),
        "prediction_file": str(pred_file),
        "confidence_interval_files": ";".join(ci_files),
        "ci_sig_levels": ",".join(map(str, CI_SIG_LEVELS)),
        "n_train_samples": int(train_sub.n_obs),
        "n_test_samples": int(test_sub.n_obs),
        "n_genes": len(common_genes),
        "n_celltypes": len(celltypes),
        "used_pseudobulk_weighted_reference": True,
    }


# =============================================================================
# 4) Main loop
# =============================================================================

def main():
    if not TRAIN_PATH.exists():
        raise FileNotFoundError(f"Training file not found: {TRAIN_PATH}")

    if not TEST_DIR.exists():
        raise FileNotFoundError(f"Test directory not found: {TEST_DIR}")

    test_files = sorted(TEST_DIR.glob("*.h5ad"))

    if len(test_files) == 0:
        raise FileNotFoundError(f"No test .h5ad files found in: {TEST_DIR}")

    print("Training file:", TRAIN_PATH)
    print("Number of test files:", len(test_files))
    print("Output root:", OUTPUT_ROOT)

    train_adata = sc.read_h5ad(TRAIN_PATH)
    train_adata.var_names_make_unique()

    summaries = []

    for test_path in test_files:
        summaries.append(
            run_one_test_file(
                train_adata=train_adata,
                test_path=test_path,
            )
        )

    summary_df = pd.DataFrame(summaries)

    summary_file = OUT_LOG / "run_summary.tsv"
    summary_df.to_csv(summary_file, sep="\t", index=False)

    print("\nFinished all test files.")
    print("Predictions saved in:", OUT_PRED)
    print("Confidence intervals saved in:", OUT_CI)
    print("Intermediate files saved in:", OUT_INTERMEDIATE)
    print("Summary saved in:", summary_file)


if __name__ == "__main__":
    main()