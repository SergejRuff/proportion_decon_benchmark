import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.optimize
from scipy.stats import norm
import scanpy as sc

from rnasieve.preprocessing import model_from_raw_counts
import rnasieve.algo as rna_algo

from bench_helpers import read_task, require_files, method_dir, write_summary

warnings.filterwarnings("ignore")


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
        phi_tmp = np.frombuffer(rna_algo.shared_dict[shared_array_id]).reshape(phi_shape)
        phi_tmp[row_idx, :] = phi_row_clipped

    return phi_row_clipped


rna_algo._minimize_phi_row_grad = _minimize_phi_row_grad_fixed


METHOD = "rnasieve"
OVERWRITE = False

CELLTYPE_UNS_KEY = "cell_types"
CI_SIG_LEVELS = [0.05, 0.10, 0.20]
MIN_COMPONENT_SUM = 0.0


def coverage_label(sig):
    return str(int(round((1.0 - sig) * 100)))


def _densify(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def adata_to_df(adata):
    return pd.DataFrame(
        _densify(adata.X).astype(np.float32),
        index=adata.obs_names.astype(str),
        columns=adata.var_names.astype(str),
    )


def get_celltypes(train_adata):
    uns_ct = train_adata.uns.get(CELLTYPE_UNS_KEY, None)
    if uns_ct is not None and len(list(uns_ct)) > 0:
        return list(uns_ct)

    numeric = train_adata.obs.select_dtypes(include=[np.number])
    if numeric.shape[1] == 0:
        raise ValueError(
            "No numeric cell-type proportion columns found in the training .obs "
            "and no uns['cell_types'] key found."
        )
    return list(numeric.columns)


def intersect_genes(train_adata, test_adata):
    test_genes = set(map(str, test_adata.var_names))
    common_genes = [g for g in map(str, train_adata.var_names) if g in test_genes]

    if len(common_genes) == 0:
        raise ValueError("No intersecting genes between train and test.")

    return train_adata[:, common_genes].copy(), test_adata[:, common_genes].copy(), common_genes


def build_counts_by_celltype_from_training_pseudobulk(train_sub, celltypes):
    train_x = adata_to_df(train_sub)

    props = train_sub.obs.loc[:, celltypes].copy()
    props = props.apply(pd.to_numeric).astype(np.float32)
    props.index = train_x.index

    row_sums = props.sum(axis=1).replace(0, np.nan)
    props = props.div(row_sums, axis=0).fillna(0.0)

    counts_by_celltype = {}

    for ct in celltypes:
        weights = props[ct].values.astype(np.float32)
        component = train_x.values * weights[:, None]

        if MIN_COMPONENT_SUM > 0:
            component = component[component.sum(axis=1) > MIN_COMPONENT_SUM, :]

        if component.shape[0] == 0:
            raise ValueError(f"No nonzero pseudo-reference samples remain for cell type: {ct}")

        counts_by_celltype[ct] = component.T.astype(np.float32)

    return counts_by_celltype


def prediction_to_df(pred, sample_names, celltypes):
    if isinstance(pred, pd.DataFrame):
        pred_df = pred.copy()
        pred_df.index = sample_names
        if pred_df.shape[1] == len(celltypes):
            pred_df.columns = celltypes
    else:
        pred_df = pd.DataFrame(np.asarray(pred), index=sample_names, columns=celltypes)

    row_sums = pred_df.sum(axis=1).replace(0, np.nan)
    return pred_df.div(row_sums, axis=0).fillna(0.0)


def save_confidence_intervals(model, sample_names, celltypes, sig, out_file):
    intervals = model.compute_marginal_confidence_intervals(sig=sig)

    rows = []
    for i, sample in enumerate(sample_names):
        for j, ct in enumerate(celltypes):
            lower, upper = intervals[i][j]
            rows.append({"sample": sample, "celltype": ct, "lower": lower,
                         "upper": upper, "sig": sig})

    pd.DataFrame(rows).to_csv(out_file, sep="\t", index=False)


def save_marginal_sd(model, out_file, ref_sig=0.99, check_levels=(0.50, 0.05)):
    def sd_at(sig):
        model.compute_marginal_confidence_intervals(sig=sig)
        errs = model.marginal_ci_errs
        if errs is None:
            raise RuntimeError("marginal_ci_errs is empty after computing intervals")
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
    df.to_csv(out_file, sep="\t")
    return df


def main():
    task = read_task()
    require_files(task, ("train_h5ad", "test_h5ad"))

    run_id = task["dataset"]

    out_pred = method_dir(task, METHOD, "predictions")
    out_ci = method_dir(task, METHOD, "confidence_intervals")
    out_sd = method_dir(task, METHOD, "standard_deviations")
    inter_dir = method_dir(task, METHOD, "intermediate", run_id)

    pred_file = out_pred / f"{run_id}_rnasieve_proportions.tsv"

    if pred_file.exists() and not OVERWRITE:
        print("Skipping, prediction exists:", pred_file, flush=True)
        return

    train_adata = sc.read_h5ad(task["train_h5ad"])
    train_adata.var_names_make_unique()

    test_adata = sc.read_h5ad(task["test_h5ad"])
    test_adata.var_names_make_unique()

    train_sub, test_sub, common_genes = intersect_genes(train_adata, test_adata)
    print("Intersected gene number:", len(common_genes), flush=True)

    celltypes = get_celltypes(train_sub)
    print("Cell types:", celltypes, flush=True)

    train_sub.obs = train_sub.obs.loc[:, celltypes].apply(pd.to_numeric).astype(np.float32)

    print("Building RNA-Sieve pseudo-reference", flush=True)
    counts_by_celltype = build_counts_by_celltype_from_training_pseudobulk(train_sub, celltypes)

    test_x = adata_to_df(test_sub)
    psis = test_x.values.T.astype(np.float32)
    sample_names = list(test_x.index)

    print("Bulk matrix shape for RNA-Sieve:", psis.shape, flush=True)

    print("Fitting RNA-Sieve model", flush=True)
    model, cleaned_psis = model_from_raw_counts(counts_by_celltype, psis)

    print("Predicting proportions", flush=True)
    pred = prediction_to_df(model.predict(cleaned_psis), sample_names, celltypes)
    pred.to_csv(pred_file, sep="\t")
    print("Saved predictions:", pred_file, flush=True)

    ci_files = []
    for sig in CI_SIG_LEVELS:
        label = coverage_label(sig)
        ci_file = out_ci / f"{run_id}_rnasieve_ci_{label}.tsv"
        try:
            save_confidence_intervals(model, sample_names, celltypes, sig, ci_file)
            ci_files.append(str(ci_file))
            print(f"Saved {label}% confidence intervals (sig={sig}):", ci_file, flush=True)
        except Exception as e:
            print(f"WARNING: no {label}% confidence intervals (sig={sig}):", repr(e), flush=True)

    sd_file = out_sd / f"{run_id}_rnasieve_sd.tsv"
    try:
        sd_df = save_marginal_sd(model, sd_file)
        print(f"Saved standard deviations ({sd_df.shape[0]} x {sd_df.shape[1]}):",
              sd_file, flush=True)
    except Exception as e:
        print("WARNING: could not save standard deviations:", repr(e), flush=True)

    pd.Series(common_genes).to_csv(inter_dir / "genes.tsv", sep="\t", index=False, header=False)
    pd.Series(celltypes).to_csv(inter_dir / "celltypes.tsv", sep="\t", index=False, header=False)
    pd.Series(sample_names).to_csv(inter_dir / "samplenames.tsv", sep="\t", index=False, header=False)

    write_summary(task, METHOD, {
        "prediction_file": str(pred_file),
        "confidence_interval_files": ";".join(ci_files),
        "ci_sig_levels": ",".join(map(str, CI_SIG_LEVELS)),
        "sd_file": str(sd_file),
        "n_train_samples": int(train_sub.n_obs),
        "n_test_samples": int(test_sub.n_obs),
        "n_genes": len(common_genes),
        "n_celltypes": len(celltypes),
    })


if __name__ == "__main__":
    main()
