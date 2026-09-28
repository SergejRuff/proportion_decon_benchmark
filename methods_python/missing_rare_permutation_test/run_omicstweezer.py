#!/usr/bin/env python3

import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
from sklearn.preprocessing import MinMaxScaler

from OmicsTweezer import deconvolution

from bench_helpers import read_task, require_files, method_dir, write_summary

warnings.filterwarnings("ignore")


METHOD = "omicstweezer"
OVERWRITE = False

SCALE = True
OT_WEIGHT = 1
BATCH_SIZE = 128
EPOCHS = 30
DEVICE = None
SEED = 42

CELLTYPE_UNS_KEY = "cell_types"
ARCHITECTURE_ORDER = ["m256", "m512", "m1024"]


def _densify(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def get_celltypes(train_adata):
    uns_ct = train_adata.uns.get(CELLTYPE_UNS_KEY, None)
    if uns_ct is not None and len(list(uns_ct)) > 0:
        return [str(c) for c in uns_ct]

    numeric = train_adata.obs.select_dtypes(include=[np.number])
    if numeric.shape[1] == 0:
        raise ValueError(
            "No numeric proportion columns found in the training .obs and "
            "no uns['cell_types']. Cannot determine cell types."
        )
    return [str(c) for c in numeric.columns]


def intersect_genes(train_adata, test_adata):
    test_genes = set(map(str, test_adata.var_names))
    common = [g for g in map(str, train_adata.var_names) if g in test_genes]

    if len(common) == 0:
        raise ValueError("No intersecting genes between train and test.")

    return train_adata[:, common].copy(), test_adata[:, common].copy(), common


def attach_dummy_target_obs(test_sub, train_sub, celltypes):
    n = test_sub.n_obs
    if train_sub.n_obs == 0:
        raise ValueError("The training AnnData object contains no samples.")

    reps = int(np.ceil(n / train_sub.n_obs))
    dummy = pd.concat([train_sub.obs.loc[:, celltypes]] * reps, axis=0).iloc[:n].copy()
    dummy.index = test_sub.obs_names

    test_sub.obs = (
        dummy.loc[:, celltypes]
        .apply(pd.to_numeric, errors="raise")
        .astype(np.float32)
    )
    return test_sub


def _as_frame(obj, index, columns, what):
    if isinstance(obj, pd.DataFrame):
        obj_cols = [str(c) for c in obj.columns]
        if obj_cols != list(columns) and set(obj_cols) == set(columns):
            obj = obj.loc[:, list(columns)]
        array = obj.to_numpy()
    else:
        array = np.asarray(obj)

    if array.ndim != 2:
        raise ValueError(f"{what} is not a 2-D table: shape {array.shape}.")

    if array.shape[1] != len(columns):
        raise ValueError(
            f"{what} has {array.shape[1]} columns but {len(columns)} cell "
            f"types were expected."
        )

    if array.shape[0] != len(index):
        print(
            f"WARNING: {what} has {array.shape[0]} rows but {len(index)} "
            f"target samples; falling back to a positional index.",
            flush=True,
        )
        row_index = pd.RangeIndex(array.shape[0])
    else:
        row_index = pd.Index(index)

    return pd.DataFrame(array, index=row_index, columns=list(columns))


def unpack_result(result, index, columns):
    if not isinstance(result, dict):
        raise TypeError(
            "deconvolution.mian did not return a dict; got "
            f"{type(result).__name__}."
        )

    for key in ("average", "per_model"):
        if key not in result:
            raise KeyError(
                f"deconvolution.mian returned no '{key}'; keys were {sorted(result)}."
            )

    average = _as_frame(result["average"], index, columns, "average")

    raw_per_model = result["per_model"]
    if not isinstance(raw_per_model, dict):
        raw_per_model = {f"model_{i}": fr for i, fr in enumerate(raw_per_model)}

    ordered_keys = [k for k in ARCHITECTURE_ORDER if k in raw_per_model]
    ordered_keys += [k for k in raw_per_model if k not in ordered_keys]

    per_model = {
        key: _as_frame(raw_per_model[key], index, columns, f"per_model[{key}]")
        for key in ordered_keys
    }

    row_sums = average.sum(axis=1).replace(0, np.nan)
    average = average.div(row_sums, axis=0).fillna(0.0)

    return average, per_model


def main():
    task = read_task()
    require_files(task, ("train_h5ad", "test_h5ad"))

    run_id = task["dataset"]
    pred_file = method_dir(task, METHOD, "predictions") / f"{run_id}_omicstweezer_proportions.tsv"

    if pred_file.exists() and not OVERWRITE:
        print("Skipping, prediction exists:", pred_file, flush=True)
        return

    train_adata = sc.read_h5ad(task["train_h5ad"])
    train_adata.var_names_make_unique()

    test_adata = sc.read_h5ad(task["test_h5ad"])
    test_adata.var_names_make_unique()

    train_sub, test_sub, common = intersect_genes(train_adata, test_adata)
    print("Intersected gene number:", len(common), flush=True)

    celltypes = get_celltypes(train_sub)
    train_sub.uns[CELLTYPE_UNS_KEY] = list(celltypes)
    print("Cell types:", celltypes, flush=True)

    train_sub.obs = (
        train_sub.obs.loc[:, celltypes]
        .apply(pd.to_numeric, errors="raise")
        .astype(np.float32)
    )

    train_sub.X = _densify(train_sub.X).astype(np.float32)
    test_sub.X = _densify(test_sub.X).astype(np.float32)

    if SCALE:
        print("MinMax scaling source and target", flush=True)
        train_sub.X = MinMaxScaler().fit_transform(train_sub.X)
        test_sub.X = MinMaxScaler().fit_transform(test_sub.X)

    sample_names = list(test_sub.obs_names.astype(str))

    test_sub = attach_dummy_target_obs(test_sub, train_sub, celltypes)

    print("Training + predicting with OmicsTweezer", flush=True)
    result = deconvolution.mian(
        necessary_data=train_sub,
        real_bulk=test_sub,
        ot_weight=OT_WEIGHT,
        sep="\t",
        batch_size=BATCH_SIZE,
        epochs=EPOCHS,
        device=DEVICE,
        seed=SEED,
    )

    pred, per_model = unpack_result(result, sample_names, celltypes)

    pred.to_csv(pred_file, sep="\t")
    print("Saved averaged proportions:", pred_file, flush=True)

    per_model_dir = method_dir(task, METHOD, "per_model", run_id)
    for key, frame in per_model.items():
        frame.to_csv(per_model_dir / f"{key}.tsv", sep="\t")

    write_summary(task, METHOD, {
        "prediction_file": str(pred_file),
        "n_train_samples": int(train_sub.n_obs),
        "n_test_samples": int(test_sub.n_obs),
        "n_genes": len(common),
        "n_celltypes": len(celltypes),
        "n_ensemble_models": len(per_model),
        "ensemble_models": ",".join(per_model),
        "scaled": SCALE,
        "ot_weight": OT_WEIGHT,
    })


if __name__ == "__main__":
    main()
