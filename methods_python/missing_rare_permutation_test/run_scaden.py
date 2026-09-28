import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc

from bench_helpers import read_task, require_files, method_dir, write_summary


_processing = None
_training = None
_prediction = None
_import_errors = []

try:
    from scaden.process import processing as _processing
except Exception as e:
    _import_errors.append(f"scaden.process.processing: {e}")

try:
    from scaden.train import training as _training
except Exception as e:
    _import_errors.append(f"scaden.train.training: {e}")

try:
    from scaden.predict import prediction as _prediction
except Exception as e:
    _import_errors.append(f"scaden.predict.prediction: {e}")

if _processing is None or _training is None or _prediction is None:
    raise ImportError(
        "Could not import Scaden's processing/training/prediction.\n"
        "Attempts:\n  " + "\n  ".join(_import_errors)
    )

processing = _processing
training = _training
prediction = _prediction

warnings.filterwarnings("ignore")


METHOD = "scaden"
OVERWRITE = False

VAR_CUTOFF = 0.1
BATCH_SIZE = 128
LEARNING_RATE = 0.0001
NUM_STEPS = 5000
SEED = 0
TRAIN_DATASETS = ""


def _densify(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def infer_celltypes(train_adata):
    uns_ct = train_adata.uns.get("cell_types", None)
    if uns_ct is not None and len(list(uns_ct)) > 0:
        return list(uns_ct)

    numeric = train_adata.obs.select_dtypes(include=[np.number])
    if numeric.shape[1] == 0:
        raise ValueError(
            "No numeric proportion columns in the training .obs and no uns['cell_types']."
        )
    return list(numeric.columns)


def prepare_training_h5ad(train_path, out_path):
    adata = sc.read_h5ad(train_path)
    adata.var_names_make_unique()

    celltypes = infer_celltypes(adata)

    row_sums = adata.obs[celltypes].to_numpy(dtype=float).sum(axis=1)
    if not np.allclose(row_sums, 1.0, atol=0.05):
        warnings.warn(
            "Training .obs cell-type fractions do not all sum to ~1 "
            f"(min={row_sums.min():.3f}, max={row_sums.max():.3f})."
        )

    adata.uns["cell_types"] = list(celltypes)

    if "ds" not in adata.obs.columns:
        adata.obs["ds"] = "train_bulk"

    adata.write_h5ad(out_path)
    return list(celltypes)


def h5ad_to_bulk_txt(test_path, out_txt):
    adata = sc.read_h5ad(test_path)
    adata.var_names_make_unique()

    df = pd.DataFrame(
        _densify(adata.X).astype(np.float32),
        index=adata.obs_names.astype(str),
        columns=adata.var_names.astype(str),
    ).T
    df.index.name = "gene"
    df.to_csv(out_txt, sep="\t")
    return list(adata.obs_names.astype(str))


def main():
    task = read_task()
    require_files(task, ("train_h5ad", "test_h5ad"))

    run_id = task["dataset"]

    inter_dir = method_dir(task, METHOD, "intermediate", run_id)
    model_dir = method_dir(task, METHOD, "models", run_id)
    out_pred = method_dir(task, METHOD, "predictions")

    out_name = out_pred / f"{run_id}_scaden_predictions.txt"

    if out_name.exists() and not OVERWRITE:
        print("Skipping, prediction exists:", out_name, flush=True)
        return

    train_h5ad = inter_dir / "scaden_train.h5ad"
    celltypes = prepare_training_h5ad(task["train_h5ad"], train_h5ad)
    print("Prepared training data:", train_h5ad, flush=True)
    print("Cell types:", celltypes, flush=True)

    bulk_txt = inter_dir / f"{run_id}_bulk.txt"
    sample_names = h5ad_to_bulk_txt(task["test_h5ad"], bulk_txt)
    print("Wrote bulk txt:", bulk_txt, "| samples:", len(sample_names), flush=True)

    processed_path = inter_dir / "processed.h5ad"

    print("Scaden process", flush=True)
    processing(
        data_path=str(bulk_txt),
        training_data=str(train_h5ad),
        processed_path=str(processed_path),
        var_cutoff=VAR_CUTOFF,
    )

    print("Scaden train", flush=True)
    training(
        data_path=str(processed_path),
        train_datasets=TRAIN_DATASETS,
        model_dir=str(model_dir),
        batch_size=BATCH_SIZE,
        learning_rate=LEARNING_RATE,
        num_steps=NUM_STEPS,
        seed=SEED,
    )

    print("Scaden predict", flush=True)
    prediction(
        model_dir=str(model_dir),
        data_path=str(bulk_txt),
        out_name=str(out_name),
        seed=SEED,
    )
    print("Saved predictions:", out_name, flush=True)

    write_summary(task, METHOD, {
        "prediction_file": str(out_name),
        "processed_file": str(processed_path),
        "model_dir": str(model_dir),
        "n_test_samples": len(sample_names),
        "n_celltypes": len(celltypes),
        "var_cutoff": VAR_CUTOFF,
        "num_steps": NUM_STEPS,
    })


if __name__ == "__main__":
    main()
