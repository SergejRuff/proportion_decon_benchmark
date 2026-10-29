#!/usr/bin/env python3

import copy
import os
import random
import sys
import time
import traceback
import warnings
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.preprocessing import MinMaxScaler, StandardScaler
from torch.optim import Adam
from torch.utils.data import DataLoader, Dataset
from tqdm import tqdm


# =============================================================================
# 0) Paths
# =============================================================================

DATA_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/data/data_derived/covid_immune_atlas/train_test_data"
)

TRAIN_PATH = DATA_ROOT / "train_bulk.h5ad"
TEST_DIR = DATA_ROOT / "test"

# Change only this value in the other split script.
RUN_MODE = "per_sample"

if RUN_MODE not in {"overall", "per_sample"}:
    raise ValueError("RUN_MODE must be 'overall' or 'per_sample'")

OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/tape_cov_10seeds_expr_prop"
)

# Predictions are separated by RUN_MODE below.
OUT_PRED = OUTPUT_ROOT / "predictions"

# Cell-type specific expression (signature matrices), separated by RUN_MODE.
OUT_SIGM = OUTPUT_ROOT / "expression"

# These outputs are separated so the overall and per-sample jobs can run safely
# at the same time without writing the same files.
OUT_MODEL = OUTPUT_ROOT / "models" / RUN_MODE
OUT_INTERMEDIATE = OUTPUT_ROOT / "intermediate" / RUN_MODE
OUT_LOG = OUTPUT_ROOT / "logs" / RUN_MODE
# Array tasks each write their own summary so concurrent jobs never collide.
_TASK_ID = os.environ.get("SLURM_ARRAY_TASK_ID")
_SHARD = f"_task{_TASK_ID}" if _TASK_ID is not None else ""

SUMMARY_FILE = OUT_LOG / f"run_summary{_SHARD}.tsv"

for directory in [
    OUTPUT_ROOT,
    OUT_PRED,
    OUT_SIGM,
    OUT_MODEL,
    OUT_INTERMEDIATE,
    OUT_LOG,
]:
    directory.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1) Settings
# =============================================================================

VARIANCE_THRESHOLD = 0.98
SCALER = "mms"
BATCH_SIZE = 128
EPOCHS = 128
SEEDS = list(range(10))

# False means:
# - valid existing predictions are skipped;
# - valid existing models are reused when a prediction is missing;
# - existing intermediate files are retained;
# - the existing summary is loaded and extended.
# Default: preserve existing results. Set OVERWRITE=TRUE to rerun them.
OVERWRITE = os.environ.get("OVERWRITE", "FALSE").strip().upper() == "TRUE"


def write_table(frame, path, **kwargs):
    """Keep output files; append new seed records to existing progress logs."""
    path = Path(path)
    if path.exists() and not OVERWRITE:
        if path.name.startswith("run_summary"):
            try:
                previous = pd.read_csv(path, sep=kwargs.get("sep", "\t"))
            except Exception:
                print(f"Keeping unreadable existing summary: {path}")
                return
            if set(previous.columns) != set(frame.columns):
                print(f"Keeping existing summary with a different schema: {path}")
                return
            keys = [k for k in ("run_id", "test_file", "seed", "adaptation_mode", "status")
                    if k in frame.columns]
            if not keys:
                return
            old_keys = set(previous[keys].fillna("").astype(str).itertuples(index=False, name=None))
            new_keys = frame[keys].fillna("").astype(str).itertuples(index=False, name=None)
            pending = frame.loc[[key not in old_keys for key in new_keys], previous.columns]
            if not pending.empty:
                pending.to_csv(path, **dict(kwargs, mode="a", header=False))
        return
    frame.to_csv(path, **kwargs)

# Continue with the remaining dataset/seed combinations after an error.
CONTINUE_ON_ERROR = True

DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
warnings.filterwarnings("ignore")


# =============================================================================
# 2) Reproducibility and small file helpers
# =============================================================================

def reproducibility(seed=1):
    seed = int(seed)
    torch.manual_seed(seed)
    random.seed(seed)
    np.random.seed(seed)

    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.benchmark = False


def temporary_path(path):
    path = Path(path)
    return path.with_name(f".{path.name}.tmp.{os.getpid()}")


def atomic_dataframe_to_csv(dataframe, path, **kwargs):
    path = Path(path)
    if path == SUMMARY_FILE:
        return write_table(dataframe, path, **kwargs)
    if path.exists() and not OVERWRITE:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = temporary_path(path)

    try:
        dataframe.to_csv(temp, **kwargs)
        os.replace(temp, path)
    finally:
        if temp.exists():
            temp.unlink()


def atomic_series_to_csv(series, path, **kwargs):
    path = Path(path)
    if path.exists() and not OVERWRITE:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = temporary_path(path)

    try:
        series.to_csv(temp, **kwargs)
        os.replace(temp, path)
    finally:
        if temp.exists():
            temp.unlink()


def atomic_save_model(state_dict, path):
    path = Path(path)
    if path.exists() and not OVERWRITE:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = temporary_path(path)

    try:
        torch.save(state_dict, temp)
        os.replace(temp, path)
    finally:
        if temp.exists():
            temp.unlink()


def atomic_save_npz(path, **arrays):
    path = Path(path)
    if path.exists() and not OVERWRITE:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(f".{path.stem}.tmp.{os.getpid()}.npz")

    try:
        np.savez_compressed(temp, **arrays)
        os.replace(temp, path)
    finally:
        if temp.exists():
            temp.unlink()


# =============================================================================
# 3) Data utilities
# =============================================================================

def adata_to_df(adata):
    x = adata.X

    if sp.issparse(x):
        x = x.toarray()

    dataframe = pd.DataFrame(
        x,
        index=adata.obs_names.astype(str),
        columns=adata.var_names.astype(str),
    )

    return dataframe.loc[:, ~dataframe.columns.duplicated(keep="first")]


def get_train_proportions(train_adata):
    obs = train_adata.obs.copy()
    proportions = obs.select_dtypes(include=[np.number]).copy()

    if proportions.shape[1] == 0:
        raise ValueError(
            "No numeric cell-type proportion columns were found in "
            "train_bulk.h5ad obs. Check that ground-truth proportions were "
            "exported into obs."
        )

    proportions.index = train_adata.obs_names.astype(str)
    return proportions


def process_train_and_test(train_adata, test_path):
    print("Reading training data")
    train_x = adata_to_df(train_adata)
    train_y = get_train_proportions(train_adata)
    train_y = train_y.loc[train_x.index, :]

    print("Reading test data")
    test_adata = anndata.read_h5ad(test_path)
    test_adata.var_names_make_unique()
    test_x = adata_to_df(test_adata)

    print("Using count data")
    print("Cutting variance")

    train_var = train_x.var(axis=0)
    test_var = test_x.var(axis=0)

    train_idx = int(train_x.shape[1] * VARIANCE_THRESHOLD)
    test_idx = int(test_x.shape[1] * VARIANCE_THRESHOLD)

    train_idx = min(train_idx, len(train_var) - 1)
    test_idx = min(test_idx, len(test_var) - 1)

    train_cutoff = train_var.sort_values(ascending=False).iloc[train_idx]
    test_cutoff = test_var.sort_values(ascending=False).iloc[test_idx]

    train_x = train_x.loc[:, train_var > train_cutoff]
    test_x = test_x.loc[:, test_var > test_cutoff]

    print("Finding intersected genes")
    genes = train_x.columns.intersection(test_x.columns)

    if len(genes) == 0:
        raise ValueError(f"No intersecting genes for test file: {test_path}")

    train_x = train_x.loc[:, genes]
    test_x = test_x.loc[:, genes]

    print("Intersected gene number:", len(genes))

    celltypes = list(train_y.columns.astype(str))
    samplenames = list(test_x.index.astype(str))

    print("Scaling")
    train_x = np.log1p(train_x)
    test_x = np.log1p(test_x)

    if SCALER == "mms":
        print("Using MinMaxScaler")
        scaler = MinMaxScaler()
    elif SCALER == "ss":
        print("Using StandardScaler")
        scaler = StandardScaler()
    else:
        raise ValueError("SCALER must be 'mms' or 'ss'")

    # Preserve the original TAPE processing behavior: samples are scaled
    # independently by fitting the scaler to each transposed matrix.
    train_x_scaled = scaler.fit_transform(train_x.T).T
    test_x_scaled = scaler.fit_transform(test_x.T).T

    return (
        train_x_scaled.astype(np.float32),
        train_y.values.astype(np.float32),
        test_x_scaled.astype(np.float32),
        list(genes.astype(str)),
        celltypes,
        samplenames,
    )


# =============================================================================
# 4) Model
# =============================================================================

class SimDataset(Dataset):
    def __init__(self, x, y):
        self.x = x
        self.y = y

    def __len__(self):
        return len(self.x)

    def __getitem__(self, index):
        x = torch.from_numpy(self.x[index]).float()
        y = torch.from_numpy(self.y[index]).float()
        return x, y


class AutoEncoder(nn.Module):
    def __init__(self, input_dim, output_dim):
        super().__init__()

        self.state = "train"
        self.inputdim = input_dim
        self.outputdim = output_dim

        self.encoder = nn.Sequential(
            nn.Dropout(),
            nn.Linear(self.inputdim, 512),
            nn.CELU(),
            nn.Dropout(),
            nn.Linear(512, 256),
            nn.CELU(),
            nn.Dropout(),
            nn.Linear(256, 128),
            nn.CELU(),
            nn.Dropout(),
            nn.Linear(128, 64),
            nn.CELU(),
            nn.Linear(64, output_dim),
        )

        self.decoder = nn.Sequential(
            nn.Linear(self.outputdim, 64, bias=False),
            nn.Linear(64, 128, bias=False),
            nn.Linear(128, 256, bias=False),
            nn.Linear(256, 512, bias=False),
            nn.Linear(512, self.inputdim, bias=False),
        )

    def encode(self, x):
        return self.encoder(x)

    @staticmethod
    def refraction(x):
        x_sum = torch.sum(x, dim=1, keepdim=True)
        x_sum = torch.clamp(x_sum, min=1e-8)
        return x / x_sum

    def sigmatrix(self):
        w0 = self.decoder[0].weight.T
        w1 = self.decoder[1].weight.T
        w2 = self.decoder[2].weight.T
        w3 = self.decoder[3].weight.T
        w4 = self.decoder[4].weight.T

        w01 = torch.mm(w0, w1)
        w02 = torch.mm(w01, w2)
        w03 = torch.mm(w02, w3)
        w04 = torch.mm(w03, w4)
        return F.relu(w04)

    def forward(self, x):
        sigmatrix = self.sigmatrix()
        z = self.encode(x)

        if self.state == "test":
            z = F.relu(z)
            z = self.refraction(z)

        x_recon = torch.mm(z, sigmatrix)
        return x_recon, z, sigmatrix


# =============================================================================
# 5) Training and adaptation
# =============================================================================

def train_model(train_x, train_y, batch_size=128, epochs=128):
    train_loader = DataLoader(
        SimDataset(train_x, train_y),
        batch_size=batch_size,
        shuffle=True,
    )

    model = AutoEncoder(train_x.shape[1], train_y.shape[1]).to(DEVICE)
    optimizer = Adam(model.parameters(), lr=1e-4)

    model.train()
    model.state = "train"

    prop_losses = []
    recon_losses = []

    print("Start training")

    for _ in tqdm(range(epochs), desc="training"):
        for data, label in train_loader:
            data = data.to(DEVICE)
            label = label.to(DEVICE)

            optimizer.zero_grad()
            x_recon, pred_prop, _ = model(data)

            prop_loss = F.l1_loss(pred_prop, label)
            recon_loss = F.l1_loss(x_recon, data)
            loss = prop_loss + recon_loss

            loss.backward()
            optimizer.step()

            prop_losses.append(prop_loss.detach().cpu().item())
            recon_losses.append(recon_loss.detach().cpu().item())

    print("Training done")
    print("Final proportion loss:", prop_losses[-1])
    print("Final reconstruction loss:", recon_losses[-1])
    return model


def adaptive_stage(model, data, step=300, max_iter=3):
    data = torch.from_numpy(data).float().to(DEVICE)

    model.eval()
    model.state = "test"

    with torch.no_grad():
        _, original_pred, original_sigm = model(data)

    original_pred = original_pred.detach()
    original_sigm = original_sigm.detach()

    decoder_parameters = [
        {
            "params": [
                parameter
                for name, parameter in model.named_parameters()
                if "decoder" in name
            ]
        }
    ]

    encoder_parameters = [
        {
            "params": [
                parameter
                for name, parameter in model.named_parameters()
                if "encoder" in name
            ]
        }
    ]

    optimizer_d = torch.optim.Adam(decoder_parameters, lr=1e-4)
    optimizer_e = torch.optim.Adam(encoder_parameters, lr=1e-4)

    model.state = "train"

    for _ in range(max_iter):
        model.train()

        for _ in range(step):
            reproducibility(seed=0)
            optimizer_d.zero_grad()

            x_recon, _, sigm = model(data)
            loss = F.l1_loss(x_recon, data) + F.l1_loss(sigm, original_sigm)
            loss.backward()
            optimizer_d.step()

        for _ in range(step):
            reproducibility(seed=0)
            optimizer_e.zero_grad()

            x_recon, pred, _ = model(data)
            loss = F.l1_loss(original_pred, pred) + F.l1_loss(x_recon, data)
            loss.backward()
            optimizer_e.step()

    model.eval()
    model.state = "test"

    with torch.no_grad():
        _, pred, sigm = model(data)

    return (
        pred.detach().cpu().numpy(),
        sigm.detach().cpu().numpy(),
    )


def predict_adaptive(
    model,
    test_x,
    genes,
    celltypes,
    samplenames,
    mode,
):
    """Run adaptive refinement and return proportions and signature matrices.

    Returns
    -------
    pred : DataFrame
        Samples by cell types.
    sigm : dict of DataFrame
        In overall mode a single entry "overall" holding one cell types by
        genes matrix. In per-sample mode one entry per cell type, each a
        samples by genes matrix, matching the layout of the reference
        implementation.
    """
    if mode == "overall":
        print("Adaptive prediction: overall mode")
        adapted_model = copy.deepcopy(model).to(DEVICE)

        try:
            pred, sigm_array = adaptive_stage(
                adapted_model,
                test_x,
                step=300,
                max_iter=3,
            )
        finally:
            del adapted_model

        sigm = {
            "overall": pd.DataFrame(
                sigm_array,
                index=celltypes,
                columns=genes,
            )
        }

    elif mode == "per_sample":
        print("Adaptive prediction: per-sample mode")
        pred = np.zeros(
            (test_x.shape[0], len(celltypes)),
            dtype=np.float32,
        )
        sigm_stack = np.zeros(
            (test_x.shape[0], len(celltypes), len(genes)),
            dtype=np.float32,
        )

        for index in tqdm(range(test_x.shape[0]), desc="adapting samples"):
            adapted_model = copy.deepcopy(model).to(DEVICE)
            x_i = test_x[index, :].reshape(1, -1)

            try:
                pred_i, sigm_i = adaptive_stage(
                    adapted_model,
                    x_i,
                    step=300,
                    max_iter=3,
                )
                pred[index, :] = pred_i[0, :]
                sigm_stack[index, :, :] = sigm_i
            finally:
                del adapted_model

            if torch.cuda.is_available():
                torch.cuda.empty_cache()

        sigm = {
            celltype: pd.DataFrame(
                sigm_stack[:, position, :],
                index=samplenames,
                columns=genes,
            )
            for position, celltype in enumerate(celltypes)
        }

    else:
        raise ValueError("mode must be 'overall' or 'per_sample'")

    return (
        pd.DataFrame(
            pred,
            columns=celltypes,
            index=samplenames,
        ),
        sigm,
    )


# =============================================================================
# 6) Resume and output helpers
# =============================================================================

def prediction_path(run_id, seed):
    return (
        OUT_PRED
        / RUN_MODE
        / f"seed_{seed}"
        / f"{run_id}_{RUN_MODE}_adapted_proportions.tsv"
    )


def model_path(run_id, seed):
    return OUT_MODEL / f"seed_{seed}" / f"{run_id}_model_state_dict.pt"


def signature_dir(run_id, seed):
    return OUT_SIGM / RUN_MODE / f"seed_{seed}" / run_id


def write_signatures(sigm, run_id, seed):
    """Write one TSV per key of the signature dictionary."""
    target = signature_dir(run_id, seed)
    target.mkdir(parents=True, exist_ok=True)

    written = []

    for name, frame in sigm.items():
        safe = str(name).replace("/", "_").replace(" ", "_")
        path = target / f"{run_id}_{RUN_MODE}_expression_{safe}.tsv"
        atomic_dataframe_to_csv(frame, path, sep="\t", index=True)
        written.append(path)

    return written


def prediction_is_complete(path, samplenames, celltypes):
    path = Path(path)

    if not path.exists() or path.stat().st_size == 0:
        return False

    try:
        prediction = pd.read_csv(path, sep="\t", index_col=0)
    except Exception as error:
        print(f"Existing prediction is unreadable and will be regenerated: {path}")
        print("Read error:", error)
        return False

    expected_index = [str(value) for value in samplenames]
    expected_columns = [str(value) for value in celltypes]

    if prediction.shape != (len(expected_index), len(expected_columns)):
        print(f"Existing prediction has the wrong shape and will be regenerated: {path}")
        return False

    if list(prediction.index.astype(str)) != expected_index:
        print(f"Existing prediction has different sample names and will be regenerated: {path}")
        return False

    if list(prediction.columns.astype(str)) != expected_columns:
        print(f"Existing prediction has different cell types and will be regenerated: {path}")
        return False

    values = prediction.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        print(f"Existing prediction contains non-finite values and will be regenerated: {path}")
        return False

    return True


def load_model_if_valid(path, input_dim, output_dim):
    path = Path(path)

    if not path.exists() or path.stat().st_size == 0:
        return None

    model = AutoEncoder(input_dim=input_dim, output_dim=output_dim).to(DEVICE)

    try:
        try:
            state_dict = torch.load(path, map_location=DEVICE, weights_only=True)
        except TypeError:
            state_dict = torch.load(path, map_location=DEVICE)

        model.load_state_dict(state_dict)
        print("Loaded existing model:", path)
        return model

    except Exception as error:
        print(f"Existing model could not be loaded and will be retrained: {path}")
        print("Load error:", error)
        del model
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        return None


def save_processed_data_if_missing(
    intermediate_dir,
    train_x,
    train_y,
    test_x,
    genes,
    celltypes,
    samplenames,
):
    intermediate_dir = Path(intermediate_dir)
    intermediate_dir.mkdir(parents=True, exist_ok=True)

    files = {
        "genes": intermediate_dir / "genes.tsv",
        "celltypes": intermediate_dir / "celltypes.tsv",
        "samplenames": intermediate_dir / "samplenames.tsv",
        "arrays": intermediate_dir / "processed_arrays.npz",
    }

    if OVERWRITE or not files["genes"].exists():
        atomic_series_to_csv(
            pd.Series(genes),
            files["genes"],
            sep="\t",
            index=False,
            header=False,
        )
    else:
        print("Keeping existing intermediate file:", files["genes"])

    if OVERWRITE or not files["celltypes"].exists():
        atomic_series_to_csv(
            pd.Series(celltypes),
            files["celltypes"],
            sep="\t",
            index=False,
            header=False,
        )
    else:
        print("Keeping existing intermediate file:", files["celltypes"])

    if OVERWRITE or not files["samplenames"].exists():
        atomic_series_to_csv(
            pd.Series(samplenames),
            files["samplenames"],
            sep="\t",
            index=False,
            header=False,
        )
    else:
        print("Keeping existing intermediate file:", files["samplenames"])

    if OVERWRITE or not files["arrays"].exists():
        atomic_save_npz(
            files["arrays"],
            train_x=train_x,
            train_y=train_y,
            test_x=test_x,
        )
    else:
        print("Keeping existing intermediate file:", files["arrays"])


def load_existing_summary():
    if OVERWRITE or not SUMMARY_FILE.exists() or SUMMARY_FILE.stat().st_size == 0:
        return []

    try:
        summary = pd.read_csv(SUMMARY_FILE, sep="\t")
        print("Loaded existing summary rows:", len(summary))
        return summary.to_dict("records")
    except Exception as error:
        print("Existing summary could not be read; starting a new in-memory summary.")
        print("Summary read error:", error)
        return []


def upsert_summary(summaries, record):
    key = (
        str(record["run_id"]),
        int(record["seed"]),
        str(record["adaptation_mode"]),
    )

    for index, existing in enumerate(summaries):
        try:
            existing_key = (
                str(existing["run_id"]),
                int(existing["seed"]),
                str(existing["adaptation_mode"]),
            )
        except (KeyError, TypeError, ValueError):
            continue

        if existing_key == key:
            summaries[index] = record
            return

    summaries.append(record)


def update_summary(summaries):
    summary = pd.DataFrame(summaries)

    if not summary.empty and {
        "run_id",
        "seed",
        "adaptation_mode",
    }.issubset(summary.columns):
        summary = summary.drop_duplicates(
            subset=["run_id", "seed", "adaptation_mode"],
            keep="last",
        )
        summary = summary.sort_values(
            by=["run_id", "seed", "adaptation_mode"],
            kind="stable",
        )

    atomic_dataframe_to_csv(
        summary,
        SUMMARY_FILE,
        sep="\t",
        index=False,
    )

    return SUMMARY_FILE


def summary_record(
    *,
    seed,
    test_path,
    run_id,
    pred_file,
    model_file,
    train_x,
    train_y,
    test_x,
    status,
    prediction_elapsed_seconds,
    seed_total_elapsed_seconds,
    error="",
):
    return {
        "seed": int(seed),
        "test_file": str(test_path),
        "run_id": str(run_id),
        "adaptation_mode": RUN_MODE,
        "prediction_file": str(pred_file),
        "model_file": str(model_file),
        "n_train_samples": int(train_x.shape[0]),
        "n_test_samples": int(test_x.shape[0]),
        "n_genes": int(train_x.shape[1]),
        "n_celltypes": int(train_y.shape[1]),
        "variance_threshold": VARIANCE_THRESHOLD,
        "scaler": SCALER,
        "batch_size": BATCH_SIZE,
        "epochs": EPOCHS,
        "adaptation_step": 300,
        "adaptation_max_iter": 3,
        "status": status,
        "prediction_elapsed_seconds": prediction_elapsed_seconds,
        "seed_total_elapsed_seconds": seed_total_elapsed_seconds,
        "error": error,
    }


# =============================================================================
# 7) Main dataset/seed loop
# =============================================================================

def run_one_test_file(train_adata, test_path, summaries):
    test_path = Path(test_path)
    run_id = test_path.stem

    print("\n" + "=" * 80)
    print("Processing:", test_path)
    print("=" * 80)

    (
        train_x,
        train_y,
        test_x,
        genes,
        celltypes,
        samplenames,
    ) = process_train_and_test(
        train_adata=train_adata,
        test_path=test_path,
    )

    print("Training shape:", train_x.shape)
    print("Test shape:", test_x.shape)
    print("Cell types:", celltypes)

    save_processed_data_if_missing(
        intermediate_dir=OUT_INTERMEDIATE / run_id,
        train_x=train_x,
        train_y=train_y,
        test_x=test_x,
        genes=genes,
        celltypes=celltypes,
        samplenames=samplenames,
    )

    for seed in SEEDS:
        pred_file = prediction_path(run_id, seed)
        model_file = model_path(run_id, seed)
        pred_file.parent.mkdir(parents=True, exist_ok=True)
        model_file.parent.mkdir(parents=True, exist_ok=True)

        if not OVERWRITE and pred_file.exists():
            if prediction_is_complete(
                pred_file,
                samplenames=samplenames,
                celltypes=celltypes,
            ):
                print(
                    f"SKIP | dataset={run_id} | seed={seed} | mode={RUN_MODE} | "
                    "valid prediction already exists"
                )
                status = "skipped_existing_prediction"
                error_message = ""
            else:
                # Never replace an existing prediction while OVERWRITE is False,
                # even when the existing file appears incomplete or incompatible.
                print(
                    f"PRESERVE | dataset={run_id} | seed={seed} | mode={RUN_MODE} | "
                    f"existing prediction is invalid but will not be overwritten: {pred_file}"
                )
                status = "invalid_existing_prediction_preserved"
                error_message = (
                    "Existing prediction failed validation and was preserved because "
                    "OVERWRITE=False. Move or delete it manually, or set OVERWRITE=True, "
                    "to regenerate it."
                )

            upsert_summary(
                summaries,
                summary_record(
                    seed=seed,
                    test_path=test_path,
                    run_id=run_id,
                    pred_file=pred_file,
                    model_file=model_file,
                    train_x=train_x,
                    train_y=train_y,
                    test_x=test_x,
                    status=status,
                    prediction_elapsed_seconds=0.0,
                    seed_total_elapsed_seconds=0.0,
                    error=error_message,
                ),
            )
            update_summary(summaries)
            continue

        print("\n" + "-" * 80)
        print(f"Dataset: {run_id} | seed: {seed} | mode: {RUN_MODE}")
        print("-" * 80)

        seed_start = time.perf_counter()
        model = None
        pred = None

        try:
            reproducibility(seed)

            if not OVERWRITE:
                model = load_model_if_valid(
                    model_file,
                    input_dim=train_x.shape[1],
                    output_dim=train_y.shape[1],
                )

            if model is None:
                model = train_model(
                    train_x=train_x,
                    train_y=train_y,
                    batch_size=BATCH_SIZE,
                    epochs=EPOCHS,
                )

                atomic_save_model(model.state_dict(), model_file)
                print("Saved model:", model_file)

            mode_start = time.perf_counter()
            print(
                f"Adaptive prediction | dataset={run_id} | "
                f"seed={seed} | mode={RUN_MODE}"
            )

            pred, sigm = predict_adaptive(
                model=model,
                test_x=test_x,
                genes=genes,
                celltypes=celltypes,
                samplenames=samplenames,
                mode=RUN_MODE,
            )

            atomic_dataframe_to_csv(
                pred,
                pred_file,
                sep="\t",
                index=True,
            )
            print("Saved adapted proportions:", pred_file)

            written = write_signatures(sigm, run_id, seed)
            print(
                f"Saved cell-type expression: {len(written)} file(s) in "
                f"{signature_dir(run_id, seed)}"
            )

            del sigm

            if not prediction_is_complete(
                pred_file,
                samplenames=samplenames,
                celltypes=celltypes,
            ):
                raise RuntimeError(
                    f"Prediction validation failed after writing: {pred_file}"
                )

            upsert_summary(
                summaries,
                summary_record(
                    seed=seed,
                    test_path=test_path,
                    run_id=run_id,
                    pred_file=pred_file,
                    model_file=model_file,
                    train_x=train_x,
                    train_y=train_y,
                    test_x=test_x,
                    status="complete",
                    prediction_elapsed_seconds=(
                        time.perf_counter() - mode_start
                    ),
                    seed_total_elapsed_seconds=(
                        time.perf_counter() - seed_start
                    ),
                ),
            )
            update_summary(summaries)

        except Exception as error:
            print(
                f"FAILED | dataset={run_id} | seed={seed} | "
                f"mode={RUN_MODE} | {error}",
                flush=True,
            )
            traceback.print_exc()

            upsert_summary(
                summaries,
                summary_record(
                    seed=seed,
                    test_path=test_path,
                    run_id=run_id,
                    pred_file=pred_file,
                    model_file=model_file,
                    train_x=train_x,
                    train_y=train_y,
                    test_x=test_x,
                    status="failed",
                    prediction_elapsed_seconds=np.nan,
                    seed_total_elapsed_seconds=(
                        time.perf_counter() - seed_start
                    ),
                    error=str(error),
                ),
            )
            update_summary(summaries)

            if not CONTINUE_ON_ERROR:
                raise

        finally:
            if pred is not None:
                del pred
            if model is not None:
                del model
            if torch.cuda.is_available():
                torch.cuda.empty_cache()

    return summaries


def main():
    print("Device:", DEVICE)
    print("Run mode:", RUN_MODE)
    print("Overwrite:", OVERWRITE)

    if not TRAIN_PATH.exists():
        raise FileNotFoundError(f"Training file not found: {TRAIN_PATH}")

    if not TEST_DIR.exists():
        raise FileNotFoundError(f"Test directory not found: {TEST_DIR}")

    test_files = sorted(TEST_DIR.glob("*.h5ad"))
    if len(test_files) != 10:
        raise ValueError(f"Expected 10 pseudobulk files, found {len(test_files)}")

    if not test_files:
        raise FileNotFoundError(f"No test .h5ad files found in: {TEST_DIR}")

    task_id = os.environ.get("SLURM_ARRAY_TASK_ID")

    if task_id is None and len(sys.argv) > 1:
        task_id = sys.argv[1]

    if task_id is not None:
        task_id = int(task_id)

        if task_id < 0 or task_id >= len(test_files):
            raise IndexError(
                f"Array index {task_id} is out of range for "
                f"{len(test_files)} test files"
            )

        test_files = [test_files[task_id]]
        print(f"Array task {task_id}: {test_files[0].name}")
    else:
        print("No array index set, processing all test files sequentially")

    print("Training file:", TRAIN_PATH)
    print("Number of test files to process:", len(test_files))
    print("Seeds:", SEEDS)
    print("Output root:", OUTPUT_ROOT)
    print("Prediction directory:", OUT_PRED / RUN_MODE)
    print("Expression directory:", OUT_SIGM / RUN_MODE)
    print("Model directory:", OUT_MODEL)
    print("Intermediate directory:", OUT_INTERMEDIATE)
    print("Summary:", SUMMARY_FILE)

    if not OVERWRITE:
        test_files = [p for p in test_files
                      if not all(prediction_path(p.stem, seed).exists() for seed in SEEDS)]
    if not test_files:
        print("All selected seed predictions already exist; nothing to run.")
        return

    train_adata = anndata.read_h5ad(TRAIN_PATH)
    train_adata.var_names_make_unique()

    summaries = load_existing_summary()

    for test_path in test_files:
        run_one_test_file(
            train_adata=train_adata,
            test_path=test_path,
            summaries=summaries,
        )

    summary_file = update_summary(summaries)

    print("\nFinished all test files and seeds.")
    print("Predictions saved in:", OUT_PRED / RUN_MODE)
    print("Intermediate files saved in:", OUT_INTERMEDIATE)
    print("Expression saved in:", OUT_SIGM / RUN_MODE)
    print("Models saved in:", OUT_MODEL)
    print("Summary saved in:", summary_file)


if __name__ == "__main__":
    main()
