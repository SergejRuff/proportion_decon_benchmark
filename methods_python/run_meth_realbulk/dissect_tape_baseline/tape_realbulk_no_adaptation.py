"""Train TAPE and run its overall, non-adaptive real-bulk prediction path.

This is the no-adaptation baseline for ``tape_realbulk.py``. It deliberately
keeps the same input files, array-task-to-test-file mapping, preprocessing,
random seed, batch size, and epoch count as the supplied adaptive real-data
run. Given those preprocessed arrays, training uses TAPE's model and optimizer,
and all test samples are predicted together exactly as TAPE's
``predict(..., mode="overall", adaptive=False)`` branch does.
"""

import os
import random
import sys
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
# 0) Paths -- identical inputs and run root to the adaptive implementation
# =============================================================================

DATA_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/data/data_derived/real_bulk/h5ad_files"
)

TRAIN_PATH = DATA_ROOT / "train_data" / "pbmc_healthy_pb.h5ad"
TEST_DIR = DATA_ROOT / "test_data"

RUN_LABEL = "realdata"

OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output"
)

RUN_NAME = "tape_realdata_results"

OUT_RUN = OUTPUT_ROOT / RUN_NAME
OUT_PRED = OUT_RUN / "predictions" / "no_adaptation"
OUT_MODEL = OUT_RUN / "models" / "no_adaptation"
OUT_INTERMEDIATE = OUT_RUN / "intermediate" / "no_adaptation"
OUT_LOG = OUT_RUN / "logs" / "no_adaptation"


def create_output_directories():
    for directory in [OUT_RUN, OUT_PRED, OUT_MODEL, OUT_INTERMEDIATE, OUT_LOG]:
        directory.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1) Settings -- identical to the adaptive implementation
# =============================================================================

VARIANCE_THRESHOLD = 0.98
SCALER = "mms"
BATCH_SIZE = 128
EPOCHS = 128
SEED = 1

# Default: keep existing output files. Override with OVERWRITE=TRUE.
OVERWRITE = os.environ.get("OVERWRITE", "FALSE").strip().upper() == "TRUE"


def write_table(frame, path, **kwargs):
    """Preserve existing tables, including partially completed runs."""
    if Path(path).exists() and not OVERWRITE:
        return
    frame.to_csv(path, **kwargs)

# This microarray dataset is already on a log/intensity scale, so applying
# log1p again would compress its dynamic range.
LOG_SCALE_DATASETS = {"GSE65133"}

DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
warnings.filterwarnings("ignore")


# =============================================================================
# 2) Data utilities -- identical to the adaptive implementation
# =============================================================================

def reproducibility(seed=1):
    torch.manual_seed(seed)
    random.seed(seed)
    np.random.seed(seed)

    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
        torch.backends.cudnn.deterministic = True


def adata_to_df(adata):
    x = adata.X

    if sp.issparse(x):
        x = x.toarray()

    df = pd.DataFrame(
        x,
        index=adata.obs_names.astype(str),
        columns=adata.var_names.astype(str),
    )

    return df.loc[:, ~df.columns.duplicated(keep="first")]


def get_train_proportions(train_adata):
    obs = train_adata.obs.copy()
    y = obs.select_dtypes(include=[np.number]).copy()

    if y.shape[1] == 0:
        raise ValueError(
            "No numeric cell-type proportion columns found in the training "
            "h5ad obs. Check that ground_truth_proportions were exported "
            "into obs."
        )

    y.index = train_adata.obs_names.astype(str)
    return y


def get_test_truth(test_adata):
    """Return numeric cytometry truth columns for saving, never for fitting."""
    y = test_adata.obs.select_dtypes(include=[np.number]).copy()

    if y.shape[1] == 0:
        return None

    y.index = test_adata.obs_names.astype(str)
    return y


def process_train_and_test(train_adata, test_path, run_id):
    print("Reading training data", flush=True)
    train_x = adata_to_df(train_adata)
    train_y = get_train_proportions(train_adata)
    train_y = train_y.loc[train_x.index, :]

    print("Reading test data", flush=True)
    test_adata = anndata.read_h5ad(test_path)
    test_adata.var_names_make_unique()
    test_x = adata_to_df(test_adata)
    test_truth = get_test_truth(test_adata)

    print("Cutting variance", flush=True)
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

    print("Finding intersected genes", flush=True)
    genes = train_x.columns.intersection(test_x.columns)

    if len(genes) == 0:
        raise ValueError(f"No intersecting genes for test file: {test_path}")

    train_x = train_x.loc[:, genes]
    test_x = test_x.loc[:, genes]

    print("Intersected gene number:", len(genes), flush=True)

    celltypes = list(train_y.columns)
    samplenames = list(test_x.index)

    print("Scaling", flush=True)
    train_x = np.log1p(train_x)

    if run_id in LOG_SCALE_DATASETS:
        print(f"{run_id} is already log-scale: skipping log1p on test", flush=True)
    else:
        test_x = np.log1p(test_x)

    if SCALER == "mms":
        print("Using MinMaxScaler", flush=True)
        scaler = MinMaxScaler()
    elif SCALER == "ss":
        print("Using StandardScaler", flush=True)
        scaler = StandardScaler()
    else:
        raise ValueError("SCALER must be 'mms' or 'ss'")

    # Preserve the original TAPE preprocessing: each matrix gets its own fit.
    train_x_scaled = scaler.fit_transform(train_x.T).T
    test_x_scaled = scaler.fit_transform(test_x.T).T

    return (
        train_x_scaled.astype(np.float32),
        train_y.values.astype(np.float32),
        test_x_scaled.astype(np.float32),
        list(genes),
        celltypes,
        samplenames,
        test_truth,
    )


# =============================================================================
# 3) Model -- identical to the attached original TAPE AutoEncoder
# =============================================================================

class SimDataset(Dataset):
    def __init__(self, x, y):
        self.x = x
        self.y = y

    def __len__(self):
        return len(self.x)

    def __getitem__(self, index):
        # Match TAPE's simdatset: tensors are placed on the selected device
        # when the dataset item is read.
        x = torch.from_numpy(self.x[index]).float().to(DEVICE)
        y = torch.from_numpy(self.y[index]).float().to(DEVICE)
        return x, y


class AutoEncoder(nn.Module):
    def __init__(self, input_dim, output_dim):
        super().__init__()

        self.name = "ae"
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

    def decode(self, z):
        return self.decoder(z)

    def refraction(self, x):
        x_sum = torch.sum(x, dim=1, keepdim=True)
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

        if self.state == "train":
            pass
        elif self.state == "test":
            z = F.relu(z)
            z = self.refraction(z)

        x_recon = torch.mm(z, sigmatrix)
        return x_recon, z, sigmatrix


# =============================================================================
# 4) Training and direct baseline inference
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

    print("Start training", flush=True)

    for _ in tqdm(range(epochs), desc="training"):
        for data, label in train_loader:
            optimizer.zero_grad()
            x_recon, pred_prop, _ = model(data)

            prop_loss = F.l1_loss(pred_prop, label)
            recon_loss = F.l1_loss(x_recon, data)
            loss = prop_loss + recon_loss

            loss.backward()
            optimizer.step()

            prop_losses.append(prop_loss.detach().cpu().item())
            recon_losses.append(recon_loss.detach().cpu().item())

    print("Training done", flush=True)
    print("Final proportion loss:", prop_losses[-1], flush=True)
    print("Final reconstruction loss:", recon_losses[-1], flush=True)

    return model


def predict_without_adaptation(
    test_x,
    genename,
    celltypes,
    samplename,
    model,
    adaptive=False,
    mode="overall",
):
    """Mirror TAPE ``predict(..., mode='overall', adaptive=False)``.

    ``genename`` and ``mode`` are accepted to preserve the TAPE call shape.
    As in TAPE, neither changes the non-adaptive prediction calculation.
    """
    del genename, mode

    if adaptive is not False:
        raise ValueError("This baseline runner only supports adaptive=False")

    print("Predict cell fractions without adaptive training", flush=True)
    model.eval()
    model.state = "test"
    data = torch.from_numpy(test_x).float().to(DEVICE)
    _, pred, _ = model(data)
    pred = pred.cpu().detach().numpy()
    pred = pd.DataFrame(
        pred,
        columns=celltypes,
        index=samplename,
    )
    print("Prediction is done", flush=True)
    return pred


# =============================================================================
# 5) Main loop
# =============================================================================

def run_one_test_file(train_adata, test_path):
    test_path = Path(test_path)
    run_id = test_path.stem

    pred_file = OUT_PRED / f"{run_id}_{RUN_LABEL}_overall_no_adaptation_proportions.tsv"
    if pred_file.exists() and not OVERWRITE:
        print(f"Skipping {run_id}: prediction exists: {pred_file}", flush=True)
        return {
            "run_label": RUN_LABEL, "test_file": str(test_path),
            "run_id": run_id, "prediction_file": str(pred_file),
            "status": "skipped",
        }


    print("\n" + "=" * 80, flush=True)
    print("Processing:", test_path, flush=True)
    print("=" * 80, flush=True)

    intermediate_dir = OUT_INTERMEDIATE / run_id
    intermediate_dir.mkdir(parents=True, exist_ok=True)

    (
        train_x,
        train_y,
        test_x,
        genes,
        celltypes,
        samplenames,
        test_truth,
    ) = process_train_and_test(
        train_adata=train_adata,
        test_path=test_path,
        run_id=run_id,
    )

    print("Training shape:", train_x.shape, flush=True)
    print("Test shape:", test_x.shape, flush=True)
    print("Reference cell types:", celltypes, flush=True)

    if test_truth is not None:
        print("Cytometry truth columns:", list(test_truth.columns), flush=True)
        missing = [c for c in test_truth.columns if c not in celltypes]
        extra = [c for c in celltypes if c not in test_truth.columns]

        if missing:
            print(
                "WARNING: truth cell types absent from reference:",
                missing,
                flush=True,
            )
        if extra:
            print(
                "NOTE: reference cell types absent from truth:",
                extra,
                flush=True,
            )

        write_table(test_truth, intermediate_dir / "cytometry_truth.tsv", sep="\t")
    else:
        print("No numeric truth columns found in test .obs", flush=True)

    write_table(pd.Series(genes),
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
    write_table(pd.Series(samplenames),
        intermediate_dir / "samplenames.tsv",
        sep="\t",
        index=False,
        header=False,
    )
    if OVERWRITE or not (intermediate_dir / "processed_arrays.npz").exists():
        np.savez_compressed(
            intermediate_dir / "processed_arrays.npz",
            train_x=train_x,
            train_y=train_y,
            test_x=test_x,
        )

    reproducibility(SEED)

    model = train_model(
        train_x=train_x,
        train_y=train_y,
        batch_size=BATCH_SIZE,
        epochs=EPOCHS,
    )

    model_file = OUT_MODEL / f"{run_id}_{RUN_LABEL}_model_state_dict.pt"
    if OVERWRITE or not model_file.exists():
        torch.save(model.state_dict(), model_file)

    pred_file = (
        OUT_PRED
        / f"{run_id}_{RUN_LABEL}_overall_no_adaptation_proportions.tsv"
    )

    if pred_file.exists() and not OVERWRITE:
        print(f"Skipping {run_id}, prediction exists: {pred_file}", flush=True)
        status = "skipped"
    else:
        pred = predict_without_adaptation(
            test_x=test_x,
            genename=genes,
            celltypes=celltypes,
            samplename=samplenames,
            model=model,
            adaptive=False,
            mode="overall",
        )
        write_table(pred, pred_file, sep="\t")
        print("Saved baseline proportions:", pred_file, flush=True)
        status = "complete"

    return {
        "run_label": RUN_LABEL,
        "train_file": str(TRAIN_PATH),
        "test_file": str(test_path),
        "run_id": run_id,
        "prediction_file": str(pred_file),
        "model_file": str(model_file),
        "n_train_samples": train_x.shape[0],
        "n_test_samples": test_x.shape[0],
        "n_genes": train_x.shape[1],
        "n_celltypes": train_y.shape[1],
        "has_truth": test_truth is not None,
        "inference_mode": "overall_no_adaptation",
        "adaptation": False,
        "status": status,
    }


def main():
    print("Overwrite existing:", OVERWRITE, flush=True)
    print("Run label:", RUN_LABEL, flush=True)
    print("Device:", DEVICE, flush=True)
    print("Inference mode: overall, no adaptation", flush=True)

    create_output_directories()

    if not TRAIN_PATH.exists():
        raise FileNotFoundError(f"Training file not found: {TRAIN_PATH}")

    if not TEST_DIR.exists():
        raise FileNotFoundError(f"Test directory not found: {TEST_DIR}")

    test_files = sorted(TEST_DIR.glob("*.h5ad"))
    if len(test_files) != 8:
        raise ValueError(f"Expected 8 real-bulk .h5ad files in {TEST_DIR}, found {len(test_files)}")

    if len(test_files) == 0:
        raise FileNotFoundError(f"No test .h5ad files found in: {TEST_DIR}")

    task_id = os.environ.get("SLURM_ARRAY_TASK_ID")

    if task_id is None and len(sys.argv) > 1:
        task_id = sys.argv[1]

    if task_id is not None:
        task_id = int(task_id)

        if task_id < 0 or task_id >= len(test_files):
            raise IndexError(
                f"Array index {task_id} out of range for "
                f"{len(test_files)} test files"
            )

        test_files = [test_files[task_id]]
        shard = f"_task{task_id}"
        print(f"Array task {task_id}: {test_files[0].name}", flush=True)
    else:
        shard = ""
        print(
            "No array index set, processing all test files sequentially",
            flush=True,
        )

    print("Training file:", TRAIN_PATH, flush=True)
    print("Number of test files to process:", len(test_files), flush=True)

    train_adata = anndata.read_h5ad(TRAIN_PATH)
    train_adata.var_names_make_unique()

    summaries = [
        run_one_test_file(train_adata, test_path) for test_path in test_files
    ]

    summary_df = pd.DataFrame(summaries)
    summary_file = OUT_LOG / f"run_summary{shard}.tsv"
    write_table(summary_df, summary_file, sep="\t", index=False)

    print("\nFinished.", flush=True)
    print("Predictions saved in:", OUT_PRED, flush=True)
    print("Intermediate files saved in:", OUT_INTERMEDIATE, flush=True)
    print("Models saved in:", OUT_MODEL, flush=True)
    print("Summary saved in:", summary_file, flush=True)


if __name__ == "__main__":
    main()
