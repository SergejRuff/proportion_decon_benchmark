import os
import copy
import random
import warnings
import time
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.optim import Adam
from torch.utils.data import Dataset, DataLoader

from sklearn.preprocessing import MinMaxScaler, StandardScaler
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

RUN_MODE = "per_sample"

OUTPUT_ROOT = Path(
    "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/"
    "bulk_deconvolution/output/tape_cov_10seeds"
)

# Predictions are already separated by adaptation_mode later in the script.
OUT_PRED = OUTPUT_ROOT / "predictions"

# These outputs must be separated because both jobs write them independently.
OUT_MODEL = OUTPUT_ROOT / "models" / RUN_MODE
OUT_INTERMEDIATE = OUTPUT_ROOT / "intermediate" / RUN_MODE
OUT_LOG = OUTPUT_ROOT / "logs" / RUN_MODE

for directory in [
    OUTPUT_ROOT,
    OUT_PRED,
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

ADAPTATION_MODES = (RUN_MODE,)

DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
warnings.filterwarnings("ignore")


# =============================================================================
# 2) Data utilities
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
        columns=adata.var_names.astype(str)
    )

    df = df.loc[:, ~df.columns.duplicated(keep="first")]
    return df


def get_train_proportions(train_adata):
    obs = train_adata.obs.copy()

    # Your obs should contain:
    # sample + numeric cell-type proportion columns
    y = obs.select_dtypes(include=[np.number]).copy()

    if y.shape[1] == 0:
        raise ValueError(
            "No numeric cell-type proportion columns found in train_bulk.h5ad obs. "
            "Check that ground_truth_proportions were exported into obs."
        )

    y.index = train_adata.obs_names.astype(str)
    return y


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

    # -------------------------------------------------------------------------
    # Variance filtering
    # Same logic as original TAPE ProcessInputData:
    # filter train and test separately, then intersect genes.
    # -------------------------------------------------------------------------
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

    celltypes = list(train_y.columns)
    samplenames = list(test_x.index)

    # -------------------------------------------------------------------------
    # log1p + scaling
    # -------------------------------------------------------------------------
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

    train_x_scaled = scaler.fit_transform(train_x.T).T
    test_x_scaled = scaler.fit_transform(test_x.T).T

    return (
        train_x_scaled.astype(np.float32),
        train_y.values.astype(np.float32),
        test_x_scaled.astype(np.float32),
        list(genes),
        celltypes,
        samplenames,
    )


# =============================================================================
# 3) Model
# =============================================================================

class SimDataset(Dataset):
    def __init__(self, X, Y):
        self.X = X
        self.Y = Y

    def __len__(self):
        return len(self.X)

    def __getitem__(self, index):
        x = torch.from_numpy(self.X[index]).float()
        y = torch.from_numpy(self.Y[index]).float()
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

    def refraction(self, x):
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
# 4) Training and adaptation
# =============================================================================

def train_model(train_x, train_y, batch_size=128, epochs=128):
    train_loader = DataLoader(
        SimDataset(train_x, train_y),
        batch_size=batch_size,
        shuffle=True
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


def adaptive_stage_proportions_only(model, data, step=300, max_iter=3):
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
                p for n, p in model.named_parameters()
                if "decoder" in n
            ]
        }
    ]

    encoder_parameters = [
        {
            "params": [
                p for n, p in model.named_parameters()
                if "encoder" in n
            ]
        }
    ]

    optimizerD = torch.optim.Adam(decoder_parameters, lr=1e-4)
    optimizerE = torch.optim.Adam(encoder_parameters, lr=1e-4)

    model.state = "train"

    for _ in range(max_iter):
        model.train()

        # Adapt decoder while keeping it close to original signature behavior
        for _ in range(step):
            reproducibility(seed=0)
            optimizerD.zero_grad()

            x_recon, _, sigm = model(data)

            loss = (
                F.l1_loss(x_recon, data) +
                F.l1_loss(sigm, original_sigm)
            )

            loss.backward()
            optimizerD.step()

        # Adapt encoder while keeping predictions close to original prediction
        for _ in range(step):
            reproducibility(seed=0)
            optimizerE.zero_grad()

            x_recon, pred, _ = model(data)

            loss = (
                F.l1_loss(original_pred, pred) +
                F.l1_loss(x_recon, data)
            )

            loss.backward()
            optimizerE.step()

    model.eval()
    model.state = "test"

    with torch.no_grad():
        _, pred, _ = model(data)

    return pred.detach().cpu().numpy()


def predict_adaptive_proportions_only(
    model,
    test_x,
    celltypes,
    samplenames,
    mode="overall",
):
    if mode == "overall":
        print("Adaptive prediction: overall mode")

        adapted_model = copy.deepcopy(model).to(DEVICE)

        pred = adaptive_stage_proportions_only(
            adapted_model,
            test_x,
            step=300,
            max_iter=3
        )

    elif mode == "per_sample":
        print("Adaptive prediction: per-sample mode")

        pred = np.zeros(
            (test_x.shape[0], len(celltypes)),
            dtype=np.float32
        )

        for i in tqdm(range(test_x.shape[0]), desc="adapting samples"):
            adapted_model = copy.deepcopy(model).to(DEVICE)

            x_i = test_x[i, :].reshape(1, -1)

            pred_i = adaptive_stage_proportions_only(
                adapted_model,
                x_i,
                step=300,
                max_iter=3
            )

            pred[i, :] = pred_i[0, :]

    else:
        raise ValueError("mode must be 'overall' or 'per_sample'")

    pred = pd.DataFrame(
        pred,
        columns=celltypes,
        index=samplenames
    )

    return pred


# =============================================================================
# 5) Main loop
# =============================================================================

def save_processed_data(
    intermediate_dir,
    train_x,
    train_y,
    test_x,
    genes,
    celltypes,
    samplenames,
):
    """Save preprocessing output once per test dataset."""
    intermediate_dir.mkdir(parents=True, exist_ok=True)

    pd.Series(genes).to_csv(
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

    pd.Series(samplenames).to_csv(
        intermediate_dir / "samplenames.tsv",
        sep="\t",
        index=False,
        header=False,
    )

    np.savez_compressed(
        intermediate_dir / "processed_arrays.npz",
        train_x=train_x,
        train_y=train_y,
        test_x=test_x,
    )


def update_summary(summaries):
    """Write completed runs immediately so progress survives interruptions."""
    summary_file = OUT_LOG / "run_summary.tsv"
    pd.DataFrame(summaries).to_csv(summary_file, sep="\t", index=False)
    return summary_file


def run_one_test_file(train_adata, test_path, summaries):
    test_path = Path(test_path)
    run_id = test_path.stem

    print("\n" + "=" * 80)
    print("Processing:", test_path)
    print("=" * 80)

    intermediate_dir = OUT_INTERMEDIATE / run_id

    # Preprocessing is deterministic and independent of training seed, so it is
    # performed only once for each target dataset.
    train_x, train_y, test_x, genes, celltypes, samplenames = process_train_and_test(
        train_adata=train_adata,
        test_path=test_path,
    )

    print("Training shape:", train_x.shape)
    print("Test shape:", test_x.shape)
    print("Cell types:", celltypes)

    save_processed_data(
        intermediate_dir=intermediate_dir,
        train_x=train_x,
        train_y=train_y,
        test_x=test_x,
        genes=genes,
        celltypes=celltypes,
        samplenames=samplenames,
    )

    for seed in SEEDS:
        print("\n" + "-" * 80)
        print(f"Dataset: {run_id} | seed: {seed}")
        print("-" * 80)

        seed_start = time.perf_counter()
        reproducibility(seed)

        model = train_model(
            train_x=train_x,
            train_y=train_y,
            batch_size=BATCH_SIZE,
            epochs=EPOCHS,
        )

        model_dir = OUT_MODEL / f"seed_{seed}"
        model_dir.mkdir(parents=True, exist_ok=True)

        model_file = model_dir / f"{run_id}_model_state_dict.pt"
        torch.save(model.state_dict(), model_file)
        print("Saved model:", model_file)

        # Both modes start from the exact same trained model. The prediction
        # function deep-copies it, and per-sample mode creates a fresh copy for
        # every target sample, matching TAPE's model reload behavior.
        for adaptation_mode in ADAPTATION_MODES:
            mode_start = time.perf_counter()

            print(
                f"Adaptive prediction | dataset={run_id} | "
                f"seed={seed} | mode={adaptation_mode}"
            )

            pred = predict_adaptive_proportions_only(
                model=model,
                test_x=test_x,
                celltypes=celltypes,
                samplenames=samplenames,
                mode=adaptation_mode,
            )

            prediction_dir = (
                OUT_PRED / adaptation_mode / f"seed_{seed}"
            )
            prediction_dir.mkdir(parents=True, exist_ok=True)

            pred_file = (
                prediction_dir /
                f"{run_id}_{adaptation_mode}_adapted_proportions.tsv"
            )
            pred.to_csv(pred_file, sep="\t")
            print("Saved adapted proportions:", pred_file)

            summaries.append(
                {
                    "seed": seed,
                    "test_file": str(test_path),
                    "run_id": run_id,
                    "adaptation_mode": adaptation_mode,
                    "prediction_file": str(pred_file),
                    "model_file": str(model_file),
                    "n_train_samples": train_x.shape[0],
                    "n_test_samples": test_x.shape[0],
                    "n_genes": train_x.shape[1],
                    "n_celltypes": train_y.shape[1],
                    "variance_threshold": VARIANCE_THRESHOLD,
                    "scaler": SCALER,
                    "batch_size": BATCH_SIZE,
                    "epochs": EPOCHS,
                    "adaptation_step": 300,
                    "adaptation_max_iter": 3,
                    "prediction_elapsed_seconds": (
                        time.perf_counter() - mode_start
                    ),
                    "seed_total_elapsed_seconds": (
                        time.perf_counter() - seed_start
                    ),
                }
            )

            update_summary(summaries)

            del pred
            if torch.cuda.is_available():
                torch.cuda.empty_cache()

        del model
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

    return summaries


def main():
    print("Device:", DEVICE)

    if not TRAIN_PATH.exists():
        raise FileNotFoundError(f"Training file not found: {TRAIN_PATH}")

    if not TEST_DIR.exists():
        raise FileNotFoundError(f"Test directory not found: {TEST_DIR}")

    test_files = sorted(TEST_DIR.glob("*.h5ad"))

    if len(test_files) == 0:
        raise FileNotFoundError(f"No test .h5ad files found in: {TEST_DIR}")

    print("Training file:", TRAIN_PATH)
    print("Number of test files:", len(test_files))
    print("Seeds:", SEEDS)
    print("Adaptation modes:", ADAPTATION_MODES)
    print("Output root:", OUTPUT_ROOT)

    train_adata = anndata.read_h5ad(TRAIN_PATH)
    train_adata.var_names_make_unique()

    summaries = []

    for test_path in test_files:
        run_one_test_file(
            train_adata=train_adata,
            test_path=test_path,
            summaries=summaries,
        )

    summary_file = update_summary(summaries)

    print("\nFinished all test files, seeds, and adaptation modes.")
    print("Predictions saved in:", OUT_PRED)
    print("Intermediate files saved in:", OUT_INTERMEDIATE)
    print("Models saved in:", OUT_MODEL)
    print("Summary saved in:", summary_file)


if __name__ == "__main__":
    main()
