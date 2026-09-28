import sys
import copy
import random
import warnings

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

from bench_helpers import read_task, require_files, method_dir, write_summary


MODES = ("overall", "high_resolution")

VARIANCE_THRESHOLD = 0.98
SCALER = "mms"
BATCH_SIZE = 128
EPOCHS = 128
SEED = 1
ADAPT_STEPS = 300
ADAPT_ITER = 3
OVERWRITE = False

DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
warnings.filterwarnings("ignore")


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
    y = train_adata.obs.select_dtypes(include=[np.number]).copy()

    if y.shape[1] == 0:
        raise ValueError(
            "No numeric cell-type proportion columns found in the training obs."
        )

    y.index = train_adata.obs_names.astype(str)
    return y


def process_train_and_test(train_adata, test_path):
    train_x = adata_to_df(train_adata)
    train_y = get_train_proportions(train_adata).loc[train_x.index, :]

    test_adata = anndata.read_h5ad(test_path)
    test_adata.var_names_make_unique()
    test_x = adata_to_df(test_adata)

    train_var = train_x.var(axis=0)
    test_var = test_x.var(axis=0)

    train_idx = min(int(train_x.shape[1] * VARIANCE_THRESHOLD), len(train_var) - 1)
    test_idx = min(int(test_x.shape[1] * VARIANCE_THRESHOLD), len(test_var) - 1)

    train_cutoff = train_var.sort_values(ascending=False).iloc[train_idx]
    test_cutoff = test_var.sort_values(ascending=False).iloc[test_idx]

    train_x = train_x.loc[:, train_var > train_cutoff]
    test_x = test_x.loc[:, test_var > test_cutoff]

    genes = train_x.columns.intersection(test_x.columns)
    if len(genes) == 0:
        raise ValueError(f"No intersecting genes for test file: {test_path}")

    train_x = train_x.loc[:, genes]
    test_x = test_x.loc[:, genes]

    print("Intersected gene number:", len(genes), flush=True)

    train_x = np.log1p(train_x)
    test_x = np.log1p(test_x)

    if SCALER == "mms":
        scaler = MinMaxScaler()
    elif SCALER == "ss":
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
        list(train_y.columns),
        list(test_x.index),
    )


class SimDataset(Dataset):
    def __init__(self, X, Y):
        self.X = X
        self.Y = Y

    def __len__(self):
        return len(self.X)

    def __getitem__(self, index):
        return torch.from_numpy(self.X[index]).float(), torch.from_numpy(self.Y[index]).float()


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
        x_sum = torch.clamp(torch.sum(x, dim=1, keepdim=True), min=1e-8)
        return x / x_sum

    def sigmatrix(self):
        w = self.decoder[0].weight.T
        for layer in self.decoder[1:]:
            w = torch.mm(w, layer.weight.T)
        return F.relu(w)

    def forward(self, x):
        sigmatrix = self.sigmatrix()
        z = self.encode(x)

        if self.state == "test":
            z = self.refraction(F.relu(z))

        return torch.mm(z, sigmatrix), z, sigmatrix


def train_model(train_x, train_y, batch_size=128, epochs=128):
    train_loader = DataLoader(SimDataset(train_x, train_y), batch_size=batch_size, shuffle=True)

    model = AutoEncoder(train_x.shape[1], train_y.shape[1]).to(DEVICE)
    optimizer = Adam(model.parameters(), lr=1e-4)

    model.train()
    model.state = "train"

    prop_loss = recon_loss = None

    for _ in tqdm(range(epochs), desc="training"):
        for data, label in train_loader:
            data = data.to(DEVICE)
            label = label.to(DEVICE)

            optimizer.zero_grad()

            x_recon, pred_prop, _ = model(data)

            prop_loss = F.l1_loss(pred_prop, label)
            recon_loss = F.l1_loss(x_recon, data)

            (prop_loss + recon_loss).backward()
            optimizer.step()

    print("Final proportion loss:", prop_loss.item(), flush=True)
    print("Final reconstruction loss:", recon_loss.item(), flush=True)

    return model


def adaptive_stage_proportions_only(model, data, step=300, max_iter=3):
    data = torch.from_numpy(data).float().to(DEVICE)

    model.eval()
    model.state = "test"

    with torch.no_grad():
        _, original_pred, original_sigm = model(data)

    original_pred = original_pred.detach()
    original_sigm = original_sigm.detach()

    optimizerD = torch.optim.Adam(
        [{"params": [p for n, p in model.named_parameters() if "decoder" in n]}], lr=1e-4
    )
    optimizerE = torch.optim.Adam(
        [{"params": [p for n, p in model.named_parameters() if "encoder" in n]}], lr=1e-4
    )

    model.state = "train"

    for _ in range(max_iter):
        model.train()

        for _ in range(step):
            optimizerD.zero_grad()
            x_recon, _, sigm = model(data)
            loss = F.l1_loss(x_recon, data) + F.l1_loss(sigm, original_sigm)
            loss.backward()
            optimizerD.step()

        for _ in range(step):
            optimizerE.zero_grad()
            x_recon, pred, _ = model(data)
            loss = F.l1_loss(original_pred, pred) + F.l1_loss(x_recon, data)
            loss.backward()
            optimizerE.step()

    model.eval()
    model.state = "test"

    with torch.no_grad():
        _, pred, _ = model(data)

    return pred.detach().cpu().numpy()


def predict_adaptive(model, test_x, celltypes, samplenames, mode):
    if mode == "overall":
        adapted_model = copy.deepcopy(model).to(DEVICE)
        pred = adaptive_stage_proportions_only(adapted_model, test_x, ADAPT_STEPS, ADAPT_ITER)

    elif mode == "high_resolution":
        pred = np.zeros((test_x.shape[0], len(celltypes)), dtype=np.float32)

        for i in tqdm(range(test_x.shape[0]), desc="adapting samples"):
            adapted_model = copy.deepcopy(model).to(DEVICE)
            pred[i, :] = adaptive_stage_proportions_only(
                adapted_model, test_x[i, :].reshape(1, -1), ADAPT_STEPS, ADAPT_ITER
            )[0, :]

    else:
        raise ValueError(f"mode must be one of {MODES}")

    return pd.DataFrame(pred, columns=celltypes, index=samplenames)


def main():
    mode = sys.argv[3] if len(sys.argv) > 3 else "overall"
    if mode not in MODES:
        raise SystemExit(f"third argument must be one of: {', '.join(MODES)}")

    method = f"tape_{mode}"

    task = read_task(sys.argv[1:3])
    require_files(task, ("train_h5ad", "test_h5ad"))

    run_id = task["dataset"]

    print("Device:", DEVICE, flush=True)
    print("Adaptation mode:", mode, flush=True)

    pred_file = method_dir(task, method, "predictions") / f"{run_id}_{mode}_adapted_proportions.tsv"

    if pred_file.exists() and not OVERWRITE:
        print("Skipping, prediction exists:", pred_file, flush=True)
        return

    inter_dir = method_dir(task, method, "intermediate", run_id)
    model_file = method_dir(task, method, "models") / f"{run_id}_model_state_dict.pt"

    train_adata = anndata.read_h5ad(task["train_h5ad"])
    train_adata.var_names_make_unique()

    train_x, train_y, test_x, genes, celltypes, samplenames = process_train_and_test(
        train_adata, task["test_h5ad"]
    )

    print("Training shape:", train_x.shape, flush=True)
    print("Test shape:", test_x.shape, flush=True)
    print("Cell types:", celltypes, flush=True)

    pd.Series(genes).to_csv(inter_dir / "genes.tsv", sep="\t", index=False, header=False)
    pd.Series(celltypes).to_csv(inter_dir / "celltypes.tsv", sep="\t", index=False, header=False)
    pd.Series(samplenames).to_csv(inter_dir / "samplenames.tsv", sep="\t", index=False, header=False)

    reproducibility(SEED)

    model = train_model(train_x, train_y, batch_size=BATCH_SIZE, epochs=EPOCHS)
    torch.save(model.state_dict(), model_file)

    pred = predict_adaptive(model, test_x, celltypes, samplenames, mode)
    pred.to_csv(pred_file, sep="\t")
    print("Saved adapted proportions:", pred_file, flush=True)

    write_summary(task, method, {
        "prediction_file": str(pred_file),
        "model_file": str(model_file),
        "adaptation_mode": mode,
        "n_train_samples": train_x.shape[0],
        "n_test_samples": test_x.shape[0],
        "n_genes": train_x.shape[1],
        "n_celltypes": train_y.shape[1],
    })


if __name__ == "__main__":
    main()
