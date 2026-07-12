import os
import sys
import shutil
import subprocess

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc

# ---------------------------------------------------------------
# 0) File paths
# ---------------------------------------------------------------
train_path = (
    "/home/sergej/Schreibtisch/program/"
    "10_compare_deconvolution_methods/analysis/data_derived/"
    "covid_immune_atlas/files_for_pythoncode/train_bulk.h5ad"
)

target_path = (
    "/home/sergej/Schreibtisch/program/"
    "10_compare_deconvolution_methods/analysis/data_derived/"
    "covid_immune_atlas/files_for_pythoncode/testdata/"
    "pseudobulk_run_1.h5ad"
)

# ---------------------------------------------------------------
# 1) Load training pseudobulk and target bulk
# ---------------------------------------------------------------
sc_reference = sc.read(train_path)
target_bulk = sc.read(target_path)

print("Training pseudobulk:")
print(sc_reference)

print("Target bulk:")
print(target_bulk)

# ---------------------------------------------------------------
# 2) Write target bulk as genes x samples TSV
# ---------------------------------------------------------------
X = target_bulk.X
X = X.toarray() if sp.issparse(X) else np.asarray(X)

bulk_df = pd.DataFrame(
    X.T,
    index=target_bulk.var_names,
    columns=target_bulk.obs_names,
)

bulk_df.to_csv("bulk_data.txt", sep="\t")

# ---------------------------------------------------------------
# 3) Locate Scaden
# ---------------------------------------------------------------
scaden_bin = (
    shutil.which("scaden")
    or os.path.join(os.path.dirname(sys.executable), "scaden")
)

if not os.path.exists(scaden_bin):
    raise FileNotFoundError(
        f"scaden not found at {scaden_bin!r}. "
        f"Install it with: {sys.executable} -m pip install scaden"
    )


def scaden(*args):
    subprocess.run([scaden_bin, *args], check=True)


# ---------------------------------------------------------------
# 4) Scaden: process -> train -> predict
# ---------------------------------------------------------------
scaden(
    "process",
    train_path,
    "bulk_data.txt",
    "--processed_path",
    "processed.h5ad",
)

scaden(
    "train",
    "processed.h5ad",
    "--steps",
    "5000",
    "--model_dir",
    "scaden_model",
)

scaden(
    "predict",
    "--model_dir",
    "scaden_model",
    "--outname",
    "scaden_predictions.txt",
    "bulk_data.txt",
)

# ---------------------------------------------------------------
# 5) Save predictions as CSV
# ---------------------------------------------------------------
pred = pd.read_table(
    "scaden_predictions.txt",
    index_col=0,
)

pred.to_csv("scaden_pred.csv")

print("Saved scaden_pred.csv")
print(pred.head())