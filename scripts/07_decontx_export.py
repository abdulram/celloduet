#!/usr/bin/env python3
"""Phase 1c (a): export per-library raw counts (all QC'd nuclei, global clusters as z) for DecontX.
All cell types are kept so DecontX can learn each library's ambient profile from abundant vascular/glial nuclei."""
import json, pathlib, numpy as np, pandas as pd, scanpy as sc, scipy.io, scipy.sparse as sp, h5py
ROOT = pathlib.Path(__file__).resolve().parents[1]; PROC = ROOT / "data/processed"
OUT = PROC / "decontx_in"; OUT.mkdir(exist_ok=True)
calls = json.load(open(ROOT / "scripts/config/cluster_calls.json"))
A = sc.read_h5ad(PROC / "all_qc_clustered.h5ad")
with h5py.File(PROC / "all_qc_dedoublet.h5ad", "r") as f:
    b = f["uns/scrublet/batches"]; th = pd.Series({k: (b[k]["threshold"][()] if "threshold" in b[k] else np.nan) for k in b})
fb = th.drop(calls["scrublet_failed_libraries"]).median()
A = A[~(A.obs["gsm"].isin(calls["scrublet_failed_libraries"]) & (A.obs["doublet_score"] > fb))]
pd.Series(A.var_names).to_csv(OUT / "genes.tsv", index=False, header=False)
for g in A.obs["gsm"].cat.categories:
    a = A[A.obs["gsm"] == g]
    scipy.io.mmwrite(OUT / f"{g}.mtx", sp.csr_matrix(a.layers["counts"]).T.tocsc().astype(np.int32))  # genes x cells
    a.obs[["leiden"]].to_csv(OUT / f"{g}_cells.tsv", sep="\t")
    print(g, a.n_obs)
