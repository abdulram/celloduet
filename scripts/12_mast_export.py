#!/usr/bin/env python3
"""Phase 2c (a): export nucleus-level log2(CPM+1) (decontX counts) for MAST, hippocampus, per cell type.
Paper settings: genes expressed in >10% of nuclei in both groups."""
import pathlib, numpy as np, pandas as pd, scanpy as sc, scipy.io, scipy.sparse as sp
ROOT = pathlib.Path(__file__).resolve().parents[1]; PROC = ROOT / "data/processed"; OUT = PROC / "mast_in"; OUT.mkdir(exist_ok=True)
K = sc.read_h5ad(PROC / "myeloid_clean.h5ad")
meta = pd.read_csv(PROC / "sample_metadata.tsv", sep="\t").set_index("gsm")
for ct in ["microglia", "BAM"]:
    s = K[(K.obs.celltype == ct) & (K.obs.region == "Hippocampus")].copy()
    X = sp.csr_matrix(s.layers["decontX"])
    pct = {dx: np.asarray((X[(s.obs.diagnosis == dx).values] > 0).mean(0)).ravel() for dx in ["AD", "NCI"]}
    keep = (pct["AD"] > 0.10) & (pct["NCI"] > 0.10)
    lib = np.asarray(X.sum(1)).ravel()
    L = sp.diags(1e6 / lib) @ X[:, keep]; L.data = np.log2(L.data + 1)
    scipy.io.mmwrite(OUT / f"{ct}_log2cpm.mtx", L.T.tocsc())
    pd.Series(s.var_names[keep]).to_csv(OUT / f"{ct}_genes.tsv", index=False, header=False)
    o = s.obs[["gsm", "donor", "diagnosis"]].join(meta[["age", "sex", "batch_prefix"]], on="gsm")
    o["cngeneson"] = np.asarray((X > 0).sum(1)).ravel()
    o.to_csv(OUT / f"{ct}_cells.tsv", sep="\t"); print(ct, s.n_obs, "nuclei,", keep.sum(), "genes >10% in both groups")
