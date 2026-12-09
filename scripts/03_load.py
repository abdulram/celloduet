#!/usr/bin/env python3
"""Phase 0: load all 25 Cell Ranger filtered matrices into one AnnData (raw counts) + per-sample inventory."""
import pathlib, tarfile, tempfile, pandas as pd, scanpy as sc, anndata as ad, numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/GSE163577"; PROC = ROOT / "data/processed"
meta = pd.read_csv(PROC / "sample_metadata.tsv", sep="\t")
adatas = []
with tempfile.TemporaryDirectory() as td:
    for _, r in meta.iterrows():
        with tarfile.open(RAW / r["file"]) as t:
            t.extractall(td, filter="data")
        a = sc.read_10x_mtx(pathlib.Path(td) / f"{r['sample_code']}_filtered_feature_bc_matrix", var_names="gene_symbols", make_unique=True)
        a.obs_names = r["gsm"] + "_" + a.obs_names
        for c in ["gsm", "donor", "region", "diagnosis", "batch_prefix"]:
            a.obs[c] = r[c]
        adatas.append(a)
genes = adatas[0].var.copy()
assert all((a.var_names == adatas[0].var_names).all() for a in adatas), "feature sets differ"
A = ad.concat(adatas, join="outer"); A.var = genes.loc[A.var_names]
A.obs["n_counts"] = np.asarray(A.X.sum(1)).ravel(); A.obs["n_genes"] = np.asarray((A.X > 0).sum(1)).ravel()
A.write_h5ad(PROC / "all_raw.h5ad", compression="gzip")
inv = A.obs.groupby(["gsm", "donor", "region", "diagnosis"], observed=True).agg(
    nuclei=("n_counts", "size"), median_umi=("n_counts", "median"), median_genes=("n_genes", "median")).reset_index()
inv.to_csv(ROOT / "results/tables/00_sample_inventory.tsv", sep="\t", index=False)
print(inv.to_string()); print("TOTAL nuclei", A.n_obs, "genes", A.n_vars)
print("feature types:", A.var.get("feature_types", pd.Series()).value_counts().to_dict())
