#!/usr/bin/env python3
"""Phase 2a: donor x region x cell-type pseudobulk (sum of counts) for microglia and BAM.
Layers: decontX (primary) and raw counts (sensitivity). Also per-gene % nuclei expressing by cell type x diagnosis x region."""
import pathlib, numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
import os
ROOT = pathlib.Path(__file__).resolve().parents[1]; PROC = ROOT / "data/processed"
STRICT = os.environ.get("BAM_STRICT", "0") == "1"   # sensitivity: drop BAM nuclei detecting any microglial marker (P2RY12, CX3CR1, TMEM119, SALL1)
OUT = PROC / ("pseudobulk_bamstrict" if STRICT else "pseudobulk"); OUT.mkdir(exist_ok=True)
K = sc.read_h5ad(PROC / "myeloid_clean.h5ad")
K = K[K.obs.celltype.isin(["microglia", "BAM"])].copy()
if STRICT:
    mgk = np.asarray((K[:, ["P2RY12", "CX3CR1", "TMEM119", "SALL1"]].layers["decontX"] > 0).sum(1)).ravel()
    drop = (K.obs.celltype == "BAM").values & (mgk > 0); print("BAM_STRICT: dropping", drop.sum(), "BAM nuclei"); K = K[~drop].copy()
meta = pd.read_csv(PROC / "sample_metadata.tsv", sep="\t").set_index("gsm")
K.obs["sample"] = K.obs["gsm"].astype(str) + "|" + K.obs["celltype"].astype(str)
groups = K.obs["sample"].astype("category")
G = sp.csr_matrix((np.ones(K.n_obs), (groups.cat.codes, np.arange(K.n_obs))), shape=(len(groups.cat.categories), K.n_obs))
for layer in ["decontX", "counts"]:
    pb = pd.DataFrame((G @ K.layers[layer]).toarray().T.round().astype(np.int64), index=K.var_names, columns=groups.cat.categories)
    pb.to_csv(OUT / f"pb_{layer}.tsv.gz", sep="\t")
cd = pd.DataFrame({"sample": groups.cat.categories})
cd["gsm"] = cd["sample"].str.split("|").str[0]; cd["celltype"] = cd["sample"].str.split("|").str[1]
cd = cd.join(meta[["donor", "region", "diagnosis", "age", "sex", "pmi_h", "apoe", "batch_prefix"]], on="gsm")
cd["n_nuclei"] = cd["sample"].map(K.obs["sample"].value_counts())
cd["median_contam"] = cd["sample"].map(K.obs.groupby("sample", observed=True)["decontX_contamination"].median())
cd["median_umi_raw"] = cd["sample"].map(K.obs.groupby("sample", observed=True)["total_counts"].median())
# glial ambient load: share of pseudobulk UMIs from oligodendrocyte+astrocyte panel genes (README Phase 1.4 panels).
# DecontX leaves MBP/GFAP largely in place, and BAM GFAP/PLP1 track library glial abundance (results/tables/01_ambient_gene_diagnostics.tsv).
pbd = pd.read_csv(OUT / "pb_decontX.tsv.gz", sep="\t", index_col=0)
glial = ["MBP", "PLP1", "MOBP", "GFAP", "AQP4", "SLC1A2"]
cd["glial_ambient_frac"] = (pbd.loc[glial].sum() / pbd.sum()).reindex(cd["sample"]).values
cd.to_csv(OUT / "pb_coldata.tsv", sep="\t", index=False)
# ambient-prone gene list: paper Supp. Table 2 (MOESM3) markers of non-myeloid cell types, minus myeloid markers, minus T-cell
m = pd.read_excel(ROOT / "data/raw/paper_supp/MOESM3_ESM.xlsx")
mye = set(m.loc[m["Cell Type"] == "Macrophage/ Microglia", "Gene"])
amb = m[~m["Cell Type"].isin(["Macrophage/ Microglia", "T cell"]) & ~m["Gene"].isin(mye)]
amb.groupby("Gene")["Cell Type"].agg(lambda x: ";".join(sorted(set(x)))).rename("ambient_source").to_csv(OUT / "ambient_prone_genes.tsv", sep="\t")
# % nuclei expressing (decontX counts > 0) per cell type x region x diagnosis
rows = []
for (ct, rg, dx), idx in K.obs.groupby(["celltype", "region", "diagnosis"], observed=True).indices.items():
    p = np.asarray((K.layers["decontX"][idx] > 0).mean(0)).ravel() * 100
    rows.append(pd.Series(p, index=K.var_names, name=f"{ct}|{rg}|{dx}"))
pd.concat(rows, axis=1).round(2).to_csv(OUT / "pct_expressing.tsv.gz", sep="\t")
print(cd.to_string())
