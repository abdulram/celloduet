#!/usr/bin/env python3
"""Phase 1c (c): attach DecontX counts (layer 'decontX') + contamination to the clean myeloid object;
before/after ambient-gene detection table and contamination per donor x cell type."""
import pathlib, numpy as np, pandas as pd, scanpy as sc, scipy.io, scipy.sparse as sp
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = pathlib.Path(__file__).resolve().parents[1]; PROC = ROOT / "data/processed"
D = PROC / "decontx_out"; TAB = ROOT / "results/tables"; FIG = ROOT / "results/figures"
genes = pd.read_csv(PROC / "decontx_in/genes.tsv", header=None)[0].values
contam = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(D.glob("*_contam.tsv"))]).set_index("cell")["contamination"]
mats, ids = [], []
for f in sorted(D.glob("*_myeloid_decont.mtx")):
    g = f.name.replace("_myeloid_decont.mtx", "")
    mats.append(sp.csr_matrix(scipy.io.mmread(f).T)); ids += open(D / f"{g}_myeloid_cells.txt").read().split()
DX = sp.vstack(mats).tocsr(); DX = pd.Series(range(len(ids)), index=ids)  # index map
Xall = sp.vstack(mats).tocsr()
K = sc.read_h5ad(PROC / "myeloid_clean.h5ad")
assert (K.var_names == genes).all()
K.layers["decontX"] = Xall[DX.loc[K.obs_names].values].astype(np.float32)
K.obs["decontX_contamination"] = contam.loc[K.obs_names].values
K.write_h5ad(PROC / "myeloid_clean.h5ad", compression="gzip")
# global contamination summary (all nuclei) by library
s = contam.groupby(contam.index.str.split("_").str[0]).describe()[["count", "50%", "75%"]]
s.to_csv(TAB / "01_decontX_contamination_by_library.tsv", sep="\t")
c = K.obs.groupby(["celltype", "donor", "region"], observed=True)["decontX_contamination"].median().rename("median_contam")
c.to_csv(TAB / "01_decontX_contamination_by_celltype_donor.tsv", sep="\t")
print(K.obs.groupby("celltype", observed=True)["decontX_contamination"].describe().round(3))
check = ["MBP", "PLP1", "MOBP", "GFAP", "SLC1A2", "AQP4", "CLDN5", "FLT1", "PDGFRB", "DCN", "SNAP25",
         "P2RY12", "CSF1R", "CX3CR1", "MRC1", "CD163", "F13A1", "LYVE1", "PTPRC", "HLA-DRA", "CD74", "APOE"]
rows = []
for ct in ["microglia", "BAM"]:
    s_ = K[K.obs.celltype == ct]
    for g in check:
        i = K.var_names.get_loc(g)
        raw = s_.layers["counts"][:, i]; dec = s_.layers["decontX"][:, i]
        rows.append([ct, g, (raw > 0).mean() * 100, (dec > 0).mean() * 100, raw.sum(), dec.sum()])
t = pd.DataFrame(rows, columns=["celltype", "gene", "pct_raw", "pct_decontX", "umi_raw", "umi_decontX"])
t["umi_retained_frac"] = (t.umi_decontX / t.umi_raw).round(3)
t.round(1).to_csv(TAB / "01_decontX_gene_check.tsv", sep="\t", index=False)
print(t.round(2).to_string(index=False))
fig, ax = plt.subplots(figsize=(6, 4))
for ct in ["microglia", "BAM"]:
    ax.hist(K.obs.loc[K.obs.celltype == ct, "decontX_contamination"], bins=50, alpha=.6, label=ct, density=True)
ax.set_xlabel("DecontX estimated contamination fraction"); ax.set_ylabel("density"); ax.legend()
for e in ("pdf", "png"): fig.savefig(FIG / f"01_decontX_contamination.{e}", dpi=200, bbox_inches="tight")
K.obs[["celltype", "donor", "region", "decontX_contamination"]].to_csv(TAB / "01_decontX_contamination_per_nucleus.tsv.gz", sep="\t")
