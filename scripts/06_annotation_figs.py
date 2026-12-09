#!/usr/bin/env python3
"""Phase 1 checkpoint figures: UMAP + marker dot plot (each with a data table), BAM substate check."""
import pathlib, numpy as np, pandas as pd, scanpy as sc, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = pathlib.Path(__file__).resolve().parents[1]; PROC = ROOT / "data/processed"
FIG = ROOT / "results/figures"; TAB = ROOT / "results/tables"
M = sc.read_h5ad(PROC / "myeloid_annotated_all.h5ad")
K = sc.read_h5ad(PROC / "myeloid_clean.h5ad")
def save(fig, name):
    for ext in ("pdf", "png"): fig.savefig(FIG / f"{name}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)
fig, ax = plt.subplots(1, 3, figsize=(18, 5.5))
sc.pl.umap(M, color="sub", legend_loc="on data", ax=ax[0], show=False, title="Immune subclusters (Leiden)")
sc.pl.umap(M, color="celltype", ax=ax[1], show=False, title="Annotation")
sc.pl.umap(M, color="region", ax=ax[2], show=False, title="Region")
save(fig, "01_myeloid_umap")
pd.DataFrame(M.obsm["X_umap"], index=M.obs_names, columns=["UMAP1", "UMAP2"]).join(
    M.obs[["sub", "celltype", "region", "donor", "offtarget_flag"]]).to_csv(TAB / "01_myeloid_umap_coords.tsv.gz", sep="\t")
panels = {"pan-myeloid": ["CSF1R", "PTPRC", "C1QB"],
  "microglia": ["P2RY12", "P2RY13", "CX3CR1", "TMEM119", "SALL1", "GPR34", "OLFML3"],
  "BAM": ["MRC1", "CD163", "LYVE1", "F13A1", "SIGLEC1", "MS4A7", "STAB1", "COLEC12", "LILRB5", "CD36"],
  "MHC-II": ["HLA-DRA", "CD74"], "monocyte": ["CD14", "FCN1", "VCAN", "S100A8", "S100A9", "LYZ", "SELL"],
  "T/NK": ["CD3E", "IL7R", "NKG7"]}
panels = {k: [g for g in v if g in K.var_names] for k, v in panels.items()}
dp = sc.pl.dotplot(K, panels, groupby="celltype", show=False, return_fig=True); dp.make_figure()
save(dp.fig, "01_marker_dotplot")
genes = sum(panels.values(), [])
X = K[:, genes].layers["counts"]; E = K[:, genes].X
d = pd.DataFrame({"celltype": K.obs["celltype"].values})
pct = pd.DataFrame((X > 0).toarray(), columns=genes).groupby(d.celltype.values).mean() * 100
mean = pd.DataFrame(E.toarray(), columns=genes).groupby(d.celltype.values).mean()
pd.concat({"pct_expressing": pct, "mean_lognorm": mean}).round(3).to_csv(TAB / "01_marker_dotplot_data.tsv", sep="\t")
# BAM substates: LYVE1+ vs MHC-II-high
B = K[K.obs.celltype == "BAM"]
c = lambda g: np.asarray((B[:, g].layers["counts"] > 0).todense()).ravel()
lyve = c("LYVE1"); mhc = c("HLA-DRA") | c("HLA-DRB1")
sub = pd.crosstab(pd.Series(lyve, name="LYVE1+"), pd.Series(mhc, name="HLA-DR+"))
sub.to_csv(TAB / "01_BAM_substate_crosstab.tsv", sep="\t"); print(sub)
per = B.obs.assign(LYVE1=lyve, MHC=mhc).groupby(["donor", "region"], observed=True)[["LYVE1", "MHC"]].sum()
print(per.describe())
