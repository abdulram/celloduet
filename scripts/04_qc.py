#!/usr/bin/env python3
"""Phase 1a: QC (paper thresholds), per-sample doublet detection, global clustering and broad annotation.
Paper (Reporting Summary, MOESM1): mito >5% removed, <200 or >5000 features removed, SoupX, DoubletFinder.
Here: same thresholds; scrublet per sample (DoubletFinder-equivalent); SoupX not possible (no raw droplets on GEO)."""
import pathlib, numpy as np, pandas as pd, scanpy as sc
np.random.seed(0)
ROOT = pathlib.Path(__file__).resolve().parents[1]; PROC = ROOT / "data/processed"; TAB = ROOT / "results/tables"
CK = PROC / "all_qc_dedoublet.h5ad"
if CK.exists():
    A = sc.read_h5ad(CK)
else:
  A = sc.read_h5ad(PROC / "all_raw.h5ad")
  A.var["mt"] = A.var_names.str.startswith("MT-")
  sc.pp.calculate_qc_metrics(A, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
  n0 = A.obs.groupby("gsm", observed=True).size()
  keep = (A.obs.n_genes_by_counts >= 200) & (A.obs.n_genes_by_counts <= 5000) & (A.obs.pct_counts_mt <= 5)
  A = A[keep].copy()
  sc.pp.filter_genes(A, min_cells=10)
  # per-sample scrublet (expected rate scales with loading; use 0.06 default)
  sc.pp.scrublet(A, batch_key="gsm", random_state=0)
  n1 = A.obs.groupby("gsm", observed=True).size(); nd = A.obs.groupby("gsm", observed=True)["predicted_doublet"].sum()
  A = A[~A.obs.predicted_doublet].copy()
  pd.DataFrame({"raw": n0, "after_thresholds": n1, "scrublet_doublets": nd, "kept": A.obs.groupby("gsm", observed=True).size()}).to_csv(TAB / "01_qc_counts.tsv", sep="\t")
  A.write_h5ad(CK)
A.layers["counts"] = A.X.copy()
sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
sc.pp.highly_variable_genes(A, n_top_genes=3000, batch_key="gsm", flavor="seurat")
sc.pp.pca(A, n_comps=40, mask_var="highly_variable", random_state=0)
sc.external.pp.harmony_integrate(A, "gsm")  # harmonypy seeds internally (fixed default seed)
sc.pp.neighbors(A, use_rep="X_pca_harmony", random_state=0)
sc.tl.leiden(A, resolution=1.0, random_state=0, flavor="igraph", n_iterations=2)
sc.tl.umap(A, random_state=0)
A.write_h5ad(PROC / "all_qc_clustered.h5ad", compression="gzip")
print(A)
