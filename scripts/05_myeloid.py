#!/usr/bin/env python3
"""Phase 1b: broad annotation of global clusters, myeloid subset, re-clustering, panel scoring.
Marker panels are the ones specified in README §Phase 1.3 (project spec); off-target panels from README §Phase 1.4.
Step 1 (no args): writes per-cluster panel tables for review. Cluster calls are then fixed in
scripts/config/cluster_calls.json (logged in notes/decisions.md) and step 2 (--annotate) applies them."""
import json, sys, pathlib, numpy as np, pandas as pd, scanpy as sc
np.random.seed(0)
ROOT = pathlib.Path(__file__).resolve().parents[1]; PROC = ROOT / "data/processed"; TAB = ROOT / "results/tables"
PANELS = {
  "microglia": ["P2RY12", "P2RY13", "CX3CR1", "TMEM119", "SALL1", "GPR34", "OLFML3"],
  "BAM": ["MRC1", "CD163", "LYVE1", "F13A1", "SIGLEC1", "MS4A7", "STAB1", "COLEC12", "LILRB5", "CD36"],
  "monocyte": ["CD14", "FCN1", "VCAN", "S100A8", "S100A9", "LYZ", "SELL"],
  "pan_myeloid": ["CSF1R", "PTPRC", "C1QA", "C1QB", "CD74"],
  "T_NK": ["CD3E", "CD3D", "CD2", "IL7R", "NKG7", "GZMA", "CD247"],
  "B_plasma": ["MS4A1", "CD79A", "JCHAIN", "IGHG1", "MZB1"],
  "MHCII": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74"],
  "endothelial": ["CLDN5", "FLT1"], "mural": ["ACTA2", "PDGFRB"], "fibroblast": ["DCN", "COL1A2"],
  "astrocyte": ["GFAP", "AQP4", "SLC1A2"], "neuron": ["SNAP25", "SYT1", "RBFOX3"],
  "oligodendrocyte": ["MBP", "PLP1", "MOBP"], "OPC": ["PDGFRA", "VCAN", "CSPG4"],
}
def score(A, tag):
    for k, g in PANELS.items():
        g = [x for x in g if x in A.var_names]
        sc.tl.score_genes(A, g, score_name=f"{tag}{k}", random_state=0, use_raw=False)

step = sys.argv[1] if len(sys.argv) > 1 else "--review-global"
if step == "--review-global":
    A = sc.read_h5ad(PROC / "all_qc_clustered.h5ad")
    score(A, "s_")
    cols = [f"s_{k}" for k in PANELS]
    t = A.obs.groupby("leiden", observed=True)[cols].mean().round(3)
    t["n"] = A.obs.groupby("leiden", observed=True).size()
    t.to_csv(TAB / "01_global_cluster_panel_scores.tsv", sep="\t")
    A.obs[cols].to_parquet(PROC / "global_panel_scores.parquet")
    with pd.option_context("display.width", 250, "display.max_columns", 30): print(t)

elif step == "--subset":
    # Global clusters called myeloid/immune (from review table) -> subset; recluster within subset.
    calls = json.load(open(ROOT / "scripts/config/cluster_calls.json"))
    A = sc.read_h5ad(PROC / "all_qc_clustered.h5ad")
    # scrublet fallback: libraries whose automatic threshold failed get the median threshold of the others
    import h5py
    with h5py.File(PROC / "all_qc_dedoublet.h5ad", "r") as f:
        b = f["uns/scrublet/batches"]
        th = {k: (b[k]["threshold"][()] if "threshold" in b[k] else np.nan) for k in b}
    th = pd.Series(th); failed = calls["scrublet_failed_libraries"]
    fb = th.drop(failed).median()
    drop = A.obs["gsm"].isin(failed) & (A.obs["doublet_score"] > fb)
    pd.DataFrame({"threshold_auto": th, "fallback_used": th.index.isin(failed), "fallback": fb}).to_csv(TAB / "01_scrublet_thresholds.tsv", sep="\t")
    print(f"fallback threshold {fb:.3f}; removing {int(drop.sum())} extra doublets from {failed}")
    A = A[~drop]
    M = A[A.obs["leiden"].astype(str).isin(calls["immune_global_clusters"])].copy()
    M.X = M.layers["counts"].copy()
    sc.pp.normalize_total(M, target_sum=1e4); sc.pp.log1p(M)
    sc.pp.highly_variable_genes(M, n_top_genes=2000, batch_key="gsm", flavor="seurat")
    sc.pp.pca(M, n_comps=30, mask_var="highly_variable", random_state=0)
    sc.external.pp.harmony_integrate(M, "gsm")
    sc.pp.neighbors(M, use_rep="X_pca_harmony", random_state=0)
    sc.tl.leiden(M, resolution=1.0, random_state=0, flavor="igraph", n_iterations=2, key_added="sub")
    sc.tl.umap(M, random_state=0)
    score(M, "s_")
    cols = [f"s_{k}" for k in PANELS]
    t = M.obs.groupby("sub", observed=True)[cols].mean().round(3); t["n"] = M.obs.groupby("sub", observed=True).size()
    t["n_donors"] = M.obs.groupby("sub", observed=True)["donor"].nunique()
    t.to_csv(TAB / "01_myeloid_subcluster_panel_scores.tsv", sep="\t")
    M.write_h5ad(PROC / "myeloid_subclustered.h5ad", compression="gzip")
    with pd.option_context("display.width", 250, "display.max_columns", 30): print(t)

elif step == "--annotate":
    calls = json.load(open(ROOT / "scripts/config/cluster_calls.json"))
    M = sc.read_h5ad(PROC / "myeloid_subclustered.h5ad")
    lab = {s: k for k, v in calls["subcluster_calls"].items() for s in v}
    M.obs["celltype"] = M.obs["sub"].astype(str).map(lab).astype("category")
    rule = {k: v for k, v in calls["offtarget_rule"].items() if not k.startswith("_")}
    C = M.layers["counts"]
    flags = pd.DataFrame(index=M.obs_names)
    for k, g in rule.items():
        g = [x for x in g if x in M.var_names]
        flags[k] = np.asarray((C[:, [M.var_names.get_loc(x) for x in g]] > 0).sum(1)).ravel() >= 2
    M.obs["offtarget_flag"] = flags.any(axis=1).values
    for k in rule: M.obs[f"flag_{k}"] = flags[k].values
    ft = M.obs.groupby("celltype", observed=True)[["offtarget_flag"] + [f"flag_{k}" for k in rule]].mean().round(3)
    ft["n"] = M.obs.groupby("celltype", observed=True).size()
    ft.to_csv(TAB / "01_offtarget_flag_rates.tsv", sep="\t"); print(ft)
    M.write_h5ad(PROC / "myeloid_annotated_all.h5ad", compression="gzip")
    K = M[M.obs["celltype"].isin(["microglia", "BAM", "monocyte", "T_NK"]) & ~M.obs["offtarget_flag"]].copy()
    K.write_h5ad(PROC / "myeloid_clean.h5ad", compression="gzip")
    tab = K.obs.groupby(["donor", "region", "diagnosis", "celltype"], observed=False).size().unstack("celltype", fill_value=0)
    tab = tab[tab.sum(1) > 0]
    tab.to_csv(TAB / "01_nuclei_per_donor_region_celltype.tsv", sep="\t"); print(tab)
