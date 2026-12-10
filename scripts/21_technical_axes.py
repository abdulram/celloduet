#!/usr/bin/env python3
"""Phase 3d: technical-axis checks. (1) Spearman of AD logFC with log gene span and with mean expression, per cell type;
(2) donor-level nucleus-quality metrics (median UMIs, genes per nucleus, mito fraction, DecontX contamination, glial ambient) by diagnosis."""
import pathlib, numpy as np, pandas as pd, scanpy as sc
from scipy.stats import spearmanr, mannwhitneyu
ROOT = pathlib.Path(__file__).resolve().parents[1]; TAB = ROOT / "results/tables"; PROC = ROOT / "data/processed"
span = pd.read_csv(PROC / "gene_span_hg38.tsv", sep="\t").set_index("gene").span_bp
rows = []
for k in ["microglia", "BAM", "interaction"]:
    for sfx in ["_bothregions", ""]:
        d = pd.read_csv(TAB / f"DE_{k}{sfx}.tsv", sep="\t").set_index("gene"); d = d.join(np.log10(span).rename("log_span"), how="inner")
        r1 = spearmanr(d.logFC, d.log_span); r2 = spearmanr(d.logFC, d.AveExpr)
        rows.append(dict(model=k + (sfx or "_hippocampus"), n=len(d), rho_logFC_vs_logspan=r1[0], p_span=r1[1], rho_logFC_vs_AveExpr=r2[0], p_expr=r2[1]))
t1 = pd.DataFrame(rows).round(4); t1.to_csv(TAB / "03_technical_gene_length.tsv", sep="\t", index=False); print(t1.to_string(index=False))
K = sc.read_h5ad(PROC / "myeloid_clean.h5ad", backed="r"); o = K.obs[K.obs.celltype.isin(["microglia", "BAM"])].copy()
q = o.groupby(["celltype", "gsm", "donor", "region", "diagnosis"], observed=True).agg(median_umi=("total_counts", "median"),
    median_genes=("n_genes_by_counts", "median"), median_pct_mt=("pct_counts_mt", "median"), median_contam=("decontX_contamination", "median"), n=("total_counts", "size")).reset_index()
q = q[q.n >= 10]; q.to_csv(TAB / "03_technical_nucleus_quality.tsv", sep="\t", index=False)
rows = []
for ct in ["microglia", "BAM"]:
    for m in ["median_umi", "median_genes", "median_pct_mt", "median_contam"]:
        s = q[q.celltype == ct]; a, b = s[s.diagnosis == "AD"][m], s[s.diagnosis == "NCI"][m]
        rows.append(dict(celltype=ct, metric=m, median_AD=a.median(), median_NCI=b.median(), MWU_p=mannwhitneyu(a, b).pvalue))
t2 = pd.DataFrame(rows).round(4); t2.to_csv(TAB / "03_technical_quality_by_dx.tsv", sep="\t", index=False); print(t2.to_string(index=False))
