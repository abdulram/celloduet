"""Merge preranked GSEA, camera, fry, roast and GSVA into hypothesis_enrichment.tsv and global_pathway_enrichment.tsv."""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

S = pd.read_csv(P("gene_sets/hypothesis_gene_sets.tsv"), sep="\t")
gsea = pd.read_csv(P("results/global_enrichment/preranked_gsea_all_collections_both_universes.tsv"), sep="\t")
cfr = pd.read_csv(P("results/hypothesis_enrichment/camera_fry_roast_hypothesis_modules.tsv"), sep="\t")
gs = pd.read_csv(P("results/hypothesis_enrichment/gsva_scores_per_sample.tsv"), sep="\t", index_col=0)
zs = pd.read_csv(P("results/hypothesis_enrichment/module_zscore_intrinsic_per_sample.tsv"), sep="\t", index_col=0)
de = pd.read_csv(P("results/differential_expression/complete_differential_expression.tsv"), sep="\t")
de = de[de.stat.notna()]
fam = lambda h: "HYPOTHESIS_H1-H9+AMY" if h in [f"H{i}" for i in range(1, 10)] + ["AMY"] else h

hg = gsea[gsea.database == "HYPOTHESIS_FROZEN"].copy()
hg["family_group"] = hg.pathway.map(S.set_index("module").hypothesis).map(fam)
hg["gsea_FDR_family"] = hg.groupby(["universe", "family_group"]).pval.transform(lambda p: multipletests(p.clip(lower=1 / 2001), method="fdr_bh")[1])
out = S[["module", "hypothesis", "subhypothesis", "evidence_class", "role", "expected_direction", "n_defined", "n_resolved", "blind_status"]].copy()
for u in ["all", "intrinsic"]:
    g = hg[hg.universe == u].set_index("pathway")
    c = cfr[cfr.universe == u].set_index("module")
    sfx = "" if u == "all" else "_intrinsic"
    out["n_tested" + sfx] = out.module.map(c.n_tested)
    out["gsea_NES" + sfx] = out.module.map(g.NES); out["gsea_p" + sfx] = out.module.map(g.pval)
    out["gsea_FDR_family" + sfx] = out.module.map(g.gsea_FDR_family)
    out["gsea_leading_edge" + sfx] = out.module.map(g.leading_edge_symbols)
    for k in ["camera_direction", "camera_p", "camera_FDR_family", "camera_cor01_p", "fry_direction", "fry_p", "fry_FDR_family", "fry_p_mixed",
              "roast_p", "roast_FDR_family", "roast_prop_up", "roast_prop_down"]:
        out[k + sfx] = out.module.map(c[k])
# mean gene log2FC and fraction of genes down, all tested genes in module
long = pd.read_csv(P("gene_sets/hypothesis_gene_sets_long.tsv"), sep="\t")
dd = de.set_index("gene_id")
mstat = {}
for m, g in long.groupby("module"):
    ids = [i for i in g.ensembl_gene_id.dropna() if i in dd.index]
    if ids:
        x = dd.loc[ids]
        mstat[m] = dict(mean_log2FC=x.log2FC.mean(), median_log2FC=x.log2FC.median(), frac_genes_down=(x.log2FC < 0).mean(),
                        n_genes_padj05=int((x.padj < 0.05).sum()), n_genes_p05=int((x.pvalue < 0.05).sum()),
                        top_genes=";".join(f"{r.gene_name}({r.log2FC:+.2f})" for r in x.sort_values("pvalue").head(5).itertuples()))
out = out.join(pd.DataFrame(mstat).T, on="module")
# per-sample GSVA / z-score group difference (descriptive; Welch t, n=3 vs 3)
for nm, M in [("gsva", gs), ("zscore_intrinsic", zs)]:
    M = M.rename(columns=lambda c: c.lstrip("X"))[CD11B]
    d = M[CD11B[3:]].mean(axis=1) - M[CD11B[:3]].mean(axis=1)
    t = stats.ttest_ind(M[CD11B[3:]], M[CD11B[:3]], axis=1, equal_var=False)
    sep = ((M[CD11B[3:]].min(axis=1) > M[CD11B[:3]].max(axis=1)) | (M[CD11B[3:]].max(axis=1) < M[CD11B[:3]].min(axis=1)))
    out[nm + "_diff_Spp1_minus_NTC"] = out.module.map(d); out[nm + "_welch_p"] = out.module.map(pd.Series(t.pvalue, index=M.index))
    out[nm + "_complete_separation"] = out.module.map(sep)

# consistency: count of methods with nominal p<0.05 in the same direction (GSEA, camera, fry, roast) for all-gene universe
def consist(r):
    dirs = []
    if r.gsea_p < 0.05: dirs.append("Up" if r.gsea_NES > 0 else "Down")
    if r.camera_p < 0.05: dirs.append(r.camera_direction)
    if r.fry_p < 0.05: dirs.append(r.fry_direction)
    if r.roast_p < 0.05: dirs.append(r.roast_direction if "roast_direction" in r else r.fry_direction)
    if not dirs: return "none", 0
    if len(set(dirs)) > 1: return "conflict", len(dirs)
    return dirs[0], len(dirs)
out[["consensus_direction", "n_methods_p05"]] = out.apply(lambda r: pd.Series(consist(r)), axis=1)
out["intrinsic_same_direction"] = np.sign(out.gsea_NES) == np.sign(out.gsea_NES_intrinsic)
out["status"] = "FROZEN_pre_enrichment"
out.to_csv(P("results/hypothesis_enrichment/hypothesis_enrichment.tsv"), sep="\t", index=False)

# ---- global
cam = pd.read_csv(P("results/global_enrichment/camera_global_collections.tsv"), sep="\t")
gl = gsea[(gsea.database != "HYPOTHESIS_FROZEN")]
ga = gl[gl.universe == "all"].merge(gl[gl.universe == "intrinsic"][["database", "pathway", "NES", "pval", "fdr_gseapy"]],
                                     on=["database", "pathway"], how="left", suffixes=("", "_intrinsic"))
ga = ga.merge(cam, on=["database", "pathway"], how="left")
ga = ga.drop(columns=["universe"]).sort_values("pval")
ga.to_csv(P("results/global_enrichment/global_pathway_enrichment.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(ga.groupby("database").apply(lambda x: pd.Series({"n": len(x), "gseaFDR05": (x.fdr_gseapy < 0.05).sum(), "gseaFDR25": (x.fdr_gseapy < 0.25).sum(),
                                                        "cameraFDR05": (x.camera_FDR < 0.05).sum()})))
print(out.sort_values("gsea_p")[["module", "gsea_NES", "gsea_p", "gsea_FDR_family", "gsea_NES_intrinsic", "gsea_FDR_family_intrinsic", "camera_p", "fry_p", "roast_p",
                                 "consensus_direction", "n_methods_p05", "mean_log2FC"]].head(50).round(4).to_string())
