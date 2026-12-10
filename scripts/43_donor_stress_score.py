"""Phase 5 / confound: library-level (donor x region) 'global stress' score computed ONLY from non-myeloid cells
(astrocyte, oligodendrocyte, endothelial, mural; pseudobulk_global raw counts). Genes: HALLMARK_HYPOXIA + HALLMARK_TNFA_SIGNALING_VIA_NFKB
(results/tables/gsea/hallmark_sets_for_scores.tsv). logCPM, z per gene within cell type x region, mean over genes, then mean over cell types.
Used as a sensitivity covariate ('stress' covset in 11_de.R). Output data/processed/library_stress_score.tsv, results/tables/05_library_stress_score.tsv."""
import pathlib, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
root = pathlib.Path(__file__).resolve().parents[1]
pb = pd.read_csv(root / "data/processed/pseudobulk_global/pb_counts.tsv.gz", sep="\t", index_col=0)
cd = pd.read_csv(root / "data/processed/pseudobulk_global/pb_coldata.tsv", sep="\t").set_index("sample")
genes = set(pd.read_csv(root / "results/tables/gsea/hallmark_sets_for_scores.tsv", sep="\t").gene_symbol)
cd = cd[(cd.n_nuclei >= 10) & cd.celltype.isin(["astrocyte", "oligodendrocyte", "endothelial", "mural"])]
lc = np.log2(pb[cd.index] / pb[cd.index].sum() * 1e6 + 1)
sc = []
for (ct, rg), s in cd.groupby(["celltype", "region"]):
    x = lc.loc[sorted(genes & set(lc.index)), s.index]; x = x[(pb.loc[x.index, s.index] > 0).mean(1) >= 0.8]
    z = x.sub(x.mean(1), axis=0).div(x.std(1) + 1e-9, axis=0)
    sc.append(pd.DataFrame({"gsm": s.gsm, "celltype": ct, "score": z.mean().values, "n_genes": len(x)}))
S = pd.concat(sc); W = S.pivot(index="gsm", columns="celltype", values="score")
meta = cd.drop_duplicates("gsm").set_index("gsm")[["donor", "region", "diagnosis", "pmi_h", "age"]]
W = W.join(meta); W["stress_score"] = W[["astrocyte", "oligodendrocyte", "endothelial", "mural"]].mean(1)
W.reset_index().to_csv(root / "data/processed/library_stress_score.tsv", sep="\t", index=False)
W.reset_index().to_csv(root / "results/tables/05_library_stress_score.tsv", sep="\t", index=False)
print(W[["astrocyte", "oligodendrocyte", "endothelial", "mural"]].corr(method="spearman").round(2))
print(W.groupby("diagnosis").stress_score.describe().round(2))
print("AD vs NCI MWU p", mannwhitneyu(*[g.stress_score for _, g in W.groupby("diagnosis")]).pvalue)
print("vs PMI rho/p", spearmanr(W.stress_score, W.pmi_h)); print("vs age", spearmanr(W.stress_score, W.age))
print(W.sort_values("stress_score")[["donor", "region", "diagnosis", "pmi_h", "stress_score"]].round(2).to_string())
