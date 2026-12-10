"""Phase 8 prep: does AD shift BAMs toward a microglia-like profile ('identity convergence'), or is this contamination?
(1) Baseline identity axis = NCI-only BAM vs microglia difference (limma-free: mean logCPM difference over NCI donors with both cell types, hippocampus+cortex).
(2) Spearman of BAM AD-vs-NCI logFC (both regions) and of the interaction logFC vs the baseline identity difference, across genes in the interaction universe.
(3) Contamination checks per BAM sample: microglia-marker score (P2RY12, CX3CR1, TMEM119, SALL1 from the Phase 1 panel) and number of BAM nuclei, by diagnosis.
Outputs results/tables/08_bam_identity.tsv, 08_bam_identity_samples.tsv."""
import pathlib, json, numpy as np, pandas as pd
from scipy.stats import spearmanr, mannwhitneyu
root = pathlib.Path(__file__).resolve().parents[1]; tab = root / "results/tables"
pb = pd.read_csv(root / "data/processed/pseudobulk/pb_decontX.tsv.gz", sep="\t", index_col=0)
cd = pd.read_csv(root / "data/processed/pseudobulk/pb_coldata.tsv", sep="\t").set_index("sample"); cd = cd[cd.n_nuclei >= 10]
lc = np.log2(pb[cd.index] / pb[cd.index].sum() * 1e6 + 1)
it = pd.read_csv(tab / "DE_interaction_bothregions.tsv", sep="\t").drop_duplicates("gene").set_index("gene")
bam = pd.read_csv(tab / "DE_BAM_bothregions.tsv", sep="\t").drop_duplicates("gene").set_index("gene")
mg = pd.read_csv(tab / "DE_microglia_bothregions.tsv", sep="\t").drop_duplicates("gene").set_index("gene")
n = cd[cd.diagnosis == "NCI"]; pairs = n.reset_index().pivot_table(index=["donor", "region"], columns="celltype", values="sample", aggfunc="first").dropna()
base = pd.concat([lc[r.BAM] - lc[r.microglia] for r in pairs.itertuples()], axis=1).mean(1).rename("BAM_minus_MG_NCI")
g = it.index.intersection(base.index)
rows = [dict(test="interaction logFC vs baseline BAM-MG", n=len(g), rho=spearmanr(base[g], it.loc[g, "logFC"])[0], p=spearmanr(base[g], it.loc[g, "logFC"])[1], n_pairs=len(pairs)),
        dict(test="BAM AD logFC vs baseline BAM-MG", n=len(g), rho=spearmanr(base[g], bam.loc[g, "logFC"])[0], p=spearmanr(base[g], bam.loc[g, "logFC"])[1], n_pairs=len(pairs)),
        dict(test="microglia AD logFC vs baseline BAM-MG", n=len(g), rho=spearmanr(base[g], mg.loc[g, "logFC"])[0], p=spearmanr(base[g], mg.loc[g, "logFC"])[1], n_pairs=len(pairs))]
top = base[g].sort_values(); hi, lo = top.index[-50:], top.index[:50]
rows.append(dict(test="median BAM AD logFC, top-50 BAM-enriched genes", n=50, rho=bam.loc[hi, "logFC"].median(), p=np.nan))
rows.append(dict(test="median BAM AD logFC, top-50 microglia-enriched genes", n=50, rho=bam.loc[lo, "logFC"].median(), p=np.nan))
mgm = [x for x in ["P2RY12", "CX3CR1", "TMEM119", "SALL1", "CSF1R"] if x in lc.index]
b = cd[cd.celltype == "BAM"].copy(); b["mg_marker_logCPM"] = lc.loc[mgm, b.index].mean().values
for v in ["mg_marker_logCPM", "n_nuclei", "median_contam"]:
    a, c = b[b.diagnosis == "AD"][v], b[b.diagnosis == "NCI"][v]
    rows.append(dict(test=f"BAM samples {v}: AD median {a.median():.3g} vs NCI {c.median():.3g} (MWU)", n=len(b), rho=np.nan, p=mannwhitneyu(a, c).pvalue))
R = pd.DataFrame(rows); R.to_csv(tab / "08_bam_identity.tsv", sep="\t", index=False)
b[["donor", "region", "diagnosis", "n_nuclei", "median_contam", "mg_marker_logCPM"]].to_csv(tab / "08_bam_identity_samples.tsv", sep="\t")
pd.set_option("display.width", 200); pd.set_option("display.max_colwidth", 90); print(R.round(4).to_string()); print("mg markers used", mgm)
